// ============================================================================
// Primary Interactive Simulation Web Worker (`simulation.worker.ts`)
// Runs off-main-thread MCMC sweeps, cluster labeling, 2D FFT structure factors,
// and Block-Spin Renormalization Group tower with strictly single-loop ACK pacing.
// ============================================================================

import {
  checkerboardSweep,
  computeMacroscopicState,
  createEngineBuffers,
  decayFlipActivity,
  glauberSweep,
  identifyClusters,
  metropolisSweep,
  parallelTemperingSweep,
  SimEngineBuffers,
  swendsenWangSweep,
  wangLandauSweep,
  wolffSweep,
} from './algorithms';
import {
  computeAutocorrelation,
  computeBlockSpinRG,
  computeFreeEnergyLandscape,
  computeStructureAndCorrelations,
  createSpectralAccumulator,
  SpectralAccumulator,
} from './analysis';
import { buildLatticeTopology } from './lattices';
import { PRNG } from './prng';
import {
  AnalysisSnapshot,
  FrameTickPayload,
  SimulationParams,
  WangLandauData,
} from './types';

const prng = new PRNG(133742);

let params: SimulationParams = {
  lattice: 'Square',
  L: 48,
  bc: 'Periodic',
  T: 2.269185,
  J: 1.0,
  h: 0.0,
  algo: 'Metropolis',
  sweepsPerFrame: 2,
  fkClusters: true,
};

let engine: SimEngineBuffers = createEngineBuffers(
  buildLatticeTopology(params.lattice, params.L, params.bc),
  prng
);
let spectralAcc: SpectralAccumulator = createSpectralAccumulator(params.L);

let running = false;
let stepCount = 0;
let tickCounter = 0;
let lastWlData: WangLandauData | undefined = undefined;
let tickTimer: ReturnType<typeof setTimeout> | null = null;
let awaitingAck = false;

// Rolling time-series buffers at current (T, J, h) for specific heat, chi, U4, C(t), and F(m)
const MAX_WINDOW = 600;
let energyWindow: number[] = [];
let magWindow: number[] = [];

function cancelPendingTick(): void {
  if (tickTimer !== null) {
    clearTimeout(tickTimer);
    tickTimer = null;
  }
  awaitingAck = false;
}

function clearRollingWindow(): void {
  energyWindow = [];
  magWindow = [];
  spectralAcc = createSpectralAccumulator(engine.topology.L);
}

function rebuildSimulation(): void {
  cancelPendingTick();
  const topo = buildLatticeTopology(params.lattice, params.L, params.bc);
  engine = createEngineBuffers(topo, prng);
  stepCount = 0;
  tickCounter = 0;
  lastWlData = undefined;
  clearRollingWindow();
  sendGeometryReady();
  emitSnapshot(true);
}

function sendGeometryReady(): void {
  const topo = engine.topology;
  self.postMessage({
    type: 'GEOMETRY_READY',
    payload: {
      lattice: topo.type,
      L: topo.L,
      N: topo.N,
      Tc: topo.Tc,
      coordsX: topo.coordsX,
      coordsY: topo.coordsY,
      bondSegments: topo.bondSegments,
      bondPairs: topo.bondPairs,
    },
  });
}

function executeOneSweep(): void {
  const beta = 1.0 / Math.max(0.05, params.T);
  decayFlipActivity(engine, 0.68);

  switch (params.algo) {
    case 'Metropolis':
      metropolisSweep(engine, params.J, params.h, beta, prng);
      break;
    case 'Glauber':
      glauberSweep(engine, params.J, params.h, beta, prng);
      break;
    case 'Checkerboard':
      checkerboardSweep(engine, params.J, params.h, beta, prng);
      break;
    case 'Wolff':
      wolffSweep(engine, params.J, params.h, beta, prng);
      break;
    case 'SwendsenWang':
      swendsenWangSweep(engine, params.J, params.h, beta, prng);
      break;
    case 'ParallelTempering':
      parallelTemperingSweep(engine, params.J, params.h, beta, prng);
      break;
    case 'WangLandau':
      lastWlData = wangLandauSweep(engine, params.J, prng);
      break;
  }
  stepCount++;
}

function computeRollingThermodynamics(
  currentE: number,
  currentM: number
): { Cv: number; chi: number; U4: number; varAbsM: number } {
  energyWindow.push(currentE);
  magWindow.push(currentM);
  if (energyWindow.length > MAX_WINDOW) {
    energyWindow.shift();
    magWindow.shift();
  }

  const K = energyWindow.length;
  if (K < 4) {
    return { Cv: 0, chi: 0, U4: 0.666, varAbsM: 0 };
  }

  let e1 = 0;
  let e2 = 0;
  let am1 = 0;
  let m2 = 0;
  let m4 = 0;

  for (let i = 0; i < K; i++) {
    const e = energyWindow[i];
    const m = magWindow[i];
    const mSq = m * m;
    e1 += e;
    e2 += e * e;
    am1 += Math.abs(m);
    m2 += mSq;
    m4 += mSq * mSq;
  }

  e1 /= K;
  e2 /= K;
  am1 /= K;
  m2 /= K;
  m4 /= K;

  const N = engine.topology.N;
  const beta = 1.0 / Math.max(0.05, params.T);
  const varAbsM = Math.max(0.0, m2 - am1 * am1);
  const Cv = beta * beta * N * Math.max(0.0, e2 - e1 * e1);
  const chi = beta * N * varAbsM;
  const U4 = m2 > 1e-12 ? 1.0 - m4 / (3.0 * m2 * m2) : 0.0;

  return { Cv, chi, U4, varAbsM };
}

function emitSnapshot(forceFullAnalysis = false): void {
  const N = engine.topology.N;
  const beta = 1.0 / Math.max(0.05, params.T);
  const { magSum, totalEnergy } = computeMacroscopicState(
    engine,
    params.J,
    params.h
  );
  const ePerSpin = totalEnergy / N;
  const signedMPerSpin = (magSum / N) * engine.z2GaugeSign;

  const { Cv, chi, U4, varAbsM } = computeRollingThermodynamics(
    ePerSpin,
    signedMPerSpin
  );
  const clusterStats = identifyClusters(
    engine,
    params.J,
    beta,
    params.fkClusters,
    prng
  );

  let analysis: AnalysisSnapshot | undefined = undefined;
  if (forceFullAnalysis || tickCounter % 3 === 0) {
    const sfAndCorr = computeStructureAndCorrelations(
      engine.topology,
      engine.spins,
      spectralAcc,
      energyWindow.length >= 16 ? varAbsM : undefined
    );
    const acfRes = computeAutocorrelation(magWindow, 64, 5.0);
    const rgLevels = computeBlockSpinRG(
      engine.topology,
      engine.spins,
      prng,
      3
    );
    const feRes = computeFreeEnergyLandscape(magWindow, 35);

    analysis = {
      structureFactor: sfAndCorr.structureFactor,
      sfSize: sfAndCorr.sfSize,
      corrR: sfAndCorr.corrR,
      corrG: sfAndCorr.corrG,
      xi: sfAndCorr.xi,
      autocorrT: acfRes.lags,
      autocorrC: acfRes.acf,
      tauInt: acfRes.tauInt,
      rgLevels,
      magBins: feRes.magBins,
      probM: feRes.probM,
      freeEnergyM: feRes.freeEnergyM,
      wangLandau: lastWlData,
    };
  }

  const payload: FrameTickPayload = {
    step: stepCount,
    energyPerSpin: ePerSpin,
    magPerSpin: signedMPerSpin,
    absMagPerSpin: Math.abs(signedMPerSpin),
    specificHeat: Cv,
    susceptibility: chi,
    binderU4: U4,
    numClusters: clusterStats.numClusters,
    maxClusterSize: clusterStats.maxClusterSize,
    spanningClusterId: clusterStats.spanningClusterId,
    spins: new Int8Array(engine.spins),
    localEnergy: new Float32Array(engine.localEnergy),
    flipActivity: new Float32Array(engine.flipActivity),
    clusterIds: new Int32Array(engine.clusterIds),
    analysis,
  };

  awaitingAck = running;
  self.postMessage({ type: 'FRAME_TICK', payload });
}

function scheduleNextTick(): void {
  tickTimer = null;
  if (!running) return;
  const nSweeps = Math.max(1, Math.min(20, params.sweepsPerFrame));
  for (let s = 0; s < nSweeps; s++) {
    executeOneSweep();
  }
  tickCounter++;
  emitSnapshot(false);
}

function queueTickAfterDelay(delayMs = 14): void {
  if (!running) return;
  if (tickTimer !== null) {
    clearTimeout(tickTimer);
  }
  tickTimer = setTimeout(scheduleNextTick, delayMs);
}

self.onmessage = (event: MessageEvent) => {
  const { type, payload } = event.data;

  switch (type) {
    case 'INIT': {
      params = { ...params, ...payload };
      rebuildSimulation();
      break;
    }

    case 'START': {
      running = true;
      if (!awaitingAck && tickTimer === null) {
        queueTickAfterDelay(0);
      }
      break;
    }

    case 'STOP': {
      running = false;
      cancelPendingTick();
      emitSnapshot(true);
      break;
    }

    case 'STEP_ONCE': {
      running = false;
      cancelPendingTick();
      executeOneSweep();
      emitSnapshot(true);
      break;
    }

    case 'ACK_FRAME': {
      awaitingAck = false;
      if (running && tickTimer === null) {
        queueTickAfterDelay(14);
      }
      break;
    }

    case 'UPDATE_PARAMS': {
      const prevLattice = params.lattice;
      const prevL = params.L;
      const prevBc = params.bc;
      const prevT = params.T;
      const prevJ = params.J;
      const prevH = params.h;

      params = { ...params, ...payload };

      if (
        params.lattice !== prevLattice ||
        params.L !== prevL ||
        params.bc !== prevBc
      ) {
        const wasRunning = running;
        rebuildSimulation();
        if (wasRunning) {
          running = true;
          queueTickAfterDelay(14);
        }
      } else {
        if (
          Math.abs(params.T - prevT) > 1e-4 ||
          Math.abs(params.J - prevJ) > 1e-4 ||
          Math.abs(params.h - prevH) > 1e-4
        ) {
          clearRollingWindow();
        }
        if (!running) {
          emitSnapshot(true);
        }
      }
      break;
    }

    case 'SET_SPIN_STATE': {
      const mode: 'random' | 'up' | 'down' = payload.mode;
      const s = engine.spins;
      for (let i = 0; i < s.length; i++) {
        if (mode === 'up') s[i] = 1;
        else if (mode === 'down') s[i] = -1;
        else s[i] = prng.nextFloat() < 0.5 ? 1 : -1;
      }
      engine.z2GaugeSign = 1;
      engine.flipActivity.fill(0);
      stepCount = 0;
      clearRollingWindow();
      if (!running) {
        emitSnapshot(true);
      }
      break;
    }
  }
};
