// ============================================================================
// Secondary Batch Temperature Sweep & Multi-Size FSS Worker (`sweep.worker.ts`)
// Computes progressive temperature sweeps and multi-L Finite-Size Scaling
// curves in the background without interrupting the 60 FPS live canvas worker.
// ============================================================================

import {
  checkerboardSweep,
  computeMacroscopicState,
  createEngineBuffers,
  glauberSweep,
  metropolisSweep,
  swendsenWangSweep,
  wolffSweep,
} from './algorithms';
import { buildLatticeTopology } from './lattices';
import { PRNG } from './prng';
import {
  AlgorithmType,
  BoundaryType,
  LatticeTopology,
  LatticeType,
  SweepCurvePoint,
} from './types';

const prng = new PRNG(987654321);
let abortRequested = false;

function measureQMinMode(topo: LatticeTopology, spins: Int8Array): number {
  const { L, N, cellI, cellJ } = topo;
  const q = (2.0 * Math.PI) / L;
  let reX = 0.0;
  let imX = 0.0;
  let reY = 0.0;
  let imY = 0.0;

  for (let i = 0; i < N; i++) {
    const s = spins[i];
    const ax = q * cellJ[i];
    const ay = q * cellI[i];
    reX += s * Math.cos(ax);
    imX += s * Math.sin(ax);
    reY += s * Math.cos(ay);
    imY += s * Math.sin(ay);
  }

  const sqX = (reX * reX + imX * imX) / N;
  const sqY = (reY * reY + imY * imY) / N;
  return 0.5 * (sqX + sqY);
}

async function runProgressiveSweep(config: {
  lattice: LatticeType;
  sizes: number[];
  bc: BoundaryType;
  J: number;
  h: number;
  algo: AlgorithmType;
  tMin: number;
  tMax: number;
  nPoints: number;
  nTherm: number;
  nMeasure: number;
}): Promise<void> {
  abortRequested = false;
  const {
    lattice,
    sizes,
    bc,
    J,
    h,
    algo,
    tMin,
    tMax,
    nPoints,
    nTherm,
    nMeasure,
  } = config;

  for (const L of sizes) {
    if (abortRequested) break;
    const topo = buildLatticeTopology(lattice, L, bc);
    const buf = createEngineBuffers(topo, prng);
    const N = topo.N;
    const denomXi = 2.0 * Math.sin(Math.PI / L);
    const points: SweepCurvePoint[] = [];

    // Anneal from high T down to low T (or low to high)
    for (let ti = 0; ti < nPoints; ti++) {
      if (abortRequested) break;
      const T = tMin + ((tMax - tMin) * ti) / Math.max(1, nPoints - 1);
      const beta = 1.0 / Math.max(0.05, T);

      const stepOnce = () => {
        if (algo === 'Wolff' && J > 0 && h === 0) {
          wolffSweep(buf, J, h, beta, prng);
        } else if (algo === 'SwendsenWang' && J > 0) {
          swendsenWangSweep(buf, J, h, beta, prng);
        } else if (algo === 'Checkerboard') {
          checkerboardSweep(buf, J, h, beta, prng);
        } else if (algo === 'Glauber') {
          glauberSweep(buf, J, h, beta, prng);
        } else {
          metropolisSweep(buf, J, h, beta, prng);
        }
      };

      for (let k = 0; k < nTherm; k++) {
        stepOnce();
      }

      let eSum = 0.0;
      let e2Sum = 0.0;
      let amSum = 0.0;
      let m2Sum = 0.0;
      let m4Sum = 0.0;
      let sqSum = 0.0;

      for (let k = 0; k < nMeasure; k++) {
        stepOnce();
        const { magSum, totalEnergy } = computeMacroscopicState(buf, J, h);
        const e = totalEnergy / N;
        const m = magSum / N;
        const m2 = m * m;
        eSum += e;
        e2Sum += e * e;
        amSum += Math.abs(m);
        m2Sum += m2;
        m4Sum += m2 * m2;
        if (k % 2 === 0) {
          sqSum += measureQMinMode(topo, buf.spins);
        }
      }

      const eAvg = eSum / nMeasure;
      const e2Avg = e2Sum / nMeasure;
      const amAvg = amSum / nMeasure;
      const m2Avg = m2Sum / nMeasure;
      const m4Avg = m4Sum / nMeasure;
      const sqAvg = sqSum / Math.ceil(nMeasure / 2);

      const Cv = beta * beta * N * Math.max(0.0, e2Avg - eAvg * eAvg);
      const chi = beta * N * Math.max(0.0, m2Avg - amAvg * amAvg);
      const U4 = m2Avg > 1e-12 ? 1.0 - m4Avg / (3.0 * m2Avg * m2Avg) : 0.0;

      const s0 = N * m2Avg;
      const ratio = sqAvg > 1e-10 ? s0 / sqAvg - 1.0 : 0.0;
      const xi =
        ratio > 0.0 ? Math.min(L, Math.sqrt(ratio) / denomXi) : 0.0;

      const pt: SweepCurvePoint = {
        T,
        E: eAvg,
        absM: amAvg,
        Cv,
        chi,
        U4,
        xi,
      };
      points.push(pt);

      self.postMessage({
        type: 'SWEEP_PROGRESS',
        payload: {
          lattice,
          L,
          Tc: topo.Tc,
          points: [...points],
          progress: (ti + 1) / nPoints,
        },
      });

      // Yield briefly to allow ABORT messages to be processed
      await new Promise((r) => setTimeout(r, 0));
    }
  }

  self.postMessage({ type: 'SWEEP_COMPLETE' });
}

self.onmessage = (event: MessageEvent) => {
  const { type, payload } = event.data;
  if (type === 'RUN_SWEEP') {
    runProgressiveSweep(payload);
  } else if (type === 'ABORT_SWEEP') {
    abortRequested = true;
  }
};
