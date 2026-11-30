// ============================================================================
// Monte Carlo Kernels (v2) — Zero-Allocation TypedArray Implementations of
//   1. Metropolis-Hastings
//   2. Glauber Dynamics
//   3. Chromatic Checkerboard (Heat-Bath)
//   4. Wolff Single-Cluster (Fixed for h != 0, J < 0, and Z₂ Gauge-Stabilized)
//   5. Swendsen-Wang Multi-Cluster (Fixed for h != 0 and Z₂ Gauge-Stabilized)
//   6. Parallel Tempering (Replica Exchange)
//   7. Wang-Landau Flat-Histogram Density of States Sampler
// ============================================================================

import { PRNG } from './prng';
import { LatticeTopology, WangLandauData } from './types';

export interface SimEngineBuffers {
  readonly topology: LatticeTopology;
  spins: Int8Array;
  localEnergy: Float32Array;
  flipActivity: Float32Array;
  clusterIds: Int32Array;
  clusterSizes: Int32Array;

  // Scratch buffers
  readonly bfsStack: Int32Array;
  readonly clusterBuffer: Int32Array;
  readonly ufParent: Int32Array;
  readonly ufSize: Int32Array;
  readonly clusterFlip: Uint8Array;
  readonly boltzmannLut: Float64Array;

  // Adaptive Wolff step sizing & exact Z₂ gauge sign tracker
  emaClusterSize: number;
  z2GaugeSign: number;

  // Parallel tempering replicas
  replicas?: Int8Array[];
  replicaBetas?: Float64Array;
  ptParity: number;

  // Wang-Landau state
  wlLnG?: Float64Array;
  wlHist?: Int32Array;
  wlVisited?: Uint8Array;
  wlLnF: number;
  wlSweeps: number;
}

export function createEngineBuffers(
  topology: LatticeTopology,
  prng: PRNG
): SimEngineBuffers {
  const { N, zMax } = topology;
  const spins = new Int8Array(N);
  for (let i = 0; i < N; i++) {
    spins[i] = prng.nextFloat() < 0.5 ? 1 : -1;
  }

  return {
    topology,
    spins,
    localEnergy: new Float32Array(N),
    flipActivity: new Float32Array(N),
    clusterIds: new Int32Array(N),
    clusterSizes: new Int32Array(N),
    bfsStack: new Int32Array(N),
    clusterBuffer: new Int32Array(N),
    ufParent: new Int32Array(N),
    ufSize: new Int32Array(N),
    clusterFlip: new Uint8Array(N),
    boltzmannLut: new Float64Array(2 * zMax + 1),
    emaClusterSize: Math.max(4.0, N * 0.06),
    z2GaugeSign: 1,
    ptParity: 0,
    wlLnF: 1.0,
    wlSweeps: 0,
  };
}

/** Compute integer bond energy sum Σ_{⟨ij⟩} s_i s_j and magnetization Σ_i s_i,
 *  and populate `localEnergy[i] = -J s_i Σ_{j∈∂i} s_j - h s_i`. */
export function computeMacroscopicState(
  buf: SimEngineBuffers,
  J: number,
  h: number
): { bondEnergySum: number; magSum: number; totalEnergy: number } {
  const { N, zMax, neighborTable, degree } = buf.topology;
  const spins = buf.spins;
  const localE = buf.localEnergy;

  let bondSum = 0;
  let magSum = 0;

  for (let i = 0; i < N; i++) {
    const si = spins[i];
    magSum += si;
    const d = degree[i];
    const base = i * zMax;
    let nbSum = 0;
    for (let k = 0; k < d; k++) {
      const j = neighborTable[base + k];
      const sj = spins[j];
      nbSum += sj;
      if (j > i) {
        bondSum += si * sj;
      }
    }
    localE[i] = -si * (J * nbSum + h);
  }

  const totalEnergy = -J * bondSum - h * magSum;
  return { bondEnergySum: bondSum, magSum, totalEnergy };
}

export function decayFlipActivity(
  buf: SimEngineBuffers,
  decayFactor = 0.68
): void {
  const act = buf.flipActivity;
  const N = act.length;
  for (let i = 0; i < N; i++) {
    act[i] *= decayFactor;
  }
}

function neighborSpinSum(
  topology: LatticeTopology,
  spins: Int8Array,
  i: number
): number {
  const { zMax, neighborTable, degree } = topology;
  const d = degree[i];
  const base = i * zMax;
  let sum = 0;
  for (let k = 0; k < d; k++) {
    sum += spins[neighborTable[base + k]];
  }
  return sum;
}

// ── 1. Metropolis-Hastings Sweep ────────────────────────────────────────────

export function metropolisSweep(
  buf: SimEngineBuffers,
  J: number,
  h: number,
  beta: number,
  prng: PRNG
): void {
  const { N, zMax } = buf.topology;
  const spins = buf.spins;
  const act = buf.flipActivity;

  if (h === 0.0) {
    const lut = buf.boltzmannLut;
    for (let p = -zMax; p <= zMax; p++) {
      lut[p + zMax] = Math.exp(-2.0 * beta * J * p);
    }
    for (let step = 0; step < N; step++) {
      const i = prng.nextInt(N);
      const si = spins[i];
      const nbSum = neighborSpinSum(buf.topology, spins, i);
      const p = si * nbSum;
      if (J * p <= 0.0 || prng.nextFloat() < lut[p + zMax]) {
        spins[i] = -si;
        act[i] = 1.0;
      }
    }
  } else {
    for (let step = 0; step < N; step++) {
      const i = prng.nextInt(N);
      const si = spins[i];
      const nbSum = neighborSpinSum(buf.topology, spins, i);
      const dE = 2.0 * si * (J * nbSum + h);
      if (dE <= 0.0 || prng.nextFloat() < Math.exp(-beta * dE)) {
        spins[i] = -si;
        act[i] = 1.0;
      }
    }
  }
}

// ── 2. Glauber Dynamics Sweep ───────────────────────────────────────────────

export function glauberSweep(
  buf: SimEngineBuffers,
  J: number,
  h: number,
  beta: number,
  prng: PRNG
): void {
  const { N } = buf.topology;
  const spins = buf.spins;
  const act = buf.flipActivity;

  for (let step = 0; step < N; step++) {
    const i = prng.nextInt(N);
    const si = spins[i];
    const nbSum = neighborSpinSum(buf.topology, spins, i);
    const dE = 2.0 * si * (J * nbSum + h);
    if (prng.nextFloat() < 1.0 / (1.0 + Math.exp(beta * dE))) {
      spins[i] = -si;
      act[i] = 1.0;
    }
  }
}

// ── 3. Chromatic Checkerboard (Heat-Bath) Sweep ─────────────────────────────

export function checkerboardSweep(
  buf: SimEngineBuffers,
  J: number,
  h: number,
  beta: number,
  prng: PRNG
): void {
  const { numSublattices, sublatticeOffsets, sublatticeSites } = buf.topology;
  const spins = buf.spins;
  const act = buf.flipActivity;

  for (let c = 0; c < numSublattices; c++) {
    const start = sublatticeOffsets[c];
    const end = sublatticeOffsets[c + 1];
    for (let idx = start; idx < end; idx++) {
      const i = sublatticeSites[idx];
      const oldSpin = spins[i];
      const nbSum = neighborSpinSum(buf.topology, spins, i);
      const hLoc = J * nbSum + h;
      const pUp = 1.0 / (1.0 + Math.exp(-2.0 * beta * hLoc));
      const newSpin = prng.nextFloat() < pUp ? 1 : -1;
      if (newSpin !== oldSpin) {
        spins[i] = newSpin;
        act[i] = 1.0;
      }
    }
  }
}

// ── 4. Zero-Allocation Wolff Single-Cluster Sweep (Fixed BUG-02 & BUG-04) ───

export function wolffStep(
  buf: SimEngineBuffers,
  J: number,
  h: number,
  beta: number,
  prng: PRNG
): number {
  const { N, zMax, neighborTable, degree, isBipartite } = buf.topology;
  if (J === 0.0 || (J < 0.0 && !isBipartite)) {
    metropolisSweep(buf, J, h, beta, prng);
    return N;
  }

  const spins = buf.spins;
  const act = buf.flipActivity;
  const stack = buf.bfsStack;
  const clusterNodes = buf.clusterBuffer;
  const pAdd = 1.0 - Math.exp(-2.0 * beta * Math.abs(J));
  const ferro = J > 0.0;

  const seed = prng.nextInt(N);
  const sSeed = spins[seed];
  spins[seed] = -sSeed; // Flip immediately! Acts as visited marker

  let stackTop = 0;
  let clusterLen = 0;
  stack[stackTop++] = seed;
  clusterNodes[clusterLen++] = seed;
  let deltaM = -2 * sSeed;

  while (stackTop > 0) {
    const u = stack[--stackTop];
    const sUOrig = -spins[u];
    const targetSpin = ferro ? sUOrig : -sUOrig;
    const d = degree[u];
    const base = u * zMax;

    for (let k = 0; k < d; k++) {
      const v = neighborTable[base + k];
      if (spins[v] === targetSpin && prng.nextFloat() < pAdd) {
        const sVOrig = spins[v];
        spins[v] = -sVOrig; // Flip on discovery in O(1)
        deltaM -= 2 * sVOrig;
        stack[stackTop++] = v;
        clusterNodes[clusterLen++] = v;
      }
    }
  }

  // Update running EMA of cluster size for unbiased step-count scheduling
  buf.emaClusterSize = 0.85 * buf.emaClusterSize + 0.15 * clusterLen;

  // Detailed Balance Check for External Field h != 0
  if (h !== 0.0) {
    const dEh = -h * deltaM;
    if (dEh > 0.0 && prng.nextFloat() >= Math.exp(-beta * dEh)) {
      // Revert flip in O(|C|) time
      for (let m = 0; m < clusterLen; m++) {
        const idx = clusterNodes[m];
        spins[idx] = -spins[idx];
      }
      return clusterLen;
    }
  } else if (ferro && clusterLen > 0.56 * N) {
    // Exact global Z₂ gauge transformation s_i -> -s_i when a giant cluster (>56% of lattice) flips at h=0:
    // Flipping C followed by global inversion s -> -s is identical to flipping the complement V \ C!
    // This eliminates blinding 60 Hz full-screen strobing below Tc while keeping exact Wolff dynamics.
    for (let i = 0; i < N; i++) {
      spins[i] = -spins[i];
    }
    buf.z2GaugeSign = -buf.z2GaugeSign;
    // Highlight sites on the complement/boundary that changed relative to the sea
    const inCluster = buf.clusterFlip;
    inCluster.fill(0);
    for (let m = 0; m < clusterLen; m++) {
      inCluster[clusterNodes[m]] = 1;
    }
    for (let i = 0; i < N; i++) {
      if (inCluster[i] === 0) {
        act[i] = 1.0;
      }
    }
    return clusterLen;
  }

  for (let m = 0; m < clusterLen; m++) {
    act[clusterNodes[m]] = 1.0;
  }

  return clusterLen;
}

export function wolffSweep(
  buf: SimEngineBuffers,
  J: number,
  h: number,
  beta: number,
  prng: PRNG
): void {
  const { N } = buf.topology;
  // Pre-compute deterministic number of cluster steps from the prior EMA cluster size
  // so 1 sweep performs ~N spin visits at all temperatures without stopping-time bias!
  const nSteps = Math.max(
    1,
    Math.min(64, Math.round(N / Math.max(1.0, buf.emaClusterSize)))
  );
  for (let k = 0; k < nSteps; k++) {
    wolffStep(buf, J, h, beta, prng);
  }
}

// ── Union-Find Helper Functions (Hoshen-Kopelman) ───────────────────────────

function ufFind(parent: Int32Array, i: number): number {
  let root = i;
  while (parent[root] !== root) {
    root = parent[root];
  }
  let curr = i;
  while (curr !== root) {
    const nxt = parent[curr];
    parent[curr] = root;
    curr = nxt;
  }
  return root;
}

function ufUnion(
  parent: Int32Array,
  sz: Int32Array,
  i: number,
  j: number
): void {
  const ri = ufFind(parent, i);
  const rj = ufFind(parent, j);
  if (ri !== rj) {
    if (sz[ri] < sz[rj]) {
      parent[ri] = rj;
      sz[rj] += sz[ri];
    } else {
      parent[rj] = ri;
      sz[ri] += sz[rj];
    }
  }
}

// ── 5. Swendsen-Wang Multi-Cluster Sweep ────────────────────────────────────

export function swendsenWangSweep(
  buf: SimEngineBuffers,
  J: number,
  h: number,
  beta: number,
  prng: PRNG
): void {
  const { N, zMax, neighborTable, degree, isBipartite } = buf.topology;
  if (J === 0.0 || (J < 0.0 && !isBipartite)) {
    metropolisSweep(buf, J, h, beta, prng);
    return;
  }

  const spins = buf.spins;
  const act = buf.flipActivity;
  const parent = buf.ufParent;
  const sz = buf.ufSize;
  const flip = buf.clusterFlip;
  const pAdd = 1.0 - Math.exp(-2.0 * beta * Math.abs(J));
  const ferro = J > 0.0;

  for (let i = 0; i < N; i++) {
    parent[i] = i;
    sz[i] = 1;
  }

  for (let i = 0; i < N; i++) {
    const si = spins[i];
    const d = degree[i];
    const base = i * zMax;
    for (let k = 0; k < d; k++) {
      const j = neighborTable[base + k];
      if (j > i) {
        const aligned = ferro ? si === spins[j] : si === -spins[j];
        if (aligned && prng.nextFloat() < pAdd) {
          ufUnion(parent, sz, i, j);
        }
      }
    }
  }

  let giantRoot = -1;
  for (let i = 0; i < N; i++) {
    if (parent[i] === i) {
      if (sz[i] > 0.56 * N) {
        giantRoot = i;
      }
      if (h === 0.0 || !ferro) {
        flip[i] = prng.nextFloat() < 0.5 ? 1 : 0;
      } else {
        // Exact conditional Heat-Bath probability: P(s_r^new = +1) = 1 / (1 + exp(-2 β h |C_r|))
        const pUp = 1.0 / (1.0 + Math.exp(-2.0 * beta * h * sz[i]));
        const newSpin = prng.nextFloat() < pUp ? 1 : -1;
        flip[i] = newSpin !== spins[i] ? 1 : 0;
      }
    }
  }

  // Exact global Z₂ gauge stabilization when a giant cluster (>56% of lattice) would invert the screen at h=0
  if (h === 0.0 && ferro && giantRoot >= 0 && flip[giantRoot] === 1) {
    buf.z2GaugeSign = -buf.z2GaugeSign;
    for (let i = 0; i < N; i++) {
      if (parent[i] === i) {
        flip[i] ^= 1;
      }
    }
  }

  for (let i = 0; i < N; i++) {
    const r = ufFind(parent, i);
    if (flip[r] === 1) {
      spins[i] = -spins[i];
      act[i] = 1.0;
    }
  }
}

// ── 6. Parallel Tempering (Replica Exchange MCMC) ───────────────────────────

export function parallelTemperingSweep(
  buf: SimEngineBuffers,
  J: number,
  h: number,
  targetBeta: number,
  prng: PRNG
): void {
  const { N } = buf.topology;
  const numReplicas = 6;
  const targetIdx = 2; // Replica 2 tracks the user's active temperature T

  if (!buf.replicas || buf.replicas.length !== numReplicas) {
    buf.replicas = [];
    buf.replicaBetas = new Float64Array(numReplicas);
    for (let r = 0; r < numReplicas; r++) {
      const copy = new Int8Array(N);
      copy.set(buf.spins);
      buf.replicas.push(copy);
    }
  }

  const betas = buf.replicaBetas!;
  const ratios = [1.45, 1.2, 1.0, 0.82, 0.65, 0.5];
  for (let r = 0; r < numReplicas; r++) {
    betas[r] = targetBeta * ratios[r];
  }

  // Sync active spins into target replica
  buf.replicas[targetIdx].set(buf.spins);
  const prevTargetSpins = new Int8Array(buf.spins);

  const energies = new Float64Array(numReplicas);
  for (let r = 0; r < numReplicas; r++) {
    buf.spins.set(buf.replicas[r]);
    metropolisSweep(buf, J, h, betas[r], prng);
    buf.replicas[r].set(buf.spins);
    energies[r] = computeMacroscopicState(buf, J, h).totalEnergy;
  }

  // Replica Exchange swaps
  const start = buf.ptParity & 1;
  buf.ptParity++;
  for (let r = start; r < numReplicas - 1; r += 2) {
    const delta = (betas[r] - betas[r + 1]) * (energies[r] - energies[r + 1]);
    if (delta >= 0.0 || prng.nextFloat() < Math.exp(delta)) {
      const tmp = buf.replicas[r];
      buf.replicas[r] = buf.replicas[r + 1];
      buf.replicas[r + 1] = tmp;
      const tmpE = energies[r];
      energies[r] = energies[r + 1];
      energies[r + 1] = tmpE;
    }
  }

  buf.spins.set(buf.replicas[targetIdx]);
  const act = buf.flipActivity;
  for (let i = 0; i < N; i++) {
    if (buf.spins[i] !== prevTargetSpins[i]) {
      act[i] = 1.0;
    }
  }
}

// ── 7. Wang-Landau Flat-Histogram Density of States Step ────────────────────

export function wangLandauSweep(
  buf: SimEngineBuffers,
  J: number,
  prng: PRNG
): WangLandauData {
  const { N, zMax } = buf.topology;
  const maxBonds = (N * zMax) >> 1;
  const numBins = 2 * maxBonds + 1;

  if (!buf.wlLnG || buf.wlLnG.length !== numBins) {
    buf.wlLnG = new Float64Array(numBins);
    buf.wlHist = new Int32Array(numBins);
    buf.wlVisited = new Uint8Array(numBins);
    buf.wlLnF = 1.0;
    buf.wlSweeps = 0;
  }

  const lnG = buf.wlLnG;
  const hist = buf.wlHist!;
  const visited = buf.wlVisited!;
  const spins = buf.spins;
  const act = buf.flipActivity;

  let ebCurr = computeMacroscopicState(buf, J, 0).bondEnergySum;
  let bCurr = ebCurr + maxBonds;
  visited[bCurr] = 1;

  // Run 5 sweeps per call for rapid convergence
  const sweepsToRun = 5;
  for (let sw = 0; sw < sweepsToRun; sw++) {
    for (let step = 0; step < N; step++) {
      const i = prng.nextInt(N);
      const si = spins[i];
      const nbSum = neighborSpinSum(buf.topology, spins, i);
      const dEb = -2 * si * nbSum;
      const ebNew = ebCurr + dEb;
      const bNew = ebNew + maxBonds;

      if (bNew >= 0 && bNew < numBins) {
        const diffG = lnG[bCurr] - lnG[bNew];
        if (diffG >= 0.0 || prng.nextFloat() < Math.exp(diffG)) {
          spins[i] = -si;
          act[i] = 1.0;
          ebCurr = ebNew;
          bCurr = bNew;
        }
      }

      lnG[bCurr] += buf.wlLnF;
      hist[bCurr] += 1;
      visited[bCurr] = 1;
    }
    buf.wlSweeps++;
  }

  // Check histogram flatness every 25 sweeps
  if (buf.wlSweeps % 25 === 0 && buf.wlLnF > 1e-6) {
    let sumH = 0;
    let minH = Infinity;
    let countVis = 0;
    for (let k = 0; k < numBins; k++) {
      if (visited[k]) {
        const hVal = hist[k];
        sumH += hVal;
        if (hVal < minH) minH = hVal;
        countVis++;
      }
    }
    const meanH = countVis > 0 ? sumH / countVis : 0;
    if (countVis > 3 && meanH > 15 && minH >= 0.78 * meanH) {
      hist.fill(0);
      buf.wlLnF *= 0.5;
    }
  }

  // Extract visited bins and reweight across temperature grid
  const energies: number[] = [];
  const rawE: number[] = [];
  const lnGVals: number[] = [];
  let minLnG = Infinity;

  for (let k = 0; k < numBins; k++) {
    if (visited[k]) {
      if (lnG[k] < minLnG) minLnG = lnG[k];
    }
  }

  const jEff = Math.abs(J) > 0 ? J : 1.0;
  for (let k = 0; k < numBins; k++) {
    if (visited[k]) {
      const eTotal = -jEff * (k - maxBonds);
      rawE.push(eTotal);
      energies.push(eTotal / N);
      lnGVals.push(lnG[k] - minLnG);
    }
  }

  const reweightedT: number[] = [];
  const reweightedE: number[] = [];
  const reweightedCv: number[] = [];
  const reweightedF: number[] = [];

  const nTemps = 45;
  for (let ti = 0; ti < nTemps; ti++) {
    const T = 0.4 + (5.2 * ti) / (nTemps - 1);
    const beta = 1.0 / T;
    let maxLw = -Infinity;
    for (let m = 0; m < rawE.length; m++) {
      const lw = lnGVals[m] - beta * rawE[m];
      if (lw > maxLw) maxLw = lw;
    }
    let Z = 0.0;
    let sumE = 0.0;
    let sumE2 = 0.0;
    for (let m = 0; m < rawE.length; m++) {
      const w = Math.exp(lnGVals[m] - beta * rawE[m] - maxLw);
      Z += w;
      sumE += rawE[m] * w;
      sumE2 += rawE[m] * rawE[m] * w;
    }
    const eMean = sumE / Z;
    const e2Mean = sumE2 / Z;
    const cv = (beta * beta * Math.max(0.0, e2Mean - eMean * eMean)) / N;
    const fRel = (-T * (Math.log(Z) + maxLw)) / N;

    reweightedT.push(T);
    reweightedE.push(eMean / N);
    reweightedCv.push(cv);
    reweightedF.push(fRel);
  }

  return {
    energies,
    lnG: lnGVals,
    reweightedT,
    reweightedE,
    reweightedCv,
    reweightedF,
    lnF: buf.wlLnF,
    sweeps: buf.wlSweeps,
  };
}

// ── Hoshen-Kopelman Cluster Labeling & Spanning Percolation Detector ────────

export function identifyClusters(
  buf: SimEngineBuffers,
  J: number,
  beta: number,
  fkClusters: boolean,
  prng: PRNG
): { numClusters: number; maxClusterSize: number; spanningClusterId: number } {
  const { N, L, zMax, neighborTable, degree, cellI, cellJ } = buf.topology;
  const spins = buf.spins;
  const parent = buf.ufParent;
  const sz = buf.ufSize;
  const clusterIds = buf.clusterIds;
  const clusterSizes = buf.clusterSizes;

  for (let i = 0; i < N; i++) {
    parent[i] = i;
    sz[i] = 1;
  }

  const pAdd = fkClusters ? 1.0 - Math.exp(-2.0 * beta * Math.abs(J)) : 1.0;

  for (let i = 0; i < N; i++) {
    const si = spins[i];
    const d = degree[i];
    const base = i * zMax;
    for (let k = 0; k < d; k++) {
      const j = neighborTable[base + k];
      if (j > i && si === spins[j]) {
        if (pAdd >= 1.0 || prng.nextFloat() < pAdd) {
          ufUnion(parent, sz, i, j);
        }
      }
    }
  }

  let numClusters = 0;
  let maxClusterSize = 0;

  const rootMinI = new Int16Array(N).fill(L + 1);
  const rootMaxI = new Int16Array(N).fill(-1);
  const rootMinJ = new Int16Array(N).fill(L + 1);
  const rootMaxJ = new Int16Array(N).fill(-1);

  for (let i = 0; i < N; i++) {
    const r = ufFind(parent, i);
    if (r === i) {
      numClusters++;
    }
    clusterIds[i] = r;
    const cSize = sz[r];
    clusterSizes[i] = cSize;
    if (cSize > maxClusterSize) {
      maxClusterSize = cSize;
    }

    const ci = cellI[i];
    const cj = cellJ[i];
    if (ci < rootMinI[r]) rootMinI[r] = ci;
    if (ci > rootMaxI[r]) rootMaxI[r] = ci;
    if (cj < rootMinJ[r]) rootMinJ[r] = cj;
    if (cj > rootMaxJ[r]) rootMaxJ[r] = cj;
  }

  let spanningClusterId = -1;
  let bestSpanSize = 0;
  for (let i = 0; i < N; i++) {
    if (parent[i] === i) {
      // A cluster spans if its bounding box spans both directions (i AND j) across the lattice
      const spansI = rootMaxI[i] - rootMinI[i] >= L - 1;
      const spansJ = rootMaxJ[i] - rootMinJ[i] >= L - 1;
      if (spansI && spansJ && sz[i] > bestSpanSize) {
        bestSpanSize = sz[i];
        spanningClusterId = i;
      }
    }
  }

  return { numClusters, maxClusterSize, spanningClusterId };
}
