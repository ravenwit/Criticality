// ============================================================================
// Critical Analysis Engine (v2) — Exact 2D Structure Factor S(kx,ky),
//   Connected Wiener-Khinchin G(r), Second-Moment ξ_2nd, Unbiased Autocorrelation
//   C(t) + Madras-Sokal τ_int, Block-Spin RG Tower, Free Energy F(m), and FSS
// ============================================================================

import { fft1d, fft2d, nextPow2 } from './fft';
import { PRNG } from './prng';
import {
  LatticeTopology,
  RGLevelData,
  SweepCurvePoint,
  SweepDataset,
} from './types';

/** Extract the L × L Bravais unit-cell average magnetization grid `m[i * L + j]` */
export function extractUnitCellGrid(
  topology: LatticeTopology,
  spins: Int8Array
): Float64Array {
  const { type, L } = topology;
  const grid = new Float64Array(L * L);

  if (type === 'Honeycomb') {
    for (let idx = 0; idx < L * L; idx++) {
      grid[idx] = 0.5 * (spins[2 * idx] + spins[2 * idx + 1]);
    }
  } else if (type === 'Kagome') {
    for (let idx = 0; idx < L * L; idx++) {
      grid[idx] =
        (spins[3 * idx] + spins[3 * idx + 1] + spins[3 * idx + 2]) / 3.0;
    }
  } else {
    for (let idx = 0; idx < L * L; idx++) {
      grid[idx] = spins[idx];
    }
  }
  return grid;
}

export interface SpectralAccumulator {
  L: number;
  emaPower: Float64Array;
  emaCorr: Float64Array;
  frames: number;
}

export function createSpectralAccumulator(L: number): SpectralAccumulator {
  return {
    L,
    emaPower: new Float64Array(L * L),
    emaCorr: new Float64Array((L >> 1) + 1),
    frames: 0,
  };
}

/**
 * Compute 2D Structure Factor S(kx, ky), connected radial/axial correlation function G(r),
 * and second-moment correlation length ξ_2nd using exact L × L 2D Fourier transform.
 */
export function computeStructureAndCorrelations(
  topology: LatticeTopology,
  spins: Int8Array,
  acc?: SpectralAccumulator,
  ensembleVarAbsM?: number
): {
  structureFactor: Float32Array;
  sfSize: number;
  corrR: number[];
  corrG: number[];
  xi: number;
} {
  const L = topology.L;
  const NCells = L * L;
  const unitGrid = extractUnitCellGrid(topology, spins);

  // Compute spatial mean magnetization m̄ to isolate connected fluctuations δm(r) = m(r) - m̄
  let meanM = 0.0;
  for (let idx = 0; idx < NCells; idx++) {
    meanM += unitGrid[idx];
  }
  meanM /= NCells;

  const re = new Float64Array(NCells);
  const im = new Float64Array(NCells);
  for (let idx = 0; idx < NCells; idx++) {
    re[idx] = unitGrid[idx] - meanM;
  }

  fft2d(re, im, L, false);

  const power = new Float64Array(NCells);
  for (let idx = 0; idx < NCells; idx++) {
    power[idx] = (re[idx] * re[idx] + im[idx] * im[idx]) / NCells;
  }

  // Blend into EMA accumulator if provided for smooth, speckle-free diffractograms
  let activePower = power;
  if (acc && acc.L === L) {
    const alpha = acc.frames === 0 ? 1.0 : 0.22;
    const oneMinus = 1.0 - alpha;
    for (let idx = 0; idx < NCells; idx++) {
      acc.emaPower[idx] = oneMinus * acc.emaPower[idx] + alpha * power[idx];
    }
    acc.frames++;
    activePower = acc.emaPower;
  }

  // Center k=(0,0) via fftshift for visual diffractogram log(1 + S(kx, ky))
  const sfShifted = new Float32Array(NCells);
  const half = L >> 1;
  for (let i = 0; i < L; i++) {
    const si = (i + half) % L;
    for (let j = 0; j < L; j++) {
      const sj = (j + half) % L;
      const p = activePower[i * L + j];
      sfShifted[si * L + sj] = i === 0 && j === 0 ? 0.0 : Math.log1p(p);
    }
  }

  // Inverse 2D FFT of connected power spectrum yields exact periodic connected G(Δi, Δj)
  const corrRe = new Float64Array(activePower);
  const corrIm = new Float64Array(NCells);
  // Restore ensemble connected S_conn(0,0) = NCells * Var(|m|) if available so G(r) has exact zero baseline
  if (ensembleVarAbsM !== undefined && ensembleVarAbsM > 0) {
    corrRe[0] = NCells * ensembleVarAbsM;
  }
  fft2d(corrRe, corrIm, L, true);

  const rMax = L >> 1;
  const corrR: number[] = [];
  const corrG: number[] = [];
  const g0 = Math.max(corrRe[0], 1e-8);

  for (let r = 0; r <= rMax; r++) {
    corrR.push(r);
    const gRow = corrRe[r];
    const gCol = corrRe[r * L];
    const val = (0.5 * (gRow + gCol)) / g0;
    corrG.push(r === 0 ? 1.0 : Math.max(-0.25, Math.min(1.0, val)));
  }

  // Second-moment correlation length ξ_2nd from lowest nonzero wavevector shells
  // S1 = average at |q| = 2π/L: (±1, 0) and (0, ±1)
  const s1 =
    0.25 *
    (activePower[1] +
      activePower[L - 1] +
      activePower[L] +
      activePower[(L - 1) * L]);

  // S2 = average at |q| = 4π/L: (±2, 0) and (0, ±2) (or (±1, ±1) for small L)
  const s11 =
    0.25 *
    (activePower[L + 1] +
      activePower[L + L - 1] +
      activePower[(L - 1) * L + 1] +
      activePower[(L - 1) * L + L - 1]);

  const q1Sq = 4.0 * Math.pow(Math.sin(Math.PI / L), 2);
  const q11Sq = 2.0 * q1Sq; // 8 sin^2(π/L)

  let xi = 0.0;
  // Method A: If ensemble connected variance S_conn(0,0) = N * Var(|m|) is well-sampled
  const s0Conn =
    ensembleVarAbsM !== undefined && ensembleVarAbsM > 1e-6
      ? NCells * ensembleVarAbsM
      : 0.0;

  if (s0Conn > s1 && s1 > 1e-9) {
    const ratio01 = s0Conn / s1 - 1.0;
    xi = Math.min(L, Math.sqrt(ratio01 / q1Sq));
  } else if (s1 > s11 && s11 > 1e-9) {
    // Method B: Finite-size Ornstein-Zernike ratio between q1=(2π/L,0) and q11=(2π/L,2π/L)
    // Completely immune to ferromagnetic Bragg condensate at q=(0,0)!
    const r = s1 / s11;
    const denom = q11Sq - r * q1Sq;
    if (denom > 1e-9 && r > 1.0) {
      xi = Math.min(L, Math.sqrt((r - 1.0) / denom));
    }
  }

  if (xi === 0.0 && corrG.length > 2 && corrG[1] > 0.05) {
    const thresh = 1.0 / Math.E;
    for (let r = 1; r <= rMax; r++) {
      if (corrG[r] < thresh) {
        const prev = corrG[r - 1];
        const curr = corrG[r];
        xi = Math.min(
          L,
          Math.max(0.0, r - 1 + (prev - thresh) / Math.max(prev - curr, 1e-9))
        );
        break;
      }
    }
  }

  return {
    structureFactor: sfShifted,
    sfSize: L,
    corrR,
    corrG,
    xi,
  };
}

/**
 * Unbiased FFT Autocorrelation C(t) and Madras-Sokal Integrated Autocorrelation Time τ_int (Fixing BUG-03).
 */
export function computeAutocorrelation(
  series: number[],
  maxLag = 80,
  cWindow = 5.0
): { lags: number[]; acf: number[]; tauInt: number } {
  const M = series.length;
  if (M < 8) {
    return { lags: [0], acf: [1.0], tauInt: 0.5 };
  }

  const effLag = Math.min(maxLag, (M >> 1) - 1);
  let mean = 0.0;
  for (let i = 0; i < M; i++) mean += series[i];
  mean /= M;

  let varX = 0.0;
  const nPad = nextPow2(2 * M);
  const re = new Float64Array(nPad);
  const im = new Float64Array(nPad);

  for (let i = 0; i < M; i++) {
    const d = series[i] - mean;
    re[i] = d;
    varX += d * d;
  }
  varX /= M;

  if (varX <= 1e-14) {
    return { lags: [0], acf: [1.0], tauInt: 0.5 };
  }

  fft1d(re, im, false);
  for (let i = 0; i < nPad; i++) {
    re[i] = re[i] * re[i] + im[i] * im[i];
    im[i] = 0.0;
  }
  fft1d(re, im, true);

  const lags: number[] = [];
  const acf: number[] = [];
  for (let t = 0; t <= effLag; t++) {
    lags.push(t);
    // Unbiased normalization by (M - t)
    acf.push(t === 0 ? 1.0 : re[t] / (varX * (M - t)));
  }

  // Madras-Sokal automatic self-consistent windowing
  let tauInt = 0.5;
  for (let t = 1; t <= effLag; t++) {
    const ct = acf[t];
    if (ct <= 0.0) break;
    tauInt += ct;
    if (t >= cWindow * tauInt) break;
  }

  return { lags, acf, tauInt };
}

/**
 * Real-Time Kadanoff Block-Spin Renormalization Group Decimation Tower (L -> L/2 -> L/4 -> L/8).
 */
export function computeBlockSpinRG(
  topology: LatticeTopology,
  spins: Int8Array,
  prng: PRNG,
  maxSteps = 3
): RGLevelData[] {
  const unitGrid = extractUnitCellGrid(topology, spins);
  const L0 = topology.L;
  const grid0 = new Int8Array(L0 * L0);
  for (let i = 0; i < L0 * L0; i++) {
    grid0[i] = unitGrid[i] >= 0 ? 1 : -1;
  }

  const nnCorr = (g: Int8Array, L: number): number => {
    let sum = 0.0;
    for (let i = 0; i < L; i++) {
      const ip = (i + 1) % L;
      for (let j = 0; j < L; j++) {
        const jp = (j + 1) % L;
        const s0 = g[i * L + j];
        sum += 0.5 * s0 * (g[ip * L + j] + g[i * L + jp]);
      }
    }
    return sum / (L * L);
  };

  const levels: RGLevelData[] = [
    { L: L0, grid: grid0, nnCorrelation: nnCorr(grid0, L0) },
  ];

  let curr = grid0;
  let currL = L0;
  for (let step = 0; step < maxSteps; step++) {
    if (currL < 4 || currL % 2 !== 0) break;
    const nextL = currL >> 1;
    const nextGrid = new Int8Array(nextL * nextL);

    for (let I = 0; I < nextL; I++) {
      const i0 = 2 * I;
      const i1 = i0 + 1;
      for (let J = 0; J < nextL; J++) {
        const j0 = 2 * J;
        const j1 = j0 + 1;
        const sum =
          curr[i0 * currL + j0] +
          curr[i1 * currL + j0] +
          curr[i0 * currL + j1] +
          curr[i1 * currL + j1];
        if (sum > 0) {
          nextGrid[I * nextL + J] = 1;
        } else if (sum < 0) {
          nextGrid[I * nextL + J] = -1;
        } else {
          nextGrid[I * nextL + J] = prng.nextFloat() < 0.5 ? 1 : -1;
        }
      }
    }

    levels.push({
      L: nextL,
      grid: nextGrid,
      nnCorrelation: nnCorr(nextGrid, nextL),
    });
    curr = nextGrid;
    currL = nextL;
  }

  return levels;
}

/**
 * Compute empirical Order Parameter Histogram P(m) and Landau Free Energy F(m) = -ln P(m).
 */
export function computeFreeEnergyLandscape(
  magSamples: number[],
  numBins = 35
): { magBins: number[]; probM: number[]; freeEnergyM: number[] } {
  const binWidth = 2.0 / numBins;
  const magBins: number[] = [];
  const counts = new Float64Array(numBins);

  for (let b = 0; b < numBins; b++) {
    magBins.push(-1.0 + (b + 0.5) * binWidth);
  }

  for (let i = 0; i < magSamples.length; i++) {
    const m = magSamples[i];
    const b = Math.max(
      0,
      Math.min(numBins - 1, Math.floor((m + 1.0) / binWidth))
    );
    counts[b] += 1.0;
  }

  const total = Math.max(1, magSamples.length);
  const probM: number[] = [];
  const freeEnergyM: number[] = [];
  let minF = Infinity;

  for (let b = 0; b < numBins; b++) {
    probM.push(counts[b] / (total * binWidth));
    const pSmooth = (counts[b] + 0.35) / (total + 0.35 * numBins);
    const f = -Math.log(pSmooth);
    freeEnergyM.push(f);
    if (f < minF) minF = f;
  }

  for (let b = 0; b < numBins; b++) {
    freeEnergyM[b] -= minF;
  }

  return { magBins, probM, freeEnergyM };
}

/**
 * Continuous 1D Linear Interpolation & Finite-Size Scaling Binder Crossing / Collapse Quality Metric (Fixing BUG-05).
 */
export function interp1d(xs: number[], ys: number[], xq: number): number {
  const n = xs.length;
  if (n === 0) return NaN;
  if (xq <= xs[0]) return ys[0];
  if (xq >= xs[n - 1]) return ys[n - 1];
  let lo = 0;
  let hi = n - 1;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (xs[mid] <= xq) lo = mid;
    else hi = mid;
  }
  const t = (xq - xs[lo]) / Math.max(xs[hi] - xs[lo], 1e-12);
  return ys[lo] + t * (ys[hi] - ys[lo]);
}

export function extractFSSEstimates(datasets: SweepDataset[]): {
  estimatedTc: number;
  estimatedBetaNu: number;
  estimatedGammaNu: number;
} {
  if (datasets.length < 2) {
    return { estimatedTc: NaN, estimatedBetaNu: 0.125, estimatedGammaNu: 1.75 };
  }
  const sorted = [...datasets].sort((a, b) => a.L - b.L);
  const crossings: number[] = [];

  for (let k = 0; k < sorted.length - 1; k++) {
    const d1 = sorted[k];
    const d2 = sorted[k + 1];
    const T1 = d1.points.map((p) => p.T);
    const U1 = d1.points.map((p) => p.U4);
    const T2 = d2.points.map((p) => p.T);
    const U2 = d2.points.map((p) => p.U4);

    const tMin = Math.max(T1[0], T2[0]);
    const tMax = Math.min(T1[T1.length - 1], T2[T2.length - 1]);
    const nGrid = 80;
    for (let i = 0; i < nGrid - 1; i++) {
      const ta = tMin + ((tMax - tMin) * i) / (nGrid - 1);
      const tb = tMin + ((tMax - tMin) * (i + 1)) / (nGrid - 1);
      const da = interp1d(T1, U1, ta) - interp1d(T2, U2, ta);
      const db = interp1d(T1, U1, tb) - interp1d(T2, U2, tb);
      const uMid = interp1d(T1, U1, ta);
      if (da * db <= 0 && da !== db && uMid > 0.15 && uMid < 0.65) {
        const tc = ta + (da / (da - db)) * (tb - ta);
        crossings.push(tc);
        break;
      }
    }
  }

  const estimatedTc =
    crossings.length > 0
      ? crossings.reduce((a, b) => a + b, 0) / crossings.length
      : sorted[0].Tc;

  const logL: number[] = [];
  const logM: number[] = [];
  const logChi: number[] = [];

  for (const ds of sorted) {
    const Ts = ds.points.map((p) => p.T);
    const Ms = ds.points.map((p) => p.absM);
    const Chis = ds.points.map((p) => p.chi);
    const mTc = interp1d(Ts, Ms, estimatedTc);
    const chiTc = interp1d(Ts, Chis, estimatedTc);
    if (mTc > 0 && chiTc > 0) {
      logL.push(Math.log(ds.L));
      logM.push(Math.log(mTc));
      logChi.push(Math.log(chiTc));
    }
  }

  const slope = (x: number[], y: number[]): number => {
    const n = x.length;
    if (n < 2) return NaN;
    const xm = x.reduce((a, b) => a + b, 0) / n;
    const ym = y.reduce((a, b) => a + b, 0) / n;
    let num = 0;
    let den = 0;
    for (let i = 0; i < n; i++) {
      num += (x[i] - xm) * (y[i] - ym);
      den += (x[i] - xm) * (x[i] - xm);
    }
    return den > 0 ? num / den : NaN;
  };

  return {
    estimatedTc,
    estimatedBetaNu: -slope(logL, logM),
    estimatedGammaNu: slope(logL, logChi),
  };
}

/**
 * Compute Universal Data Collapse dispersion metric (lower = tighter collapse across all system sizes L).
 */
export function computeCollapseDispersion(
  datasets: SweepDataset[],
  Tc: number,
  betaNu: number,
  gammaNu: number,
  invNu: number
): number {
  if (datasets.length < 2) return 0;
  const allPoints: { x: number; ym: number }[] = [];
  for (const ds of datasets) {
    const L = ds.L;
    const scaleX = Math.pow(L, invNu);
    const scaleM = Math.pow(L, betaNu);
    for (const p of ds.points) {
      const x = ((p.T - Tc) / Tc) * scaleX;
      if (x >= -6 && x <= 6) {
        allPoints.push({ x, ym: p.absM * scaleM });
      }
    }
  }
  if (allPoints.length < 6) return 1.0;
  allPoints.sort((a, b) => a.x - b.x);
  let errSum = 0.0;
  for (let i = 1; i < allPoints.length - 1; i++) {
    const x0 = allPoints[i - 1].x;
    const x1 = allPoints[i].x;
    const x2 = allPoints[i + 1].x;
    const y0 = allPoints[i - 1].ym;
    const y1 = allPoints[i].ym;
    const y2 = allPoints[i + 1].ym;
    const t = x2 > x0 ? (x1 - x0) / (x2 - x0) : 0.5;
    const yInterp = y0 + t * (y2 - y0);
    errSum += (y1 - yInterp) * (y1 - yInterp);
  }
  return Math.sqrt(errSum / (allPoints.length - 2));
}

export type { SweepCurvePoint };
