// ============================================================================
// Criticality v2 — Shared Engine Types & Worker Message Contracts
// ============================================================================

export type LatticeType = 'Square' | 'Triangular' | 'Honeycomb' | 'Kagome';
export type BoundaryType = 'Periodic' | 'Open';
export type AlgorithmType =
  | 'Metropolis'
  | 'Glauber'
  | 'Checkerboard'
  | 'Wolff'
  | 'SwendsenWang'
  | 'ParallelTempering'
  | 'WangLandau';

export type ColorMode = 'spin' | 'cluster' | 'energy' | 'activity';

export interface LatticeTopology {
  readonly type: LatticeType;
  readonly L: number;
  readonly N: number;
  readonly zMax: number;
  readonly numSublattices: number;
  readonly isBipartite: boolean;
  readonly bc: BoundaryType;
  readonly Tc: number;

  /** Flat adjacency table of length N * zMax.
   *  Neighbors of site `i` are at `neighborTable[i * zMax + k]` for `0 <= k < degree[i]`. */
  readonly neighborTable: Int32Array;
  readonly degree: Uint8Array;

  /** Chromatic sublattice partitioning for Checkerboard parallel updates */
  readonly sublattice: Uint8Array;
  readonly sublatticeOffsets: Int32Array; // Length numSublattices + 1
  readonly sublatticeSites: Int32Array;   // Length N

  /** Bravais unit-cell indices (cellI, cellJ) in [0, L-1] and basis index in [0, B-1] */
  readonly cellI: Int16Array;
  readonly cellJ: Int16Array;
  readonly basisId: Uint8Array;

  /** Exact Euclidean 2D site coordinates (x_i, y_i) with unit bond length = 1.0 */
  readonly coordsX: Float32Array;
  readonly coordsY: Float32Array;

  /** Flat array of non-wrapping bond segments [x1, y1, x2, y2, ...] for Canvas rendering */
  readonly bondSegments: Float32Array;
  /** Flat array of bond site index pairs [u1, v1, u2, v2, ...] matching bondSegments */
  readonly bondPairs: Int32Array;
}

export interface SimulationParams {
  lattice: LatticeType;
  L: number;
  bc: BoundaryType;
  T: number;
  J: number;
  h: number;
  algo: AlgorithmType;
  sweepsPerFrame: number;
  fkClusters: boolean; // true = Fortuin-Kasteleyn physical clusters; false = geometric spin domains
}

export interface RGLevelData {
  L: number;
  grid: Int8Array;       // Length L * L
  nnCorrelation: number; // Nearest-neighbor correlation G^(k)(1)
}

export interface WangLandauData {
  energies: number[];    // Energy per spin e
  lnG: number[];         // Relative log density of states ln g(E)
  reweightedT: number[]; // Temperature grid
  reweightedE: number[]; // Canonical <e>(T)
  reweightedCv: number[];// Canonical Cv(T)
  reweightedF: number[]; // Canonical Free Energy F(T)
  lnF: number;           // Current modification factor ln f
  sweeps: number;
}

export interface AnalysisSnapshot {
  /** 2D Structure factor S(kx, ky) centered at (0,0), size L * L */
  structureFactor: Float32Array;
  sfSize: number;
  /** Radial/axial correlation function G(r) for r = 0 .. L/2 */
  corrR: number[];
  corrG: number[];
  /** Second-moment correlation length ξ_2nd */
  xi: number;
  /** Autocorrelation C(t) and Madras-Sokal integrated autocorrelation time τ_int */
  autocorrT: number[];
  autocorrC: number[];
  tauInt: number;
  /** 4-level Block-Spin Renormalization Group tower (L -> L/2 -> L/4 -> L/8) */
  rgLevels: RGLevelData[];
  /** Order parameter probability distribution P(m) and Landau Free Energy F(m) = -ln P(m) */
  magBins: number[];
  probM: number[];
  freeEnergyM: number[];
  /** Wang-Landau density of states data (when WangLandau algorithm is active or cached) */
  wangLandau?: WangLandauData;
}

export interface FrameTickPayload {
  step: number;
  energyPerSpin: number;
  magPerSpin: number;
  absMagPerSpin: number;
  specificHeat: number;
  susceptibility: number;
  binderU4: number;
  numClusters: number;
  maxClusterSize: number;
  spanningClusterId: number;
  spins: Int8Array;
  localEnergy: Float32Array;
  flipActivity: Float32Array;
  clusterIds: Int32Array;
  analysis?: AnalysisSnapshot;
}

export interface SweepCurvePoint {
  T: number;
  E: number;
  absM: number;
  Cv: number;
  chi: number;
  U4: number;
  xi: number;
}

export interface SweepDataset {
  lattice: LatticeType;
  L: number;
  Tc: number;
  points: SweepCurvePoint[];
}

export const EXACT_TC: Record<LatticeType, number> = {
  Square: 2.0 / Math.log(1.0 + Math.SQRT2),            // ≈ 2.269185314
  Triangular: 4.0 / Math.log(3.0),                     // ≈ 3.640956907
  Honeycomb: 2.0 / Math.log(2.0 + Math.sqrt(3.0)),     // ≈ 1.518651478
  Kagome: 4.0 / Math.log(3.0 + 2.0 * Math.sqrt(3.0)),  // ≈ 2.143319440
};
