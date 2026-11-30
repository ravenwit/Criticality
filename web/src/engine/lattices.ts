// ============================================================================
// Lattice Topology Builder (v2) — Contiguous Adjacency Tables, Chromatic
//                                 Sublattices, and Exact Euclidean Embeddings
// ============================================================================

import { BoundaryType, EXACT_TC, LatticeTopology, LatticeType } from './types';

function wrap(i: number, L: number): number {
  const m = i % L;
  return m < 0 ? m + L : m;
}

function inBounds(i: number, j: number, L: number): boolean {
  return i >= 0 && i < L && j >= 0 && j < L;
}

function packNeighbors(
  nbTable: Int32Array,
  degree: Uint8Array,
  zMax: number,
  site: number,
  candidates: number[]
): void {
  let count = 0;
  const base = site * zMax;
  for (let c = 0; c < candidates.length; c++) {
    const nb = candidates[c];
    if (nb === site) continue;
    let dup = false;
    for (let k = 0; k < count; k++) {
      if (nbTable[base + k] === nb) {
        dup = true;
        break;
      }
    }
    if (!dup && count < zMax) {
      nbTable[base + count] = nb;
      count++;
    }
  }
  degree[site] = count;
}

function buildSublatticeArrays(
  N: number,
  numSublattices: number,
  sublattice: Uint8Array
): { sublatticeOffsets: Int32Array; sublatticeSites: Int32Array } {
  const counts = new Int32Array(numSublattices);
  for (let i = 0; i < N; i++) {
    counts[sublattice[i]]++;
  }
  const sublatticeOffsets = new Int32Array(numSublattices + 1);
  for (let c = 0; c < numSublattices; c++) {
    sublatticeOffsets[c + 1] = sublatticeOffsets[c] + counts[c];
  }
  const cursor = new Int32Array(sublatticeOffsets);
  const sublatticeSites = new Int32Array(N);
  for (let i = 0; i < N; i++) {
    const c = sublattice[i];
    sublatticeSites[cursor[c]++] = i;
  }
  return { sublatticeOffsets, sublatticeSites };
}

function buildBondGeometry(
  N: number,
  zMax: number,
  neighborTable: Int32Array,
  degree: Uint8Array,
  coordsX: Float32Array,
  coordsY: Float32Array
): { bondSegments: Float32Array; bondPairs: Int32Array } {
  const segs: number[] = [];
  const pairs: number[] = [];
  // Only include non-wrapping interior bonds (length <= 1.35) so periodic wrap lines don't clutter canvas
  const maxDistSq = 1.35 * 1.35;

  for (let u = 0; u < N; u++) {
    const d = degree[u];
    const base = u * zMax;
    const xu = coordsX[u];
    const yu = coordsY[u];
    for (let k = 0; k < d; k++) {
      const v = neighborTable[base + k];
      if (v > u) {
        const xv = coordsX[v];
        const yv = coordsY[v];
        const dx = xv - xu;
        const dy = yv - yu;
        if (dx * dx + dy * dy <= maxDistSq) {
          segs.push(xu, yu, xv, yv);
          pairs.push(u, v);
        }
      }
    }
  }

  return {
    bondSegments: new Float32Array(segs),
    bondPairs: new Int32Array(pairs),
  };
}

export function buildLatticeTopology(
  type: LatticeType,
  L: number,
  bc: BoundaryType
): LatticeTopology {
  const periodic = bc === 'Periodic';
  const sqrt3 = Math.sqrt(3.0);
  const sqrt3_2 = 0.5 * sqrt3;

  if (type === 'Square') {
    const N = L * L;
    const zMax = 4;
    const numSublattices = 2;
    const neighborTable = new Int32Array(N * zMax).fill(-1);
    const degree = new Uint8Array(N);
    const sublattice = new Uint8Array(N);
    const cellI = new Int16Array(N);
    const cellJ = new Int16Array(N);
    const basisId = new Uint8Array(N);
    const coordsX = new Float32Array(N);
    const coordsY = new Float32Array(N);

    const idx = (i: number, j: number) => i * L + j;

    for (let i = 0; i < L; i++) {
      for (let j = 0; j < L; j++) {
        const s = idx(i, j);
        const cands: number[] = [];
        if (periodic) {
          cands.push(
            idx(wrap(i - 1, L), j),
            idx(wrap(i + 1, L), j),
            idx(i, wrap(j - 1, L)),
            idx(i, wrap(j + 1, L))
          );
        } else {
          if (i > 0) cands.push(idx(i - 1, j));
          if (i < L - 1) cands.push(idx(i + 1, j));
          if (j > 0) cands.push(idx(i, j - 1));
          if (j < L - 1) cands.push(idx(i, j + 1));
        }
        packNeighbors(neighborTable, degree, zMax, s, cands);
        sublattice[s] = (i + j) & 1;
        cellI[s] = i;
        cellJ[s] = j;
        basisId[s] = 0;
        coordsX[s] = j;
        coordsY[s] = i;
      }
    }

    const { sublatticeOffsets, sublatticeSites } = buildSublatticeArrays(
      N,
      numSublattices,
      sublattice
    );
    const { bondSegments, bondPairs } = buildBondGeometry(
      N,
      zMax,
      neighborTable,
      degree,
      coordsX,
      coordsY
    );

    return {
      type,
      L,
      N,
      zMax,
      numSublattices,
      isBipartite: !periodic || L % 2 === 0,
      bc,
      Tc: EXACT_TC.Square,
      neighborTable,
      degree,
      sublattice,
      sublatticeOffsets,
      sublatticeSites,
      cellI,
      cellJ,
      basisId,
      coordsX,
      coordsY,
      bondSegments,
      bondPairs,
    };
  }

  if (type === 'Triangular') {
    const N = L * L;
    const zMax = 6;
    const numSublattices = 3;
    const neighborTable = new Int32Array(N * zMax).fill(-1);
    const degree = new Uint8Array(N);
    const sublattice = new Uint8Array(N);
    const cellI = new Int16Array(N);
    const cellJ = new Int16Array(N);
    const basisId = new Uint8Array(N);
    const coordsX = new Float32Array(N);
    const coordsY = new Float32Array(N);

    const idx = (i: number, j: number) => i * L + j;
    const offsets = [
      [1, 0],
      [-1, 0],
      [0, 1],
      [0, -1],
      [1, 1],
      [-1, -1],
    ];

    for (let i = 0; i < L; i++) {
      for (let j = 0; j < L; j++) {
        const s = idx(i, j);
        const cands: number[] = [];
        for (const [di, dj] of offsets) {
          const ni = i + di;
          const nj = j + dj;
          if (periodic) {
            cands.push(idx(wrap(ni, L), wrap(nj, L)));
          } else if (inBounds(ni, nj, L)) {
            cands.push(idx(ni, nj));
          }
        }
        packNeighbors(neighborTable, degree, zMax, s, cands);
        sublattice[s] = (i + j) % 3;
        cellI[s] = i;
        cellJ[s] = j;
        basisId[s] = 0;
        // Euclidean unit-distance coordinates: a1 = (1, 0), a2 = (-1/2, √3/2)
        // Shift x by +0.5*L so all coords are positive for clean viewport centering
        coordsX[s] = j - 0.5 * i + 0.5 * L;
        coordsY[s] = sqrt3_2 * i;
      }
    }

    const { sublatticeOffsets, sublatticeSites } = buildSublatticeArrays(
      N,
      numSublattices,
      sublattice
    );
    const { bondSegments, bondPairs } = buildBondGeometry(
      N,
      zMax,
      neighborTable,
      degree,
      coordsX,
      coordsY
    );

    return {
      type,
      L,
      N,
      zMax,
      numSublattices,
      isBipartite: false,
      bc,
      Tc: EXACT_TC.Triangular,
      neighborTable,
      degree,
      sublattice,
      sublatticeOffsets,
      sublatticeSites,
      cellI,
      cellJ,
      basisId,
      coordsX,
      coordsY,
      bondSegments,
      bondPairs,
    };
  }

  if (type === 'Honeycomb') {
    const N = 2 * L * L;
    const zMax = 3;
    const numSublattices = 2;
    const neighborTable = new Int32Array(N * zMax).fill(-1);
    const degree = new Uint8Array(N);
    const sublattice = new Uint8Array(N);
    const cellI = new Int16Array(N);
    const cellJ = new Int16Array(N);
    const basisId = new Uint8Array(N);
    const coordsX = new Float32Array(N);
    const coordsY = new Float32Array(N);

    const idx = (i: number, j: number, s: number) => 2 * (i * L + j) + s;

    for (let i = 0; i < L; i++) {
      for (let j = 0; j < L; j++) {
        // Brick/Hexagonal Euclidean layout: a1 = (√3, 0), a2 = (√3/2, 3/2)
        // Wait: match exact bond topology:
        // A(i,j) connects to B(i,j), B(i-1,j), B(i,j-1).
        // With a_j = (√3/2, 3/2), a_i = (-√3/2, 3/2), δ_B = (0, 1), all 3 bonds have length 1.0!
        // We can also rotate by 45° so the grid sits horizontally in a rectangular viewport:
        // Or use standard horizontal honeycomb rows where i is vertical and j is horizontal:
        // Let's check: if A(i,j) connects to B(i,j), B(i-1,j), B(i,j-1),
        // rotating (a_j + a_i) gives vertical axis and (a_j - a_i) gives horizontal axis.
        const rx = sqrt3_2 * (j - i) + sqrt3_2 * L;
        const ry = 1.5 * (j + i);

        // Site A (s = 0)
        const sA = idx(i, j, 0);
        const candsA: number[] = [idx(i, j, 1)];
        if (periodic) {
          candsA.push(idx(wrap(i - 1, L), j, 1), idx(i, wrap(j - 1, L), 1));
        } else {
          if (i > 0) candsA.push(idx(i - 1, j, 1));
          if (j > 0) candsA.push(idx(i, j - 1, 1));
        }
        packNeighbors(neighborTable, degree, zMax, sA, candsA);
        sublattice[sA] = 0;
        cellI[sA] = i;
        cellJ[sA] = j;
        basisId[sA] = 0;
        coordsX[sA] = rx;
        coordsY[sA] = ry;

        // Site B (s = 1)
        const sB = idx(i, j, 1);
        const candsB: number[] = [idx(i, j, 0)];
        if (periodic) {
          candsB.push(idx(wrap(i + 1, L), j, 0), idx(i, wrap(j + 1, L), 0));
        } else {
          if (i < L - 1) candsB.push(idx(i + 1, j, 0));
          if (j < L - 1) candsB.push(idx(i, j + 1, 0));
        }
        packNeighbors(neighborTable, degree, zMax, sB, candsB);
        sublattice[sB] = 1;
        cellI[sB] = i;
        cellJ[sB] = j;
        basisId[sB] = 1;
        coordsX[sB] = rx;
        coordsY[sB] = ry + 1.0;
      }
    }

    const { sublatticeOffsets, sublatticeSites } = buildSublatticeArrays(
      N,
      numSublattices,
      sublattice
    );
    const { bondSegments, bondPairs } = buildBondGeometry(
      N,
      zMax,
      neighborTable,
      degree,
      coordsX,
      coordsY
    );

    return {
      type,
      L,
      N,
      zMax,
      numSublattices,
      isBipartite: true,
      bc,
      Tc: EXACT_TC.Honeycomb,
      neighborTable,
      degree,
      sublattice,
      sublatticeOffsets,
      sublatticeSites,
      cellI,
      cellJ,
      basisId,
      coordsX,
      coordsY,
      bondSegments,
      bondPairs,
    };
  }

  // 4. Kagome Lattice (N = 3 L^2, z = 4, Tripartite χ_c = 3)
  const N = 3 * L * L;
  const zMax = 4;
  const numSublattices = 3;
  const neighborTable = new Int32Array(N * zMax).fill(-1);
  const degree = new Uint8Array(N);
  const sublattice = new Uint8Array(N);
  const cellI = new Int16Array(N);
  const cellJ = new Int16Array(N);
  const basisId = new Uint8Array(N);
  const coordsX = new Float32Array(N);
  const coordsY = new Float32Array(N);

  const idx = (i: number, j: number, s: number) => 3 * (i * L + j) + s;

  for (let i = 0; i < L; i++) {
    for (let j = 0; j < L; j++) {
      const bx = 2.0 * i + 1.0 * j;
      const by = sqrt3 * j;

      // Site 0
      const s0 = idx(i, j, 0);
      const cands0: number[] = [idx(i, j, 1), idx(i, j, 2)];
      if (periodic) {
        cands0.push(idx(i, wrap(j - 1, L), 2), idx(wrap(i - 1, L), j, 1));
      } else {
        if (j > 0) cands0.push(idx(i, j - 1, 2));
        if (i > 0) cands0.push(idx(i - 1, j, 1));
      }
      packNeighbors(neighborTable, degree, zMax, s0, cands0);
      sublattice[s0] = 0;
      cellI[s0] = i;
      cellJ[s0] = j;
      basisId[s0] = 0;
      coordsX[s0] = bx;
      coordsY[s0] = by;

      // Site 1
      const s1 = idx(i, j, 1);
      const cands1: number[] = [idx(i, j, 0), idx(i, j, 2)];
      if (periodic) {
        cands1.push(
          idx(wrap(i + 1, L), j, 0),
          idx(wrap(i + 1, L), wrap(j - 1, L), 2)
        );
      } else {
        if (i < L - 1) cands1.push(idx(i + 1, j, 0));
        if (i < L - 1 && j > 0) cands1.push(idx(i + 1, j - 1, 2));
      }
      packNeighbors(neighborTable, degree, zMax, s1, cands1);
      sublattice[s1] = 1;
      cellI[s1] = i;
      cellJ[s1] = j;
      basisId[s1] = 1;
      coordsX[s1] = bx + 1.0;
      coordsY[s1] = by;

      // Site 2
      const s2 = idx(i, j, 2);
      const cands2: number[] = [idx(i, j, 0), idx(i, j, 1)];
      if (periodic) {
        cands2.push(
          idx(i, wrap(j + 1, L), 0),
          idx(wrap(i - 1, L), wrap(j + 1, L), 1)
        );
      } else {
        if (j < L - 1) cands2.push(idx(i, j + 1, 0));
        if (i > 0 && j < L - 1) cands2.push(idx(i - 1, j + 1, 1));
      }
      packNeighbors(neighborTable, degree, zMax, s2, cands2);
      sublattice[s2] = 2;
      cellI[s2] = i;
      cellJ[s2] = j;
      basisId[s2] = 2;
      coordsX[s2] = bx + 0.5;
      coordsY[s2] = by + sqrt3_2;
    }
  }

  const { sublatticeOffsets, sublatticeSites } = buildSublatticeArrays(
    N,
    numSublattices,
    sublattice
  );
  const { bondSegments, bondPairs } = buildBondGeometry(
    N,
    zMax,
    neighborTable,
    degree,
    coordsX,
    coordsY
  );

  return {
    type,
    L,
    N,
    zMax,
    numSublattices,
    isBipartite: false,
    bc,
    Tc: EXACT_TC.Kagome,
    neighborTable,
    degree,
    sublattice,
    sublatticeOffsets,
    sublatticeSites,
    cellI,
    cellJ,
    basisId,
    coordsX,
    coordsY,
    bondSegments,
    bondPairs,
  };
}
