// ============================================================================
// Fast In-Place 1D & 2D Fourier Transform (`fft.ts`)
// - Uses Radix-2 Cooley-Tukey O(N log N) when N is a power of 2
// - Uses Cached-Twiddle O(N^2) Separable DFT when N is non-power-of-2 (e.g. L=24, 48, 96)
//   so periodic boundary conditions are 100% exact with zero padding artifacts.
// ============================================================================

export function nextPow2(n: number): number {
  let p = 1;
  while (p < n) p <<= 1;
  return p;
}

export function isPow2(n: number): boolean {
  return n > 0 && (n & (n - 1)) === 0;
}

interface TwiddleCache {
  cos: Float64Array;
  sin: Float64Array;
  tmpRe: Float64Array;
  tmpIm: Float64Array;
}

const dftCache = new Map<number, TwiddleCache>();

function getDftCache(n: number): TwiddleCache {
  let entry = dftCache.get(n);
  if (!entry) {
    const cos = new Float64Array(n * n);
    const sin = new Float64Array(n * n);
    for (let k = 0; k < n; k++) {
      for (let m = 0; m < n; m++) {
        const ang = (-2.0 * Math.PI * ((k * m) % n)) / n;
        cos[k * n + m] = Math.cos(ang);
        sin[k * n + m] = Math.sin(ang);
      }
    }
    entry = {
      cos,
      sin,
      tmpRe: new Float64Array(n),
      tmpIm: new Float64Array(n),
    };
    dftCache.set(n, entry);
  }
  return entry;
}

/**
 * In-place 1D Fourier Transform on complex arrays `(re, im)` of arbitrary length `n`.
 * @param invert If true, computes the inverse DFT/FFT (normalized by 1/n).
 */
export function fft1d(re: Float64Array, im: Float64Array, invert: boolean): void {
  const n = re.length;
  if (n <= 1) return;

  if (!isPow2(n)) {
    const { cos, sin, tmpRe, tmpIm } = getDftCache(n);
    const sgn = invert ? -1.0 : 1.0; // sin table stores -2πkm/n, so sgn=-1 flips to +2πkm/n
    const invN = invert ? 1.0 / n : 1.0;

    for (let k = 0; k < n; k++) {
      const rowBase = k * n;
      let sumRe = 0.0;
      let sumIm = 0.0;
      for (let m = 0; m < n; m++) {
        const c = cos[rowBase + m];
        const s = sgn * sin[rowBase + m];
        const rm = re[m];
        const imVal = im[m];
        sumRe += rm * c - imVal * s;
        sumIm += rm * s + imVal * c;
      }
      tmpRe[k] = sumRe * invN;
      tmpIm[k] = sumIm * invN;
    }

    for (let k = 0; k < n; k++) {
      re[k] = tmpRe[k];
      im[k] = tmpIm[k];
    }
    return;
  }

  // Bit-reversal permutation for power-of-2 length
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; j & bit; bit >>= 1) {
      j ^= bit;
    }
    j ^= bit;
    if (i < j) {
      const tr = re[i];
      re[i] = re[j];
      re[j] = tr;
      const ti = im[i];
      im[i] = im[j];
      im[j] = ti;
    }
  }

  for (let len = 2; len <= n; len <<= 1) {
    const halfLen = len >> 1;
    const ang = ((2.0 * Math.PI) / len) * (invert ? 1.0 : -1.0);
    const wlenRe = Math.cos(ang);
    const wlenIm = Math.sin(ang);

    for (let i = 0; i < n; i += len) {
      let wRe = 1.0;
      let wIm = 0.0;
      for (let j = 0; j < halfLen; j++) {
        const uIdx = i + j;
        const vIdx = uIdx + halfLen;
        const uRe = re[uIdx];
        const uIm = im[uIdx];
        const vRe = re[vIdx] * wRe - im[vIdx] * wIm;
        const vIm = re[vIdx] * wIm + im[vIdx] * wRe;

        re[uIdx] = uRe + vRe;
        im[uIdx] = uIm + vIm;
        re[vIdx] = uRe - vRe;
        im[vIdx] = uIm - vIm;

        const nextWRe = wRe * wlenRe - wIm * wlenIm;
        wIm = wRe * wlenIm + wIm * wlenRe;
        wRe = nextWRe;
      }
    }
  }

  if (invert) {
    const invN = 1.0 / n;
    for (let i = 0; i < n; i++) {
      re[i] *= invN;
      im[i] *= invN;
    }
  }
}

/**
 * In-place 2D Separable Fourier Transform on an `L × L` complex matrix stored row-major in `(re, im)`.
 * Works for any integer `L >= 2` (both power-of-2 and non-power-of-2).
 */
export function fft2d(
  re: Float64Array,
  im: Float64Array,
  L: number,
  invert: boolean
): void {
  const rowRe = new Float64Array(L);
  const rowIm = new Float64Array(L);

  // Transform rows
  for (let r = 0; r < L; r++) {
    const offset = r * L;
    for (let c = 0; c < L; c++) {
      rowRe[c] = re[offset + c];
      rowIm[c] = im[offset + c];
    }
    fft1d(rowRe, rowIm, invert);
    for (let c = 0; c < L; c++) {
      re[offset + c] = rowRe[c];
      im[offset + c] = rowIm[c];
    }
  }

  // Transform columns
  for (let c = 0; c < L; c++) {
    for (let r = 0; r < L; r++) {
      const idx = r * L + c;
      rowRe[r] = re[idx];
      rowIm[r] = im[idx];
    }
    fft1d(rowRe, rowIm, invert);
    for (let r = 0; r < L; r++) {
      const idx = r * L + c;
      re[idx] = rowRe[r];
      im[idx] = rowIm[r];
    }
  }
}
