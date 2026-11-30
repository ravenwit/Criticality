// ============================================================================
// Fast Deterministic PRNG (Xoshiro128** / SplitMix32) for Monte Carlo Kernels
// ============================================================================

export class PRNG {
  private s0: number;
  private s1: number;
  private s2: number;
  private s3: number;

  constructor(seed: number = Date.now()) {
    this.s0 = this.splitMix32(seed);
    this.s1 = this.splitMix32(this.s0);
    this.s2 = this.splitMix32(this.s1);
    this.s3 = this.splitMix32(this.s2);
    if ((this.s0 | this.s1 | this.s2 | this.s3) === 0) {
      this.s0 = 1;
    }
  }

  private splitMix32(z: number): number {
    z = (z + 0x9e3779b9) | 0;
    z = Math.imul(z ^ (z >>> 16), 0x85ebca6b);
    z = Math.imul(z ^ (z >>> 13), 0xc2b2ae35);
    return (z ^ (z >>> 16)) >>> 0;
  }

  /** Returns a uniform unsigned 32-bit integer in [0, 2^32 - 1] */
  public nextUint32(): number {
    const s0 = this.s0;
    let s1 = this.s1;
    const s2 = this.s2;
    const s3 = this.s3;

    const r1 = Math.imul(s1, 5);
    const result = Math.imul((r1 << 7) | (r1 >>> 25), 9) >>> 0;
    const t = s1 << 9;

    this.s2 ^= s0;
    this.s3 ^= s1;
    this.s1 ^= s2;
    this.s0 ^= s3;

    this.s2 ^= t;
    this.s3 = ((this.s3 << 11) | (this.s3 >>> 21)) >>> 0;

    return result;
  }

  /** Returns a uniform float in [0, 1) */
  public nextFloat(): number {
    return this.nextUint32() * 2.3283064365386963e-10;
  }

  /** Returns a uniform integer in [0, maxExclusive - 1] */
  public nextInt(maxExclusive: number): number {
    return (this.nextFloat() * maxExclusive) | 0;
  }
}
