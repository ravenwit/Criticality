# Monte Carlo, Graph & Spectral Algorithms Reference

> **Navigation:** [Documentation Hub](../README.md) · [Interactive Dashboard](../index.html) · **Previous:** [Statistical Mechanics Theory](./statistical-mechanics.md) · **Next:** [Systems Engineering & Optimization](../architecture/engineering-and-optimization.md)

This reference describes the mathematical background and implementations in [`src/montecarlo.jl`](../../src/montecarlo.jl), [`src/analysis.jl`](../../src/analysis.jl), [`web/src/engine/algorithms.ts`](../../web/src/engine/algorithms.ts), and [`web/src/engine/analysis.ts`](../../web/src/engine/analysis.ts). Mathematical properties of an ideal algorithm do not guarantee that every implementation or parameter combination has those properties.

> **Before interpreting results:** Read [Algorithm and Results Limitations](./limitations.md), especially the antiferromagnetic-field, adaptive Wolff, browser dispatch, and Wang–Landau caveats.

---

## 1. Markov Chain Monte Carlo (MCMC) Detailed Balance Condition

To sample microstates $\mathbf{s}$ from the canonical Boltzmann distribution $\pi(\mathbf{s}) = Z^{-1} e^{-\beta \mathcal{H}(\mathbf{s})}$, a transition matrix $P(\mathbf{s} \to \mathbf{s}') = T(\mathbf{s} \to \mathbf{s}') A(\mathbf{s} \to \mathbf{s}')$ (proposal $T$ times acceptance $A$) must be **ergodic** (irreducible and aperiodic) and satisfy **detailed balance**:

$$\pi(\mathbf{s}) P(\mathbf{s} \to \mathbf{s}') = \pi(\mathbf{s}') P(\mathbf{s}' \to \mathbf{s}) \iff \frac{A(\mathbf{s} \to \mathbf{s}')}{A(\mathbf{s}' \to \mathbf{s})} = \frac{T(\mathbf{s}' \to \mathbf{s})}{T(\mathbf{s} \to \mathbf{s}')} e^{-\beta [\mathcal{H}(\mathbf{s}') - \mathcal{H}(\mathbf{s})]}$$

---

## 2. Single-Spin Local Dynamics (Dynamical Exponent $z_{\text{dyn}} \approx 2.167$)

All three single-spin algorithms incur $\mathcal{O}(zN)$ operations per sweep and suffer from **critical slowing down** near $T_c$, where the integrated autocorrelation time diverges as $\tau_{\text{int}} \propto L^{z_{\text{dyn}}}$ ($z_{\text{dyn}} \approx 2.167$ in 2D).

### 2.1 Metropolis-Hastings ([`metropolis_sweep!`](../../src/montecarlo.jl#L54-L84) / [`metropolisSweep`](../../web/src/engine/algorithms.ts#L133-L171))
- **Proposal:** Uniformly select a random site $i \in \{1, \dots, N\}$ ($T(\mathbf{s} \to \mathbf{s}') = T(\mathbf{s}' \to \mathbf{s}) = 1/N$) and propose $s_i \to -s_i$.
- **Acceptance:**
  $$A_{\text{Met}}(\Delta E_i) = \min\!\left(1, \; e^{-\beta \Delta E_i}\right), \qquad \Delta E_i = 2 s_i \left( J \sum_{j \in \partial i} s_j + h \right)$$
- **Zero-Field LUT Optimization:** When $h = 0$, $p = s_i \sum_{j \in \partial i} s_j \in \{-z_{\max}, \dots, +z_{\max}\}$ takes at most $2 z_{\max} + 1$ integer values (e.g., 9 for Square, 13 for Triangular). Precomputing $\text{LUT}[p] = e^{-2\beta J p}$ once per sweep eliminates all $N$ calls to `exp()` in the inner loop.

### 2.2 Glauber Dynamics ([`glauber_sweep!`](../../src/montecarlo.jl#L104-L119) / [`glauberSweep`](../../web/src/engine/algorithms.ts#L175-L196))
- **Acceptance:** Smooth logistic transition probability modeling continuous-time thermal bath relaxation:
  $$A_{\text{Glauber}}(\Delta E_i) = \frac{1}{1 + e^{\beta \Delta E_i}}$$
- **Detailed Balance Proof:**
  $$\frac{A_{\text{Glauber}}(\Delta E)}{A_{\text{Glauber}}(-\Delta E)} = \frac{1 + e^{-\beta \Delta E}}{1 + e^{\beta \Delta E}} = e^{-\beta \Delta E}$$

### 2.3 Chromatic Sublattice Checkerboard / Heat-Bath ([`checkerboard_sweep!`](../../src/montecarlo.jl#L124-L143) / [`checkerboardSweep`](../../web/src/engine/algorithms.ts#L200-L227))
- **Graph Coloring Decomposition:** Partition $V = \bigsqcup_{c=0}^{\chi_c - 1} V_c$ into independent sets ($\chi_c = 2$ for Square/Honeycomb/Cubic; $\chi_c = 3$ for Triangular/Kagome). Because no edge connects two sites in the same $V_c$, all spins in $V_c$ have **mutually fixed neighbors** and can be updated simultaneously (or sequentially in contiguous array order) from the exact conditional Boltzmann distribution:
  $$P(s_i^{\text{new}} = +1 \mid \{s_j\}_{j \in \partial i}) = \frac{1}{1 + e^{-2\beta h_i^{\text{loc}}}}, \qquad h_i^{\text{loc}} = J \sum_{j \in \partial i} s_j + h$$
- **Detailed Balance:** Each sublattice update preserves $\pi(\mathbf{s})$ via exact Gibbs sampling; iterating through $c = 0, \dots, \chi_c - 1$ satisfies **balance** ($\pi P = \pi$), which is sufficient for convergence to $\pi$.

---

## 3. Non-Local Cluster Algorithms ($z_{\text{dyn}} \approx 0.25$)

### 3.1 Wolff Single-Cluster Algorithm ([`wolff_step!`](../../src/montecarlo.jl#L148-L216) / [`wolffStep`](../../web/src/engine/algorithms.ts#L231-L298))

#### Construction & Exact $h \neq 0$ Detailed Balance Proof
1. Pick a random seed site $i_0 \in V$. Flip it immediately ($s_{i_0} \gets -s_{i_0}$) and push onto stack `bfs_stack`.
2. While stack is non-empty, pop $u$ and inspect each neighbor $v \in \partial u$. If $s_v$ matches the aligned state ($s_v = s_u^{\text{orig}}$ for $J > 0$; $s_v = -s_u^{\text{orig}}$ for bipartite $J < 0$), add $v$ to cluster $C$ with **Fortuin-Kasteleyn bond probability**:
   $$p_{\text{add}} = 1 - e^{-2\beta |J|}$$
   Flip $v$ immediately upon discovery (marking it visited in $\mathcal{O}(1)$ without a separate `visited` scan—solving v1 `BUG-04`) and record $v$ in `cluster_nodes`.
3. **Exact External-Field ($h \neq 0$) Detailed Balance Proof (Fixing v1 `BUG-02`):**
   Let $b$ be the number of satisfied boundary bonds broken across $\partial C$ in $\mathbf{s}$, and $b'$ be the number of previously unsatisfied boundary bonds across $\partial C$ that become satisfied in $\mathbf{s}'$. Every interior bond inside $C$ has identical probability in both directions, so the proposal ratio depends solely on the perimeter bonds that were **not** activated:
   $$\frac{T(\mathbf{s}' \to \mathbf{s})}{T(\mathbf{s} \to \mathbf{s}')} = \frac{(1 - p_{\text{add}})^{b'}}{(1 - p_{\text{add}})^b} = e^{-2\beta |J| (b' - b)}$$
   Meanwhile, the total energy change is $\Delta E = \Delta E_{\text{bond}} + \Delta E_h = 2|J|(b - b') - h \Delta M$, where $\Delta M = -2 \sum_{i \in C} s_i^{\text{orig}}$. Multiplying into the Metropolis-Hastings ratio:
   $$\frac{T(\mathbf{s}' \to \mathbf{s})}{T(\mathbf{s} \to \mathbf{s}')} e^{-\beta \Delta E} = e^{-2\beta |J|(b' - b)} \cdot e^{-2\beta |J|(b - b')} \cdot e^{-\beta \Delta E_h} = e^{-\beta \Delta E_h}$$
   The bond factors cancel **identically**, leaving the exact Zeeman acceptance probability:
   $$A_{\text{Wolff}}(C) = \min\!\left(1, \; e^{-\beta \Delta E_h}\right), \qquad \Delta E_h = -h \Delta M$$
   If rejected, we revert `spins[idx] = -spins[idx]` over `cluster_nodes[1:cluster_len]` in $\mathcal{O}(|C|)$ time.

#### Stopping-Time Bias Elimination & Adaptive Step Scheduling
Terminating a Wolff sweep via `while visited < N` introduces a subtle **Markov stopping-time bias**: because random seed selection weights clusters by $|C|/N$, ordered states with larger $|C|$ terminate the loop in fewer steps and are systematically over-sampled (verified directly on the exact 16-state $2 \times 2$ partition function test where `while visited < N` shifted $\langle e \rangle$ from exact $-0.5976$ to $-0.8109$).
- **Julia ([`wolff_sweep!`](../../src/montecarlo.jl)):** Executes one cluster update per sweep.
- **Web Lab ([`wolffSweep`](../../web/src/engine/algorithms.ts)):** Chooses the step count before the group of updates from an exponential moving average of previous cluster sizes:
  $$K_{\text{steps}} = \operatorname{clamp}\!\left(\operatorname{round}\!\left(\frac{N}{\overline{|C|}}\right), 1, 64\right)$$
  This avoids a within-group stopping rule based on the current group's realized sizes, but the history-dependent schedule alone does not establish unbiased measurements at group boundaries. The cap also prevents a guarantee of $\sim N$ spin visits. See [limitations](./limitations.md#22-wolff-sweep-size-and-adaptive-scheduling).

#### Exact $\mathbb{Z}_2$ Gauge Stabilization (Web Live Canvas)
When $h = 0$ and $J > 0$, flipping a giant percolating cluster ($|C| > 0.56 N$) on a 60 FPS display would invert the entire monitor between cyan and obsidian every 16 ms. Because $\mathcal{H}(-\mathbf{s}) = \mathcal{H}(\mathbf{s})$ identically at $h = 0$, composing the cluster flip with the exact global $\mathbb{Z}_2$ inversion $\mathbf{s} \to -\mathbf{s}$ flips the minority complement $V \setminus C$ instead while toggling a parity flag `z2GaugeSign *= -1`. Every energetic, correlation, spectral, and cluster observable is **100% invariant**, and multiplying the recorded magnetization by `z2GaugeSign` preserves the exact bimodal $\pm m_0$ switching trajectory in `m(t)` and `F(m)`.

### 3.2 Swendsen-Wang Multi-Cluster Algorithm ([`swendsen_wang_sweep!`](../../src/montecarlo.jl#L267-L331) / [`swendsenWangSweep`](../../web/src/engine/algorithms.ts#L345-L406))
1. **Bond Percolation:** For each undirected edge $(i, j)$ ($j > i$) with aligned spins, activate a Fortuin-Kasteleyn bond with probability $p_{\text{add}} = 1 - e^{-2\beta |J|}$ and merge components via path-compressed union-by-size Union-Find (`_uf_union!` / `ufUnion`) in $\mathcal{O}(zN \alpha(N))$ time.
2. **Exact Conditional External-Field Heat-Bath Orientation:** Given frozen FK bonds, all sites in cluster $C_r$ must share a single spin orientation $s_r \in \{+1, -1\}$ (for $J > 0$). Its marginal Boltzmann weight is $\propto \exp(\beta h |C_r| s_r)$, yielding the exact conditional Heat-Bath probability:
   $$P(s_r^{\text{new}} = +1) = \frac{1}{1 + e^{-2\beta h |C_r|}}$$
   At $h = 0$, this reduces to an unbiased fair coin ($P = 1/2$).

---

## 4. Generalized-Ensemble Methods

### 4.1 Parallel Tempering / Replica Exchange ([`parallel_tempering_step!`](../../src/montecarlo.jl#L424-L451) / [`parallelTemperingSweep`](../../web/src/engine/algorithms.ts#L410-L464))
Simulates $R$ non-interacting replicas at inverse temperatures $\beta_1 > \beta_2 > \dots > \beta_R$ with joint equilibrium distribution $\Pi(\mathbf{s}_1, \dots, \mathbf{s}_R) = \prod_{r=1}^R Z_r^{-1} e^{-\beta_r E(\mathbf{s}_r)}$. Alternating even and odd adjacent pairs $(r, r+1)$, a configuration swap is accepted with exact Metropolis probability:

$$A_{\text{swap}}(r \leftrightarrow r+1) = \min\!\Big(1, \; \exp\big[(\beta_r - \beta_{r+1})(E_r - E_{r+1})\big]\Big)$$

This allows low-temperature replicas trapped in glassy or frustrated local minima (such as antiferromagnetic `Kagome` or `Triangular` lattices) to diffuse up to high temperatures, decorrelate, and return to low temperatures.

### 4.2 Wang-Landau Flat-Histogram Density of States ([`wang_landau_simulation`](../../src/montecarlo.jl#L462-L542) / [`wangLandauSweep`](../../web/src/engine/algorithms.ts#L468-L609))
Estimates the microcanonical logarithmic density of states $\ln g(E)$ directly over discrete integer bond-energy bins $E_{\text{bond}} \in [-E_{\max}, +E_{\max}]$ ($2 E_{\max} + 1$ bins):
1. Propose a random single-spin flip $E_{\text{curr}} \to E_{\text{new}}$ and accept with probability:
   $$A_{\text{WL}}(E_{\text{curr}} \to E_{\text{new}}) = \min\!\left(1, \; e^{\ln g(E_{\text{curr}}) - \ln g(E_{\text{new}})}\right)$$
2. Update the visited bin: $\ln g(E) \gets \ln g(E) + \ln f$ and $H(E) \gets H(E) + 1$ (initialized with $\ln f = 1.0$).
3. When the visitation histogram satisfies the flatness criterion $\min_{E \in \text{vis}} H(E) \ge c_{\text{flat}} \cdot \overline{H}$ ($c_{\text{flat}} = 0.80$ in Julia, $0.78$ in Web), reset $H \gets 0$ and halve $\ln f \gets \frac{1}{2} \ln f$ until $\ln f < \ln f_{\min}$.
4. **Numerically Stable Canonical Reweighting:** Using the log-sum-exp shift $M(\beta) = \max_E [\ln g(E) - \beta E]$:
   $$w(E; \beta) = \exp\!\big(\ln g(E) - \beta E - M(\beta)\big), \qquad Z_{\text{rel}}(\beta) = \sum_E w(E; \beta)$$
   $$\langle e \rangle(T) = \frac{1}{N Z_{\text{rel}}} \sum_E E \, w(E), \qquad C_v(T) = \frac{\beta^2}{N}\!\left(\langle E^2 \rangle - \langle E \rangle^2\right), \qquad f_{\text{rel}}(T) = -\frac{T}{N}\!\left(\ln Z_{\text{rel}} + M(\beta)\right)$$

---

## 5. Graph Percolation, Spectral & Statistical Estimators

### 5.1 Hoshen-Kopelman Union-Find & Spanning Cluster Detection
Both [`identify_clusters`](../../src/montecarlo.jl#L340-L413) and [`identifyClusters`](../../web/src/engine/algorithms.ts#L613-L692) use disjoint-set forests with **path compression** and **union-by-size**, achieving amortized $\mathcal{O}(zN \alpha(N))$ runtime (where $\alpha$ is the inverse Ackermann function, $\alpha(N) \le 4$ for all practical $N$).
- Supports both **geometric spin domains** (`fkClusters = false`, $p_{\text{add}} = 1$) and **physical Fortuin-Kasteleyn clusters** (`fkClusters = true`, $p_{\text{add}} = 1 - e^{-2\beta |J|}$).
- Tracks each root cluster's unit-cell bounding box $[\min i, \max i] \times [\min j, \max j]$; a cluster is marked **spanning (percolating)** if it spans across the full linear extent $L - 1$.

### 5.2 Exact Arbitrary-$L$ 2D Fourier Transform, Connected $S(\mathbf{q})$ & Wiener-Khinchin $G(r)$
Let $m_{u_i, u_j}$ be the $L \times L$ Bravais unit-cell magnetization grid (averaging the 2 basis sites on `Honeycomb` and 3 basis sites on `Kagome`) with spatial mean $\bar{m} = L^{-2}\sum_{u_i, u_j} m_{u_i, u_j}$.
- **Transform Engine:** Both [`src/analysis.jl`](../../src/analysis.jl#L9-L135) and [`web/src/engine/fft.ts`](../../web/src/engine/fft.ts) run in-place Radix-2 Cooley-Tukey FFT ($\mathcal{O}(L^2 \log L)$) whenever $L$ is a power of 2 ($L \in \{8, 16, 32, 64\}$) and an exact separable DFT ($\mathcal{O}(L^3)$, cached twiddle tables in TypeScript) for non-power-of-2 sizes ($L \in \{24, 48, 96\}$)—completely eliminating zero-padding windowing artifacts!
- **Connected Static Structure Factor:**
  $$S_{\text{conn}}(\mathbf{q}) = \frac{1}{L^2} \left| \sum_{u_i=0}^{L-1} \sum_{u_j=0}^{L-1} (m_{u_i, u_j} - \bar{m}) \, e^{-2\pi i (q_x u_j + q_y u_i) / L} \right|^2$$
- **Wiener-Khinchin Connected Spatial Correlation:**
  $$G_{\text{conn}}(\Delta i, \Delta j) = \mathcal{F}_{2\text{D}}^{-1}\!\left[ S_{\text{conn}}(\mathbf{q}) \right](\Delta i, \Delta j)$$
  averaged along the principal lattice axes $(\Delta i = r, 0)$ and $(0, \Delta j = r)$ for $r \in \{0, \dots, \lfloor L/2 \rfloor\}$.

### 5.3 Second-Moment Correlation Length $\xi_{2\text{nd}}$ & Ornstein-Zernike Estimator
For the discrete lattice propagator $S(\mathbf{q}) \approx C / (\xi^{-2} + \hat{q}^2)$ where $\hat{q}^2 = 4\sin^2(q_x/2) + 4\sin^2(q_y/2)$:
1. **Ensemble Connected Estimator (Primary when $S_{\text{conn}}(0,0) = L^2 (\langle m^2 \rangle - \langle |m| \rangle^2)$ is sampled):**
   $$\xi_{2\text{nd}} = \frac{1}{2\sin(\pi/L)} \sqrt{\max\!\left(0, \; \frac{S_{\text{conn}}(0,0)}{\langle S(\mathbf{q}_1) \rangle} - 1\right)}, \qquad |\mathbf{q}_1| = \frac{2\pi}{L}$$
2. **Non-Zero-Mode Ornstein-Zernike Fallback (Web Single-Frame / Early Window):** Uses $\mathbf{q}_1 = (\pm 2\pi/L, 0), (0, \pm 2\pi/L)$ ($\hat{q}_1^2 = 4\sin^2(\pi/L)$) and $\mathbf{q}_{11} = (\pm 2\pi/L, \pm 2\pi/L)$ ($\hat{q}_{11}^2 = 2\hat{q}_1^2$):
   $$\xi_{\text{OZ}} = \sqrt{\frac{R - 1}{\hat{q}_{11}^2 - R \hat{q}_1^2}}, \qquad R = \frac{\langle S(\mathbf{q}_1) \rangle}{\langle S(\mathbf{q}_{11}) \rangle}$$
   Because neither $\mathbf{q}_1$ nor $\mathbf{q}_{11}$ sits at $\mathbf{q} = (0, 0)$, this estimator is **strictly immune to ferromagnetic Bragg condensate contamination** below $T_c$.
3. **1D Periodic Cosine Multiplicity (Julia [`correlation_length`](../../src/analysis.jl#L320-L350)):** Uses exact reflection weights $w_0 = 1$, $w_{L/2} = 1$ (for even $L$), and $w_r = 2$ ($1 \le r < L/2$) so constant modes satisfy $\sum_{r=0}^{L/2} w_r \cos(2\pi r / L) = 0$ identically (fixing v1 `BUG-01`).

### 5.4 Unbiased Autocorrelation $C(t)$ & Madras-Sokal $\tau_{\text{int}}$
Given a time series $x_1, \dots, x_M$ with sample mean $\bar{x}$ and variance $\sigma^2 = \frac{1}{M}\sum_{k=1}^M (x_k - \bar{x})^2$, we zero-pad to $N_{\text{pad}} = 2^{\lceil \log_2(2M) \rceil}$, apply the 1D FFT Wiener-Khinchin theorem, and normalize by the exact number of overlapping pairs $(M - t)$ (fixing v1 `BUG-03`):

$$C(t) = \frac{1}{\sigma^2 (M - t)} \sum_{k=1}^{M-t} (x_k - \bar{x})(x_{k+t} - \bar{x})$$

The integrated autocorrelation time $\tau_{\text{int}}$ is accumulated via **Madras-Sokal self-consistent windowing** ($c = 5.0$):

$$\tau_{\text{int}}(W) = \frac{1}{2} + \sum_{t=1}^{W} C(t), \qquad \text{stop at smallest } W \text{ where } W \ge c \, \tau_{\text{int}}(W) \text{ or } C(t) \le 0$$

The effective number of statistically independent samples is $M_{\text{eff}} = M / (2 \tau_{\text{int}})$.

### 5.5 Delete-1 Block Jackknife Error Estimator
For non-linear derived observables such as specific heat $C_v$, susceptibility $\chi$, and Binder cumulant $U_4$, naive standard errors underestimate correlated bias. Partitioning $M$ samples into $B$ contiguous blocks of size $M_{\text{blk}} = \lfloor M / B \rfloor \gg \tau_{\text{int}}$ and evaluating the estimator $\theta_{(-b)}$ with block $b$ omitted yields the asymptotically unbiased **Delete-1 Jackknife standard error** ([`jackknife_error`](../../src/observables.jl#L99-L122)):

$$\sigma_{\text{JK}} = \sqrt{\frac{B - 1}{B} \sum_{b=1}^{B} \left(\theta_{(-b)} - \bar{\theta}_{\text{JK}}\right)^2}, \qquad \bar{\theta}_{\text{JK}} = \frac{1}{B} \sum_{b=1}^{B} \theta_{(-b)}$$
