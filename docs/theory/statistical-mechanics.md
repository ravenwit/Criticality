# Theoretical Foundations: Statistical Mechanics & Critical Phenomena

> **Navigation:** [Documentation Hub](../README.md) · [Interactive Dashboard](../index.html) · **Previous:** [Julia Tutorials](../user-guide/julia-tutorials.md) · **Next:** [Algorithms & Estimators](./algorithms-and-estimators.md)

This document establishes the mathematical physics underlying **Criticality v2** (`IsingPhaseSim.jl` and `Criticality Web`), connecting every theoretical identity directly to its implementation in [`src/`](../../src/) and [`web/src/engine/`](../../web/src/engine/).

---

## 1. The Lattice Ising Model & Canonical Ensemble

Consider an undirected graph $G = (V, E)$ with $|V| = N$ lattice sites and nearest-neighbor bond set $E = \{\langle i, j \rangle\}$. Each site $i \in V$ carries a classical binary spin variable $s_i \in \{-1, +1\}$, forming a microstate $\mathbf{s} = (s_1, \dots, s_N) \in \{-1, +1\}^N$.

### 1.1 Hamiltonian
The total energy of microstate $\mathbf{s}$ with exchange coupling $J \in \mathbb{R}$ and uniform longitudinal magnetic field $h \in \mathbb{R}$ is:

$$\mathcal{H}(\mathbf{s}) = -J \sum_{\langle i, j \rangle \in E} s_i s_j - h \sum_{i \in V} s_i$$

where each undirected bond $\langle i, j \rangle$ is counted **strictly once** (`j > i` in [`bond_energy_sum`](../../src/ising.jl#L16-L32) and [`computeMacroscopicState`](../../web/src/engine/algorithms.ts#L75-L106)).

- **$J > 0$ (Ferromagnetic):** Parallel neighbor alignment ($s_i s_j = +1$) lowers the energy by $-J$.
- **$J < 0$ (Antiferromagnetic):** Antiparallel neighbor alignment ($s_i s_j = -1$) lowers the energy. On bipartite lattices ($\chi_c = 2$), this drives Néel staggered ordering; on non-bipartite triangular/kagome lattices ($\chi_c = 3$), it produces **geometric frustration**.
- **$h = 0$ ($\mathbb{Z}_2$ Symmetry):** $\mathcal{H}(-\mathbf{s}) = \mathcal{H}(\mathbf{s})$ is invariant under global spin inversion $s_i \to -s_i \; \forall i \in V$.

### 1.2 Local Site Energy & Single-Spin Flip Energy Change
For any site $i$, the local effective field is $h_i^{\text{loc}} = J \sum_{j \in \partial i} s_j + h$, giving:

$$e_i = -s_i \left( J \sum_{j \in \partial i} s_j + h \right)$$

Note that because each bond touches two sites, $\sum_{i=1}^N e_i = -2J \sum_{\langle i,j \rangle} s_i s_j - h \sum_i s_i$ (twice the bond energy plus the field energy). Flipping a single spin $s_i \to -s_i$ produces the exact energy change:

$$\Delta E_i = \mathcal{H}(\mathbf{s}') - \mathcal{H}(\mathbf{s}) = 2 s_i \left( J \sum_{j \in \partial i} s_j + h \right) = -2 e_i$$

Implemented identically in [`delta_energy`](../../src/ising.jl#L75-L79) (Julia) and [`metropolisSweep`](../../web/src/engine/algorithms.ts#L133-L171) (TypeScript).

### 1.3 Canonical Partition Function & Fluctuation-Dissipation Identities
Setting Boltzmann's constant $k_B = 1$ and inverse temperature $\beta = 1 / T$, the Boltzmann probability of microstate $\mathbf{s}$ is:

$$P_\beta(\mathbf{s}) = \frac{1}{Z(\beta, h)} e^{-\beta \mathcal{H}(\mathbf{s})}, \qquad Z(\beta, h) = \sum_{\mathbf{s} \in \{-1, +1\}^N} e^{-\beta \mathcal{H}(\mathbf{s})}$$

Define the intensive energy per spin $e = \mathcal{H}(\mathbf{s}) / N$ and intensive magnetization per spin $m = \frac{1}{N} \sum_{i=1}^N s_i$. Differentiating the Helmholtz free energy per spin $f(\beta, h) = -\frac{1}{\beta N} \ln Z(\beta, h)$ yields the exact canonical fluctuation-dissipation theorems:

| Observable | Thermodynamic Definition | Monte Carlo Variance Estimator | Implementation |
| :--- | :---: | :---: | :--- |
| **Mean Energy** | $\langle e \rangle = -\frac{1}{N} \frac{\partial \ln Z}{\partial \beta}$ | $\frac{1}{K}\sum_{t=1}^K e_t$ | [`mean_energy`](../../src/observables.jl#L53) |
| **Order Parameter** | $\langle \lvert m \rvert \rangle$ (finite-$N$ proxy for spontaneous $m_0$) | $\frac{1}{K}\sum_{t=1}^K \lvert m_t \rvert$ | [`mean_abs_magnetization`](../../src/observables.jl#L56) |
| **Specific Heat** | $C_v = \frac{\partial \langle e \rangle}{\partial T} = \frac{\beta^2}{N} \operatorname{Var}(\mathcal{H})$ | $\beta^2 N \left(\langle e^2 \rangle - \langle e \rangle^2\right)$ | [`specific_heat`](../../src/observables.jl#L64-L70) |
| **Susceptibility** | $\chi = \left.\frac{\partial \langle \lvert m \rvert \rangle}{\partial h}\right\|_{h=0}$ | $\beta N \left(\langle m^2 \rangle - \langle \lvert m \rvert \rangle^2\right)$ | [`susceptibility`](../../src/observables.jl#L75-L81) |
| **Binder Cumulant** | $U_4 = 1 - \frac{\langle m^4 \rangle}{3 \langle m^2 \rangle^2}$ | $1 - \frac{\frac{1}{K}\sum m_t^4}{3 \left(\frac{1}{K}\sum m_t^2\right)^2}$ | [`binder_cumulant`](../../src/observables.jl#L86-L90) |

> **Why $\langle |m| \rangle$ instead of $\langle m \rangle$ in finite systems?**  
> On any finite lattice ($N < \infty$) at $h = 0$, the exact $\mathbb{Z}_2$ symmetry implies $\langle m \rangle = 0$ identically at all $T > 0$ because an ergodic Markov chain tunnels between $+m_0$ and $-m_0$. Using $\langle |m| \rangle$ and $\operatorname{Var}(|m|) = \langle m^2 \rangle - \langle |m| \rangle^2$ properly captures the broken-symmetry order parameter and connected susceptibility below $T_c$ while matching the unbroken paramagnetic susceptibility $\beta N \langle m^2 \rangle$ up to a finite-size Gaussian constant above $T_c$.

---

## 2. Lattice Geometries, Chromatic Partitions & Exact Critical Temperatures

All 2D geometries in **Criticality v2** are embedded in $\mathbb{R}^2$ such that **every nearest-neighbor bond has exact Euclidean length $1.0$** and every lattice carries a **valid proper vertex coloring** of chromatic number $\chi_c \in \{2, 3\}$ (no two adjacent vertices share a color):

| Lattice | Dimension | Sites $N$ | Coord. $z$ | Chromatic $\chi_c$ | Bipartite? | Exact Critical Condition ($J=1, h=0$) | Exact $T_c$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Square** | 2D | $L^2$ | 4 | 2 | Yes (even $L$) | $\sinh(2\beta_c) = 1$ | $\dfrac{2}{\ln(1+\sqrt{2})} \approx 2.2691853$ |
| **Triangular** | 2D | $L^2$ | 6 | 3 | No | $e^{4\beta_c} = 3$ | $\dfrac{4}{\ln 3} \approx 3.6409569$ |
| **Honeycomb** | 2D | $2L^2$ | 3 | 2 | Yes | $\cosh(2\beta_c) = 2$ | $\dfrac{2}{\ln(2+\sqrt{3})} \approx 1.5186515$ |
| **Kagome** | 2D | $3L^2$ | 4 | 3 | No | $e^{4\beta_c} = 3 + 2\sqrt{3}$ | $\dfrac{4}{\ln(3+2\sqrt{3})} \approx 2.1433194$ |
| **Cubic** *(Julia)* | 3D | $L^3$ | 6 | 2 | Yes (even $L$) | High-precision MC / Bootstrap | $\approx 4.511523$ |

### 2.1 Kramers-Wannier Duality & Star-Triangle Verification
1. **Square (Self-Dual):** Kramers-Wannier duality maps the high-temperature expansion at $\beta$ to the low-temperature expansion at $\beta^*$ via $\sinh(2\beta)\sinh(2\beta^*) = 1$. At the self-dual fixed point $\beta = \beta^* = \beta_c$, $\sinh(2\beta_c) = 1 \implies e^{2\beta_c} = 1 + \sqrt{2}$.
2. **Honeycomb $\leftrightarrow$ Triangular Duality:** The Honeycomb lattice ($z = 3$) is the planar dual of the Triangular lattice ($z = 6$), satisfying $\sinh(2\beta_c^{\text{HC}}) \sinh(2\beta_c^{\text{Tri}}) = 1$:
   - $\sinh(2\beta_c^{\text{HC}}) = \sqrt{\cosh^2(2\beta_c^{\text{HC}}) - 1} = \sqrt{4 - 1} = \sqrt{3}$
   - $\sinh(2\beta_c^{\text{Tri}}) = \frac{1}{2}(\sqrt{3} - 1/\sqrt{3}) = \frac{1}{\sqrt{3}}$
   - Product: $\sqrt{3} \cdot \frac{1}{\sqrt{3}} = 1$.
3. **Kagome (Decoration + Star-Triangle):** Applying a star-triangle transformation to each corner-sharing triangle of the Kagome lattice maps it onto a decorated Honeycomb lattice, yielding Syozi's exact critical point $e^{4\beta_c} = 3 + 2\sqrt{3}$.

### 2.2 Geometric Frustration ($J < 0$)
On bipartite lattices (`Square` with even $L$, `Honeycomb`, `Cubic`), the staggered gauge transformation $s_i \to (-1)^{c(i)} s_i$ (where $c(i) \in \{0, 1\}$ is the bipartition color) maps $J \to -J$ exactly at $h = 0$: the antiferromagnetic transition occurs at the exact same $T_c$ as the ferromagnet, with Bragg peaks shifting from $\mathbf{k} = (0, 0)$ to $(\pi, \pi)$.

On **non-bipartite** lattices (`Triangular`, `Kagome`, $\chi_c = 3$), every elementary triangle contains an odd cycle of length 3, so $s_i s_j + s_j s_k + s_k s_i \ge -1$ (at least one of the three bonds is always unsatisfied for $J < 0$). As shown by Wannier (1950) and Kano & Naya (1953), this suppresses long-range order down to $T_c = 0$ with extensive residual zero-point entropy ($S_0 / N \approx 0.3231$ on Triangular, $S_0 / N \approx 0.5018$ on Kagome). Because Fortuin-Kasteleyn bond percolation breaks down on frustrated odd cycles, both engines automatically fall back from `Wolff` / `Swendsen-Wang` to `Metropolis` (or `Parallel Tempering`) when $J < 0$ on non-bipartite graphs.

---

## 3. Universality, Critical Exponents & Scaling Relations

Near a continuous (second-order) phase transition, introduce the dimensionless reduced temperature $t = (T - T_c) / T_c$. As $t \to 0$ in the thermodynamic limit ($L \to \infty$), singular observables obey power laws governed exclusively by spatial dimension $d$ and order-parameter symmetry ($\mathbb{Z}_2$), independent of microscopic lattice geometry (`Square`, `Triangular`, `Honeycomb`, `Kagome` all share the **exact same 2D Ising universality class**):

$$\xi(t) \sim |t|^{-\nu}, \qquad m(t) \sim (-t)^{\beta} \; (t < 0), \qquad \chi(t) \sim |t|^{-\gamma}, \qquad C_v(t) \sim |t|^{-\alpha}$$
$$G(r) \big|_{T=T_c} \sim r^{-(d - 2 + \eta)}, \qquad m(h) \big|_{T=T_c} \sim |h|^{1/\delta}$$

| Exponent | Physical Meaning | Exact 2D Ising ($d=2$) | 3D Ising ($d=3$, Conformal Bootstrap) | Mean-Field ($d \ge 4$) |
| :---: | :--- | :---: | :---: | :---: |
| $\nu$ | Correlation length divergence | $1$ | $0.629971(4)$ | $1/2$ |
| $\beta$ | Spontaneous magnetization | $1/8 = 0.125$ | $0.326419(3)$ | $1/2$ |
| $\gamma$ | Magnetic susceptibility | $7/4 = 1.75$ | $1.237075(10)$ | $1$ |
| $\alpha$ | Specific heat divergence | $0$ ($\ln\lvert t\rvert$) | $0.11008(1)$ | $0$ (jump) |
| $\eta$ | Anomalous dimension at $T_c$ | $1/4 = 0.25$ | $0.036298(2)$ | $0$ |
| $\delta$ | Critical isotherm | $15$ | $4.78984(1)$ | $3$ |

### Scaling Laws Verified by the 2D Exact Values
- **Rushbrooke:** $\alpha + 2\beta + \gamma = 0 + 2(1/8) + 7/4 = 2$
- **Widom:** $\gamma = \beta(\delta - 1) = (1/8)(14) = 7/4$
- **Fisher:** $\gamma = \nu(2 - \eta) = 1 \cdot (2 - 1/4) = 7/4$
- **Josephson Hyperscaling:** $d\nu = 2 - \alpha \implies 2(1) = 2 - 0$

---

## 4. Finite-Size Scaling (FSS) & Binder Cumulant Theory

On a finite periodic lattice of linear size $L$, the correlation length cannot exceed $L$. Replacing $\xi \to L$ in the scaling ansatz gives the **Finite-Size Scaling (FSS) hypothesis** for any singular observable $O(T, L) \sim |t|^{-\kappa}$:

$$O(T, L) = L^{\kappa / \nu} \, \tilde{O}\!\left( t \, L^{1/\nu} \right), \qquad t = \frac{T - T_c}{T_c}$$

Specifically, for the order parameter ($\kappa = -\beta$) and susceptibility ($\kappa = +\gamma$):

$$\langle |m| \rangle(T, L) \, L^{\beta / \nu} = \tilde{\mathcal{M}}\!\left( \frac{T - T_c}{T_c} L^{1/\nu} \right), \qquad \chi(T, L) \, L^{-\gamma / \nu} = \tilde{\mathcal{X}}\!\left( \frac{T - T_c}{T_c} L^{1/\nu} \right)$$

Plotting the rescaled left-hand side against $x = t L^{1/\nu}$ collapses all distinct system sizes $L_1 < L_2 < L_3 < \dots$ onto a single universal curve $\tilde{\mathcal{M}}(x)$ or $\tilde{\mathcal{X}}(x)$ **if and only if** $(T_c, 1/\nu, \beta/\nu, \gamma/\nu)$ match the true universality class!

### Binder Fourth-Order Cumulant $U_4(T, L)$
Because $m^4$ and $(m^2)^2$ both carry the same scaling dimension $L^{-4\beta/\nu}$, the dimensionless ratio

$$U_4(T, L) = 1 - \frac{\langle m^4 \rangle}{3 \langle m^2 \rangle^2} = \tilde{U}\!\left( t \, L^{1/\nu} \right)$$

has **zero scaling prefactor** ($\kappa = 0$):
- **Ordered limit ($T \to 0$):** $P(m) \to \frac{1}{2}\delta(m - m_0) + \frac{1}{2}\delta(m + m_0) \implies \langle m^4 \rangle = \langle m^2 \rangle^2 \implies U_4 \to \frac{2}{3}$.
- **Disordered limit ($T \to \infty$):** By the Central Limit Theorem, $P(m)$ is Gaussian with $\langle m^4 \rangle = 3 \langle m^2 \rangle^2 \implies U_4 \to 0$.
- **Critical Point ($t = 0$):** $U_4(T_c, L) = \tilde{U}(0)$ is asymptotically **independent of $L$** ($U_4^* \approx 0.61069$ for 2D Square PBC). Thus the curves $U_4(T, L_1)$ and $U_4(T, L_2)$ intersect sharply at $T = T_c$, providing a finite-size-shift-free estimator of $T_c$ (implemented via continuous linear interpolation in [`finite_size_scaling`](../../src/analysis.jl#L425-L479) and [`extractFSSEstimates`](../../web/src/engine/analysis.ts#L342-L420)).

---

## 5. Landau Free Energy & Real-Space Renormalization Group (RG)

### 5.1 Effective Landau Free Energy Functional
At fixed $(T, h)$ on a finite lattice, the marginal probability density $P(m)$ of the macroscopic order parameter defines the dimensionless Landau free energy surface:

$$\beta F(m) = -\ln P(m) + \text{const} \approx a_0(T - T_c)\, m^2 + u\, m^4 - \beta h\, m$$

- For $T > T_c$ ($a_0(T - T_c) > 0$), $\beta F(m)$ is a single convex well centered at $m = 0$.
- For $T < T_c$ ($a_0(T - T_c) < 0$), the origin becomes an unstable local maximum separated by a free-energy barrier $\Delta F \propto \sigma L^{d-1}$ (where $\sigma$ is the interface tension) between two degenerate minima at $\pm m_0$.
- Switching on $h \neq 0$ tilts the double well linearly by $-\beta h m$, rendering one well metastable and the other globally stable.

### 5.2 Kadanoff Block-Spin Renormalization Group
Under a $b \times b$ ($b = 2$) real-space coarse-graining transformation $\mathcal{R}_b$, each block $I$ of $2 \times 2$ spins is mapped to a single renormalized spin $S_I \in \{-1, +1\}$ by majority rule:

$$S_I = \begin{cases} +1 & \text{if } \sum_{i \in I} s_i > 0 \\ -1 & \text{if } \sum_{i \in I} s_i < 0 \\ \pm 1 \text{ (prob. } 1/2 \text{)} & \text{if } \sum_{i \in I} s_i = 0 \end{cases}$$

Under $\mathcal{R}_b$, the correlation length shrinks by the scale factor: $\xi' = \xi / b$.
- **Off-critical ($T < T_c$):** $\xi$ is finite and shrinks toward $0$ while the effective coupling $K = \beta J \to \infty$ (attracted to the $T = 0$ ordered fixed point, nearest-neighbor correlation $G^{(k)}(1) \to +1$).
- **Off-critical ($T > T_c$):** $\xi$ shrinks toward $0$ while $K \to 0$ (attracted to the $T = \infty$ disordered fixed point, $G^{(k)}(1) \to 0$).
- **Critical ($T = T_c$):** $\xi = \infty \implies \xi' = \infty / b = \infty$. The system sits on the **unstable critical fixed point $K^*$**, exhibiting statistical self-similarity across every decimation scale $L \to L/2 \to L/4 \to L/8$.
