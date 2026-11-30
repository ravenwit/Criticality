# ============================================================================
# Critical Analysis (v2) — Unbiased FFT Autocorrelation, Madras-Sokal τ_int,
#                          2D Structure Factor S(q), Exact Second-Moment ξ_2nd,
#                          Block-Spin Renormalization Group, & Interpolated FSS
# ============================================================================

# ── Pure-Julia Radix-2 Cooley-Tukey 1D & 2D FFT (Zero External Binary Deps) ─

function _fft_pow2!(x::Vector{ComplexF64}, invert::Bool)
    n = length(x)
    j = 0
    @inbounds for i in 0:(n - 1)
        if i < j
            x[i + 1], x[j + 1] = x[j + 1], x[i + 1]
        end
        bit = n >> 1
        while bit > 0 && (j & bit) != 0
            j ⊻= bit
            bit >>= 1
        end
        j ⊻= bit
    end

    len = 2
    while len <= n
        half = len >> 1
        ang = (2.0 * π / len) * (invert ? 1.0 : -1.0)
        wlen = ComplexF64(cos(ang), sin(ang))
        @inbounds for i in 0:len:(n - 1)
            w = ComplexF64(1.0, 0.0)
            for k in 0:(half - 1)
                u_idx = i + k + 1
                v_idx = u_idx + half
                u = x[u_idx]
                v = x[v_idx] * w
                x[u_idx] = u + v
                x[v_idx] = u - v
                w *= wlen
            end
        end
        len <<= 1
    end

    if invert
        inv_n = 1.0 / n
        @inbounds for i in 1:n
            x[i] *= inv_n
        end
    end
    return x
end

"""
1D Discrete Fourier Transform (uses O(N log N) Radix-2 FFT when length is a power of 2,
or Bluestein/direct DFT otherwise).
"""
function _fft1d(v::AbstractVector{<:Number}, invert::Bool=false)::Vector{ComplexF64}
    n = length(v)
    c = ComplexF64.(v)
    if ispow2(n)
        return _fft_pow2!(c, invert)
    end
    out = zeros(ComplexF64, n)
    sgn = invert ? 1.0 : -1.0
    @inbounds for k in 0:(n - 1)
        s = ComplexF64(0.0, 0.0)
        for m in 0:(n - 1)
            ang = sgn * 2.0 * π * k * m / n
            s += c[m + 1] * ComplexF64(cos(ang), sin(ang))
        end
        out[k + 1] = invert ? (s / n) : s
    end
    return out
end

function _ifft1d(c::Vector{ComplexF64})::Vector{ComplexF64}
    n = length(c)
    out = copy(c)
    if ispow2(n)
        return _fft_pow2!(out, true)
    end
    res = zeros(ComplexF64, n)
    @inbounds for k in 0:(n - 1)
        s = ComplexF64(0.0, 0.0)
        for m in 0:(n - 1)
            ang = 2.0 * π * k * m / n
            s += out[m + 1] * ComplexF64(cos(ang), sin(ang))
        end
        res[k + 1] = s / n
    end
    return res
end

function _fft2d(mat::Matrix{Float64})::Matrix{ComplexF64}
    nr, nc = size(mat)
    out = ComplexF64.(mat)
    # Transform rows
    for i in 1:nr
        row_vec = [out[i, j] for j in 1:nc]
        row_vec = _fft1d(row_vec, false)
        for j in 1:nc
            out[i, j] = row_vec[j]
        end
    end
    # Transform cols
    for j in 1:nc
        col_vec = [out[i, j] for i in 1:nr]
        col_vec = _fft1d(col_vec, false)
        for i in 1:nr
            out[i, j] = col_vec[i]
        end
    end
    return out
end

function _ifft2d(mat::Matrix{ComplexF64})::Matrix{ComplexF64}
    nr, nc = size(mat)
    out = copy(mat)
    for i in 1:nr
        row_vec = [out[i, j] for j in 1:nc]
        row_vec = _ifft1d(row_vec)
        for j in 1:nc
            out[i, j] = row_vec[j]
        end
    end
    for j in 1:nc
        col_vec = [out[i, j] for i in 1:nr]
        col_vec = _ifft1d(col_vec)
        for i in 1:nr
            out[i, j] = col_vec[i]
        end
    end
    return out
end

function _fftshift2d(mat::Matrix{T}) where T
    nr, nc = size(mat)
    sr = nr ÷ 2
    sc = nc ÷ 2
    out = similar(mat)
    @inbounds for i in 1:nr, j in 1:nc
        ni = mod1(i + sr, nr)
        nj = mod1(j + sc, nc)
        out[ni, nj] = mat[i, j]
    end
    return out
end

# ── 1. Unbiased FFT Autocorrelation & Madras-Sokal Windowing (Fixed BUG-05) ─

"""
Compute the unbiased normalized autocorrelation function C(t) of a time series `x`
using the padded Wiener-Khinchin FFT method in O(M log M) time:

  C(t) = [1 / (σ² (M - t))] Σ_{k=1}^{M-t} (x_k - x̄)(x_{k+t} - x̄)
"""
function autocorrelation(x::Vector{Float64}; max_lag::Int=0)
    M = length(x)
    M < 2 && return [1.0]
    max_lag = max_lag > 0 ? min(max_lag, M - 1) : M ÷ 4

    x_mean = mean(x)
    x_centered = x .- x_mean
    var_x = sum(x_centered .^ 2) / M

    if var_x ≤ 1e-15
        return zeros(max_lag + 1)
    end

    n_padded = nextpow(2, 2 * M)
    x_padded = zeros(ComplexF64, n_padded)
    @inbounds for i in 1:M
        x_padded[i] = ComplexF64(x_centered[i], 0.0)
    end

    _fft_pow2!(x_padded, false)
    @inbounds for i in 1:n_padded
        x_padded[i] = ComplexF64(abs2(x_padded[i]), 0.0)
    end
    _fft_pow2!(x_padded, true)

    C = zeros(Float64, max_lag + 1)
    C[1] = 1.0
    @inbounds for t in 1:max_lag
        # Unbiased overlap normalization (M - t) instead of M
        C[t + 1] = real(x_padded[t + 1]) / (var_x * (M - t))
    end

    return C
end

"""
Compute the integrated autocorrelation time:
  τ_int(W) = 1/2 + Σ_{t=1}^{W} C(t)

Uses the Madras-Sokal automatic self-consistent windowing criterion `W ≥ c * τ_int(W)`
(default `c = 5.0`), stopping early if `C(t) ≤ 0` to prevent high-lag variance blowup.
"""
function integrated_autocorrelation_time(x::Vector{Float64}; max_lag::Int=0,
                                         c_window::Float64=5.0, threshold::Float64=0.0)
    C = autocorrelation(x; max_lag=max_lag)
    τ = 0.5
    @inbounds for t in 1:(length(C) - 1)
        ct = C[t + 1]
        if ct ≤ threshold
            break
        end
        τ += ct
        if t ≥ c_window * τ
            break
        end
    end
    return τ
end

# ── 2. Unit-Cell Magnetization Grid & 2D Structure Factor S(kx, ky) ─────────

"""
Extract the L × L Bravais unit-cell average magnetization matrix from any 2D lattice
(or the middle slice for a 3D CubicLattice).
"""
function _unit_cell_spin_matrix(lat::AbstractLattice)::Matrix{Float64}
    L = lat.L
    s = spins(lat)
    if lat isa HoneycombLattice
        mat = zeros(Float64, L, L)
        @inbounds for i in 1:L, j in 1:L
            base = 2 * ((i - 1) * L + (j - 1))
            mat[i, j] = 0.5 * (Float64(s[base + 1]) + Float64(s[base + 2]))
        end
        return mat
    elseif lat isa KagomeLattice
        mat = zeros(Float64, L, L)
        @inbounds for i in 1:L, j in 1:L
            base = 3 * ((i - 1) * L + (j - 1))
            mat[i, j] = (Float64(s[base + 1]) + Float64(s[base + 2]) + Float64(s[base + 3])) / 3.0
        end
        return mat
    else
        return Float64.(spin_matrix(lat))
    end
end

"""
Compute the 2D static structure factor `S(kx, ky) = (1/L²) |∑_{r} m(r) exp(-i k·r)|²`
centered around `(kx, ky) = (0, 0)` via `fftshift`.
"""
function structure_factor_2d(lat::AbstractLattice)::Matrix{Float64}
    mat = _unit_cell_spin_matrix(lat)
    L = size(mat, 1)
    F = _fftshift2d(_fft2d(mat))
    return (abs2.(F)) ./ (L * L)
end

# ── 3. Spatial Correlation Function G(r) & Second-Moment ξ_2nd (Fixed BUG-01) ─

"""
Compute the isotropic/axial spatial spin-spin correlation function `G(r)` for `r ∈ 0:(L÷2)`.
Averages along both principal lattice directions (rows and columns in 2D; all 3 axes in 3D)
via exact periodic correlations.
If `connected=true`, subtracts the squared mean magnetization `m̄²`.
"""
function spatial_correlation(lat::AbstractLattice; connected::Bool=false)
    if lat isa CubicLattice
        return _spatial_corr_cubic(lat; connected=connected)
    end

    mat = _unit_cell_spin_matrix(lat)
    L = lat.L
    r_max = L ÷ 2
    G = zeros(Float64, r_max + 1)
    m_avg = connected ? mean(mat) : 0.0

    # Use 2D FFT Wiener-Khinchin for exact O(L² log L) periodic correlation along both axes
    F = _fft2d(mat)
    power = ComplexF64.(abs2.(F))
    corr2d = real.(_ifft2d(power)) ./ (L * L)

    @inbounds for r in 0:r_max
        g_val = 0.5 * (corr2d[1, r + 1] + corr2d[r + 1, 1])
        G[r + 1] = g_val - m_avg^2
    end

    return G
end

function _spatial_corr_cubic(lat::CubicLattice; connected::Bool=false)
    L = lat.L
    s = spins(lat)
    r_max = L ÷ 2
    G = zeros(Float64, r_max + 1)
    m_avg = connected ? mean(Float64.(s)) : 0.0

    @inline idx(i, j, k) = (i - 1) * L * L + (j - 1) * L + k

    @inbounds for r in 0:r_max
        corr = 0.0
        count = 0
        for i in 1:L, j in 1:L, k in 1:L
            s0 = Float64(s[idx(i, j, k)])
            i2 = mod1(i + r, L)
            j2 = mod1(j + r, L)
            k2 = mod1(k + r, L)
            corr += s0 * (Float64(s[idx(i2, j, k)]) + Float64(s[idx(i, j2, k)]) + Float64(s[idx(i, j, k2)])) / 3.0
            count += 1
        end
        G[r + 1] = corr / count - m_avg^2
    end
    return G
end

"""
Estimate the correlation length `ξ` from the spatial correlation function
using the exact periodic second-moment definition (with proper reflection multiplicity weights `w_r`):

  ξ = (1 / (2 sin(π/L))) × √(G̃(0) / G̃(q_min) - 1)

where `G̃(q) = G(0) + 2 Σ_{r=1}^{L/2-1} G(r) cos(q r) + G(L/2) cos(q L/2)` and `q_min = 2π/L`.
"""
function correlation_length(lat::AbstractLattice)
    G = spatial_correlation(lat; connected=false)
    L = lat.L
    r_max = length(G) - 1
    q_min = 2.0 * π / L

    G_tilde_0 = 0.0
    G_tilde_q = 0.0
    @inbounds for r in 0:r_max
        w = (r == 0 || (iseven(L) && r == r_max)) ? 1.0 : 2.0
        G_tilde_0 += w * G[r + 1]
        G_tilde_q += w * G[r + 1] * cos(q_min * r)
    end

    if G_tilde_q > 1e-12 && G_tilde_0 > G_tilde_q
        ratio = G_tilde_0 / G_tilde_q - 1.0
        ξ = sqrt(ratio) / (2.0 * sin(π / L))
        return min(ξ, Float64(L))
    end

    if G[1] > 0.0
        threshold = G[1] / exp(1.0)
        for r in 1:r_max
            if G[r + 1] < threshold
                ξ = (r - 1) + (G[r] - threshold) / max(G[r] - G[r + 1], 1e-12)
                return clamp(ξ, 0.0, Float64(L))
            end
        end
    end

    return 0.0
end

# ── 4. Real-Time Block-Spin Renormalization Group (RG) Decimation ───────────

"""
Perform `max_steps` iterations of 2×2 Kadanoff majority-rule block-spin Renormalization Group
transformation on the lattice unit-cell grid.
"""
function block_spin_rg(lat::AbstractLattice; max_steps::Int=3)
    raw_mat = _unit_cell_spin_matrix(lat)
    L0 = size(raw_mat, 1)
    grid0 = Matrix{Int8}(undef, L0, L0)
    @inbounds for i in eachindex(raw_mat)
        grid0[i] = raw_mat[i] ≥ 0.0 ? Int8(1) : Int8(-1)
    end

    levels = Matrix{Int8}[grid0]
    nn_corrs = Float64[_grid_nn_correlation(grid0)]

    curr = grid0
    for _ in 1:max_steps
        Lk = size(curr, 1)
        if Lk < 4 || isodd(Lk)
            break
        end
        L_next = Lk ÷ 2
        next_grid = Matrix{Int8}(undef, L_next, L_next)
        @inbounds for I in 1:L_next, J in 1:L_next
            i1 = 2 * I - 1; i2 = 2 * I
            j1 = 2 * J - 1; j2 = 2 * J
            blk_sum = Int(curr[i1, j1]) + Int(curr[i2, j1]) + Int(curr[i1, j2]) + Int(curr[i2, j2])
            if blk_sum > 0
                next_grid[I, J] = Int8(1)
            elseif blk_sum < 0
                next_grid[I, J] = Int8(-1)
            else
                next_grid[I, J] = ifelse(rand(Bool), Int8(1), Int8(-1))
            end
        end
        push!(levels, next_grid)
        push!(nn_corrs, _grid_nn_correlation(next_grid))
        curr = next_grid
    end

    return (levels = levels, nn_correlations = nn_corrs)
end

function _grid_nn_correlation(grid::Matrix{Int8})::Float64
    L = size(grid, 1)
    c = 0.0
    @inbounds for i in 1:L, j in 1:L
        s0 = Float64(grid[i, j])
        ip = mod1(i + 1, L)
        jp = mod1(j + 1, L)
        c += 0.5 * s0 * (Float64(grid[ip, j]) + Float64(grid[i, jp]))
    end
    return c / (L * L)
end

# ── 5. Finite-Size Scaling & Universal Data Collapse (Fixed BUG-04) ─────────

function _interp1d(xs::Vector{Float64}, ys::Vector{Float64}, x_q::Float64)::Float64
    n = length(xs)
    n == 0 && return NaN
    x_q ≤ xs[1] && return ys[1]
    x_q ≥ xs[n] && return ys[n]
    idx = searchsortedlast(xs, x_q)
    idx == n && return ys[n]
    x0, x1 = xs[idx], xs[idx + 1]
    y0, y1 = ys[idx], ys[idx + 1]
    t = (x_q - x0) / max(x1 - x0, 1e-15)
    return y0 + t * (y1 - y0)
end

function finite_size_scaling(results::Vector{SweepResult})
    if length(results) < 2
        error("Need at least 2 system sizes for FSS")
    end

    sorted = sort(results, by=r -> r.L)

    Tc_estimates = Float64[]
    for i in 1:(length(sorted) - 1)
        r1, r2 = sorted[i], sorted[i + 1]
        tc = _find_binder_crossing(r1, r2)
        !isnan(tc) && push!(Tc_estimates, tc)
    end
    Tc = isempty(Tc_estimates) ? NaN : mean(Tc_estimates)

    beta_nu = NaN
    if !isnan(Tc)
        logL = Float64[]
        logM = Float64[]
        for r in sorted
            valid = r.absM .> 0.0
            if count(valid) ≥ 2
                lm_tc = _interp1d(r.T[valid], log.(r.absM[valid]), Tc)
                if !isnan(lm_tc)
                    push!(logL, log(Float64(r.L)))
                    push!(logM, lm_tc)
                end
            end
        end
        if length(logL) ≥ 2
            beta_nu = -_linear_slope(logL, logM)
        end
    end

    gamma_nu = NaN
    if !isnan(Tc)
        logL = Float64[]
        logChi = Float64[]
        for r in sorted
            valid = r.chi .> 0.0
            if count(valid) ≥ 2
                lchi_tc = _interp1d(r.T[valid], log.(r.chi[valid]), Tc)
                if !isnan(lchi_tc)
                    push!(logL, log(Float64(r.L)))
                    push!(logChi, lchi_tc)
                end
            end
        end
        if length(logL) ≥ 2
            gamma_nu = _linear_slope(logL, logChi)
        end
    end

    return (Tc = Tc, beta_nu = beta_nu, gamma_nu = gamma_nu)
end

function _find_binder_crossing(r1::SweepResult, r2::SweepResult)
    T_min = max(minimum(r1.T), minimum(r2.T))
    T_max = min(maximum(r1.T), maximum(r2.T))
    if T_min ≥ T_max
        return NaN
    end

    T_grid = sort(unique(vcat(
        filter(t -> T_min ≤ t ≤ T_max, r1.T),
        filter(t -> T_min ≤ t ≤ T_max, r2.T)
    )))
    length(T_grid) < 2 && return NaN

    for i in 1:(length(T_grid) - 1)
        tA = T_grid[i]
        tB = T_grid[i + 1]
        diffA = _interp1d(r1.T, r1.U4, tA) - _interp1d(r2.T, r2.U4, tA)
        diffB = _interp1d(r1.T, r1.U4, tB) - _interp1d(r2.T, r2.U4, tB)

        if diffA * diffB ≤ 0.0 && (diffA != diffB)
            frac = diffA / (diffA - diffB)
            return tA + frac * (tB - tA)
        end
    end
    return NaN
end

function universal_data_collapse(results::Vector{SweepResult};
                                 Tc::Float64, beta_nu::Float64=0.125,
                                 gamma_nu::Float64=1.75, nu::Float64=1.0)
    collapsed = map(results) do r
        L = Float64(r.L)
        x = ((r.T .- Tc) ./ Tc) .* (L ^ (1.0 / nu))
        y_M = r.absM .* (L ^ beta_nu)
        y_chi = r.chi .* (L ^ (-gamma_nu))
        (L = r.L, x = x, y_M = y_M, y_chi = y_chi)
    end
    return collapsed
end

function _linear_slope(x::Vector{Float64}, y::Vector{Float64})
    x_mean = mean(x)
    y_mean = mean(y)
    num = sum((x .- x_mean) .* (y .- y_mean))
    den = sum((x .- x_mean) .^ 2)
    return den ≈ 0.0 ? NaN : num / den
end
