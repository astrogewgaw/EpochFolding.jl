# Statistics for folded profiles and event phases: the reduced χ² and its
# significance as computed by PRESTO's prepfold, the Z²ₙ and H statistics, and
# multi-trial corrections.
#
# Much of this file is ported from PulsarSearch.jl
# (https://github.com/JuliaAstro/PulsarSearch.jl), which was merged into this
# package. PulsarSearch.jl is distributed under the MIT licence:
#
#     Copyright (c) 2021 Matteo Bachetti <matteo@matteobachetti.it> and contributors
#
#     Permission is hereby granted, free of charge, to any person obtaining a copy
#     of this software and associated documentation files (the "Software"), to deal
#     in the Software without restriction, including without limitation the rights
#     to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
#     copies of the Software, and to permit persons to whom the Software is
#     furnished to do so, subject to the following conditions:
#
#     The above copyright notice and this permission notice shall be included in all
#     copies or substantial portions of the Software.
#
#     THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
#     IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
#     FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
#     AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
#     LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
#     OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
#     SOFTWARE.
#
# The tail-probability routines were themselves translated from PRESTO's
# src/characteristics.c (Scott Ransom). Here they follow the current C code.
#
# Reference: Bachetti et al. 2021, ApJ 909, 33, "Extending the Z²ₙ and H
# Statistics to Generic Pulsed Profiles" (https://doi.org/10.3847/1538-4357/abda4a).

# ---------------------------------------------------------------------------
# Tail probabilities and Gaussian significance.
# ---------------------------------------------------------------------------

"""
    logasymgammainc(a, z)

The natural log of the upper incomplete gamma function Γ(a, z), in its asymptotic
limit as z → ∞ (Abramowitz & Stegun eq. 6.5.32).

Ported from PulsarSearch.jl (Matteo Bachetti and contributors), and originally
from PRESTO's `log_asymtotic_incomplete_gamma`.
"""
function logasymgammainc(a, z)
    x = 1.0
    newxpart = 1.0
    term = 1.0
    i = 1
    while abs(newxpart) > 1.0e-15
        term *= (a - i)
        newxpart = term / z^i
        x += newxpart
        i += 1
    end
    return (a - 1.0) * log(z) - z + log(x)
end

"""
    logasymgamma(z)

The natural log of the gamma function in its asymptotic limit as z → ∞
(Abramowitz & Stegun eq. 6.1.41).

Ported from PulsarSearch.jl (Matteo Bachetti and contributors), and originally
from PRESTO's `log_asymtotic_gamma`.
"""
function logasymgamma(z)
    x = (z - 0.5) * log(z) - z + 0.91893853320467267  # ½ log(2π)
    y = 1.0 / (z * z)
    x +=
        (
        (
            (-5.9523809523809529e-4 * y + 7.9365079365079365079365e-4) * y -
                2.7777777777777777777778e-3
        ) * y + 8.3333333333333333333333e-2
    ) / z
    return x
end

"""
    extendedsigma(logp)

The equivalent Gaussian significance of a tail probability with natural log
`logp`, from the rational approximation of Abramowitz & Stegun eq. 26.2.23
(good to about 1e-4). Working with log(p) extends its range far beyond the
smallest `Float64`.

Ported from PulsarSearch.jl (Matteo Bachetti and contributors), and originally
from PRESTO's `extended_equiv_gaussian_sigma`.
"""
function extendedsigma(logp)
    t = sqrt(-2.0 * logp)
    num = 2.515517 + t * (0.802853 + t * 0.010328)
    denom = 1.0 + t * (1.432788 + t * (0.189269 + t * 0.001308))
    return t - num / denom
end

"""
    equivsigma(logp)

The equivalent Gaussian significance ("sigma") of a tail probability whose
natural log is `logp`. That is, the `x` for which a standard normal variable
exceeds `x` with probability `exp(logp)`. Negative values are clamped to 0.

Below `logp = -600`, where `exp(logp)` is close to underflowing, this uses the
asymptotic approximation of Abramowitz & Stegun eq. 26.2.23. This is PRESTO's
`equivalent_gaussian_sigma` (`src/characteristics.c`), with the same threshold.
For the probability itself, use [`psigma`](@ref).

Ported from PulsarSearch.jl (Matteo Bachetti and contributors;
`equivalent_gaussian_Nsigma_from_logp`). Unlike that version, this follows the
current PRESTO code: the threshold is -600 (not -300), and the result is never
negative.
"""
function equivsigma(logp::Real)
    x = if (logp < -600)
        extendedsigma(float(logp))
    else
        sqrt(2.0) * erfcinv(2 * exp(float(logp)))
    end
    return max(x, zero(x))
end

"""
    psigma(p)

The equivalent Gaussian significance of the tail probability `p`; that is,
[`equivsigma`](@ref)`(log(p))`. For example, `psigma(0.0013498980316301035)`
is 3 (to rounding).

Ported from PulsarSearch.jl (Matteo Bachetti and contributors;
`equivalent_gaussian_Nsigma`).
"""
psigma(p::Real) = equivsigma(log(p))

"""
    chi2logp(χ², dof)

The natural log of the probability that a χ² variable with `dof` degrees of
freedom exceeds `χ²`. `dof` need not be an integer.

This is PRESTO's `chi2_logp` (`src/characteristics.c`), as used by prepfold:

- For `χ² > 1200`, or for `dof > 30` and `χ² > 100`, it uses the asymptotic
  expansion of the incomplete gamma function (Abramowitz & Stegun eq. 26.4.19).
  This stays accurate far into the tail, where the probability underflows.
- Otherwise, it uses the regularised incomplete gamma function (in place of
  GSL's `gsl_cdf_chisq_Q`).

For `χ² ≤ 0` this returns 0, since the probability is then 1. PRESTO returns
`-Inf` here, but then never uses the value (its `chi2_sigma` returns 0 first).

Ported from PulsarSearch.jl (Matteo Bachetti and contributors; `chi2_logp`).
Unlike that version, this uses PRESTO's current thresholds, rather than
`χ²/dof > 15`, or `dof > 150` and `χ²/dof > 6`.
"""
function chi2logp(χ²::Real, dof::Real)
    χ², dof = float(χ²), float(dof)
    χ² <= 0 && return zero(χ²)
    return if χ² > 1200 || (dof > 30 && χ² > 100)
        logasymgammainc(dof / 2, χ² / 2) - logasymgamma(dof / 2)
    else
        log(last(gamma_inc(dof / 2, χ² / 2)))
    end
end

"""
    chi2sigma(χ², dof)

The equivalent Gaussian significance of a χ² value with `dof` degrees of
freedom: [`equivsigma`](@ref)`(`[`chi2logp`](@ref)`(χ², dof))`, and 0 when
`χ² ≤ 0`. This is PRESTO's `chi2_sigma`.
"""
chi2sigma(χ²::Real, dof::Real) = (χ² <= 0) ? 0.0 : equivsigma(chi2logp(χ², dof))

# ---------------------------------------------------------------------------
# Multi-trial corrections.
# ---------------------------------------------------------------------------

# Below this log-probability, the Bonferroni approximations are exact to within
# about e^-30 ≈ 1e-13 (relative), and the exact formulae can underflow.
const BONFERRONI = -30.0

"""
    logmultitrialp(logp₁, ntrial)

The natural log of the probability that at least one of `ntrial` independent
trials reaches a level that a single trial reaches with probability
`exp(logp₁)`. This is `log(1 - (1 - p₁)^ntrial)`.

For tiny probabilities, it uses the Bonferroni approximation `logp₁ + log(ntrial)`.

Ported from PulsarSearch.jl (Matteo Bachetti and contributors;
`logp_multitrial_from_single_logp`). This version evaluates the exact formula
with `log1p` and `expm1`, so it stays accurate for small `p₁`. It switches to
Bonferroni only where that approximation is exact to about 1e-13, instead of
at `p₁ ntrial < e⁻⁷` (where it is off by up to 5e-4).
"""
function logmultitrialp(logp₁::Real, ntrial::Real)
    logp₁, n = float(logp₁), float(ntrial)
    (logp₁ + log(n) < BONFERRONI) && return logp₁ + log(n)
    return log(-expm1(n * log1p(-exp(logp₁))))
end

"""
    multitrialp(p₁, ntrial)

The probability that at least one of `ntrial` independent trials reaches a
level that a single trial reaches with probability `p₁`. From the binomial
distribution, this is

    P(k ≥ 1) = 1 - (1 - p₁)^ntrial.

See [`logmultitrialp`](@ref). [`singletrialp`](@ref) is the inverse.

Ported from PulsarSearch.jl (Matteo Bachetti and contributors;
`p_multitrial_from_single_trial`).
"""
multitrialp(p₁::Real, ntrial::Real) = exp(logmultitrialp(log(p₁), ntrial))

"""
    logsingletrialp(logpₙ, ntrial)

The natural log of the single-trial probability that corresponds to the
probability `exp(logpₙ)` over `ntrial` independent trials. This is
`log(1 - (1 - pₙ)^(1/ntrial))`, the Šidák correction. For tiny probabilities,
it uses the Bonferroni approximation `logpₙ - log(ntrial)`.

Ported from PulsarSearch.jl (Matteo Bachetti and contributors;
`logp_single_trial_from_logp_multitrial`). As in [`logmultitrialp`](@ref), the
exact formula is evaluated with `log1p` and `expm1`, and Bonferroni is used
only below `logpₙ = -30`, rather than -7.
"""
function logsingletrialp(logpₙ::Real, ntrial::Real)
    logpₙ, n = float(logpₙ), float(ntrial)
    (logpₙ < BONFERRONI) && return logpₙ - log(n)
    return log(-expm1(log1p(-exp(logpₙ)) / n))
end

"""
    singletrialp(pₙ, ntrial)

The single-trial probability needed to reach the probability `pₙ` over
`ntrial` independent trials. For example, to keep a 1% chance of a false
detection over a whole search, each trial must be tested at this level.

The usual Bonferroni correction, `pₙ / ntrial`, is a good approximation only
when `pₙ` is small. This inverts the binomial result of [`multitrialp`](@ref)
exactly instead (the Šidák correction):

    p₁ = 1 - (1 - pₙ)^(1/ntrial).

Ported from PulsarSearch.jl (Matteo Bachetti and contributors;
`p_single_trial_from_p_multitrial`).
"""
singletrialp(pₙ::Real, ntrial::Real) = exp(logsingletrialp(log(pₙ), ntrial))

# ---------------------------------------------------------------------------
# Z²ₙ and the H-test.
# ---------------------------------------------------------------------------

"""
    harmonicpowers(ϕ, n)

`[|Σⱼ exp(2πi k ϕⱼ)|² for k = 1:n]` for the phases `ϕ` (in turns).
"""
function harmonicpowers(ϕ, n::Integer)
    n ≥ 1 || throw(ArgumentError("the number of harmonics must be at least 1"))
    C = zeros(n)
    S = zeros(n)
    for x in ϕ
        x = Float64(x)
        x -= floor(x)   # Keep 2kx small, so sincospi stays accurate.
        for k in 1:n
            s, c = sincospi(2k * x)
            C[k] += c
            S[k] += s
        end
    end
    return C .^ 2 .+ S .^ 2
end

"""
    binnedpowers(Y, n)

`[|Σᵢ Yᵢ exp(2πi k (i-1)/nbin)|² for k = 1:n]` for the profile `Y`, with each
bin at the phase of its start.
"""
function binnedpowers(Y::AbstractVector, n::Integer)
    n ≥ 1 || throw(ArgumentError("the number of harmonics must be at least 1"))
    nbin = length(Y)
    P = zeros(n)
    for k in 1:n
        C = S = 0.0
        for (i, y) in enumerate(Y)
            s, c = sincospi(2 * mod(k * (i - 1), nbin) / nbin)
            C += y * c
            S += y * s
        end
        P[k] = C^2 + S^2
    end
    return P
end

"""
    zn(ϕ, n)

The Z²ₙ statistic of the event phases `ϕ` (in turns), summed over the first `n`
harmonics (Buccheri et al. 1983, A&A 128, 245, eq. 2; Bachetti et al. 2021,
eq. 8):

    Z²ₙ = (2/N) Σₖ₌₁ⁿ [(Σⱼ cos 2πkϕⱼ)² + (Σⱼ sin 2πkϕⱼ)²].

For uniformly distributed phases (no pulsation), Z²ₙ follows a χ² distribution
with 2n degrees of freedom; see [`znprob`](@ref). `zn(ϕ, 1)` is the Rayleigh
test. Returns 0 for no events.

Ported from PulsarSearch.jl (Matteo Bachetti and contributors; `z_n`). Unlike
that version, this returns the value of the formula for a single event (2n)
instead of 0, and does not allocate a copy of the phases.
"""
function zn(ϕ, n::Integer)
    N = length(ϕ)
    N == 0 && return 0.0
    return 2 * sum(harmonicpowers(ϕ, n)) / N
end

"""
    znbinned(Y, n; σ² = nothing)

The Z²ₙ statistic of the binned profile `Y`, summed over the first `n`
harmonics. Each bin is placed at the phase of its start; Z²ₙ does not depend
on the choice of phase origin.

- With `σ² = nothing` (the default), `Y` holds counts (photons per bin). The
  normalisation is Poisson, `2 / ΣY`, as in Bachetti et al. 2021, eq. 11.
- Given `σ²`, the noise variance of each bin of `Y`, the normalisation is
  Gaussian, `1/K` with `K = σ² nbin / 2` (Bachetti et al. 2021, eqs. 19–20 and
  24). Use this for folded radio data; see `znbinned(Y, stats, n)`.

Under the null hypothesis (no pulsation), Z²ₙ follows a χ² distribution with
2n degrees of freedom; see [`znprob`](@ref). The binned statistic
underestimates harmonics near the Nyquist limit, and is poor when
`nbin < 2n`.

PRESTO's `z2n(data, var, n)` (`src/characteristics.c`, and `compute_Z2N` in its
Python package) is half of this value. It is normalised like a sum of `n`
PRESTO powers, which follows a χ²₂ₙ/2 distribution (mean `n`).

Ported from PulsarSearch.jl (Matteo Bachetti and contributors; `z_n_binned`),
which only had the Poisson normalisation.
"""
function znbinned(Y::AbstractVector, n::Integer; σ² = nothing)
    P = binnedpowers(Y, n)
    return if σ² === nothing
        total = sum(Y)
        iszero(total) && return 0.0
        2 * sum(P) / total
    else
        σ² > 0 || throw(ArgumentError("σ² must be positive"))
        2 * sum(P) / (σ² * length(Y))
    end
end

"""
    znbinned(Y, stats::FoldStatistics, n)

The Gaussian Z²ₙ of a profile `Y` made by [`fold!`](@ref) (or
[`combineprofs`](@ref)), using the expected variance of each bin, `stats.σₚ²`. This
is `znbinned(Y, n; σ² = stats.σₚ²)`.

This assumes the bins are independent, which is true for a delta-mode fold
(`standard = false`). A drizzled fold correlates neighbouring bins, which
smooths the profile and lowers the noise in the high harmonics. For noise,
the mean of Z²ₙ is then below `2n`, so its probability from [`znprob`](@ref)
is conservative. The low harmonics are not affected. For example, in Monte
Carlo folds of white noise into 32 bins with each sample spanning two bins,
the mean Z²₁ is 2 and the mean Z²₄ is about 7 (instead of 8), but the mean
Z²₁₂ is about 12 (instead of 24). With a bin spanning eight samples, the means
are within a few percent of `2n`. Unlike the χ² ([`dofcorr`](@ref)), this is
not a single factor, so it is not corrected here.
"""
function znbinned(Y::AbstractVector, stats::FoldStatistics, n::Integer)
    return znbinned(Y, n; σ² = stats.σₚ²)
end

"""
    htest(ϕ; nmax = 20)

The H-test statistic of the event phases `ϕ` (in turns) (de Jager, Raubenheimer
& Swanepoel 1989; de Jager & Büsching 2010; Bachetti et al. 2021, eq. 10):

    H = max over 1 ≤ m ≤ nmax of (Z²ₘ - 4m + 4).

It picks the number of harmonics that best describes the pulse shape. Returns
`(H, m)`, where `m` is that number of harmonics. See [`hprob`](@ref) for its
probability. This is PRESTO's `Htest_exact` (`presto.events`) without weights.
"""
function htest(ϕ; nmax::Integer = 20)
    N = length(ϕ)
    N == 0 && return (0.0, 1)
    return hmax(2 .* harmonicpowers(ϕ, nmax) ./ N)
end

"""
    htestbinned(Y; nmax = 20, σ² = nothing)

The H-test statistic of the binned profile `Y`, built from the binned Z²ₘ of
[`znbinned`](@ref) (with the same normalisations, set by `σ²`). Returns
`(H, m)`. Keep `nmax ≤ nbin / 2`.
"""
function htestbinned(Y::AbstractVector; nmax::Integer = 20, σ² = nothing)
    P = binnedpowers(Y, nmax)
    return if σ² === nothing
        total = sum(Y)
        iszero(total) && return (0.0, 1)
        hmax(2 .* P ./ total)
    else
        σ² > 0 || throw(ArgumentError("σ² must be positive"))
        hmax(2 .* P ./ (σ² * length(Y)))
    end
end

function htestbinned(Y::AbstractVector, stats::FoldStatistics; nmax::Integer = 20)
    return htestbinned(Y; nmax, σ² = stats.σₚ²)
end

"""H = max(Z²ₘ - 4m + 4), from the per-harmonic contributions to Z²."""
function hmax(z)
    h, m, Z = -Inf, 1, 0.0
    for (k, zₖ) in enumerate(z)
        Z += zₖ
        hₖ = Z - 4k + 4
        if hₖ > h
            h, m = hₖ, k
        end
    end
    return (h, m)
end

"""
    hprob(H)

The probability that noise gives an H-test statistic of at least `H`:
`exp(-0.4H)` (de Jager & Büsching 2010). This is PRESTO's `Hstat_prob`.
"""
hprob(H::Real) = exp(-0.4 * H)

"""
    znlogprob(z, n; ntrial = 1, nsummed = 1)

The natural log of the probability that noise gives a Z²ₙ of at least `z`.
Single-trial, Z²ₙ follows a χ² distribution with 2n degrees of freedom. If `z`
is the average of `nsummed` independent Z²ₙ values, `nsummed z` follows χ²
with 2n nsummed degrees of freedom. The result is corrected for `ntrial`
independent trials with [`logmultitrialp`](@ref).

Ported from PulsarSearch.jl (Matteo Bachetti and contributors;
`z2_n_logprobability`).
"""
function znlogprob(z::Real, n::Integer; ntrial::Real = 1, nsummed::Integer = 1)
    return logmultitrialp(chi2logp(z * nsummed, 2n * nsummed), ntrial)
end

"""
    znprob(z, n; ntrial = 1, nsummed = 1)

The probability that noise gives a Z²ₙ of at least `z`. See
[`znlogprob`](@ref) for the arguments. The probability underflows for very
large `z`, so prefer `znlogprob` there.

Ported from PulsarSearch.jl (Matteo Bachetti and contributors;
`z2_n_probability`).
"""
function znprob(z::Real, n::Integer; ntrial::Real = 1, nsummed::Integer = 1)
    return exp(znlogprob(z, n; ntrial, nsummed))
end

"""
    zndetlevel(n, ε = 0.01; ntrial = 1, nsummed = 1)

The Z²ₙ detection level: the value that noise exceeds with probability `ε`,
over `ntrial` independent trials (see [`singletrialp`](@ref)). Set `nsummed` if
the Z²ₙ values are averages of that many independent ones (Buccheri et al.
1983; Bendat & Piersol 1971).

Ported from PulsarSearch.jl (Matteo Bachetti and contributors;
`z2_n_detection_level`). There `n` defaulted to 2; here it must be given.
"""
function zndetlevel(n::Integer, ε::Real = 0.01; ntrial::Real = 1, nsummed::Integer = 1)
    ε₁ = singletrialp(ε, ntrial)
    dof = 2n * nsummed
    return 2 * gamma_inc_inv(dof / 2, 1 - ε₁, ε₁) / nsummed
end

"""
    znsearch(t, n, fmin, fmax; oversample = 2, nbin = nothing)

Compute Z²ₙ for the event times `t` (in seconds) at a grid of trial
frequencies from `fmin` to `fmax`. The grid step is `1 / (T oversample)`, where
`T` is the span of `t`. With `nbin = nothing`, each trial uses the unbinned
[`zn`](@ref). Otherwise, the phases are first binned into an `nbin`-bin
profile, and the trial uses the Poisson [`znbinned`](@ref).

Returns `(f, z)`, the trial frequencies and their Z²ₙ values.

Phases are computed from `t - first(t)`, so absolute times (such as seconds
since a distant epoch) do not lose precision.

Ported from PulsarSearch.jl (Matteo Bachetti and contributors; `z_n_search`
and `z_n_search_hist`). That version multiplied the absolute times by the
frequency, which loses phase precision for large times.
"""
function znsearch(
        t::AbstractVector,
        n::Integer,
        fmin::Real,
        fmax::Real;
        oversample::Real = 2,
        nbin::Union{Nothing, Integer} = nothing,
    )
    isempty(t) && throw(ArgumentError("no event times"))
    t₀ = first(t)
    τ = [Float64(tᵢ - t₀) for tᵢ in t]
    T = maximum(τ) - minimum(τ)
    T > 0 || throw(ArgumentError("the events must span a nonzero time"))
    freqs = fmin:(1 / T / oversample):fmax
    stats = zeros(length(freqs))
    ϕ = similar(τ)
    if nbin === nothing
        for (i, f) in enumerate(freqs)
            stats[i] = zn(cyclephases!(ϕ, τ, f), n)
        end
    else
        Y = zeros(nbin)
        for (i, f) in enumerate(freqs)
            stats[i] = znbinned(histogram!(Y, cyclephases!(ϕ, τ, f)), n)
        end
    end
    return freqs, stats
end

"""The phases `τ f` of the times `τ` at frequency `f`, in [0, 1), written to `ϕ`."""
function cyclephases!(ϕ, τ, f)
    ϕ .= τ .* f
    return ϕ .-= floor.(ϕ)
end

"""Overwrite `Y` with the histogram of the phases `ϕ` (in [0, 1)) in `length(Y)` bins."""
function histogram!(Y::AbstractVector{Float64}, ϕ)
    fill!(Y, 0.0)
    nbin = length(Y)
    for x in ϕ
        Y[firstindex(Y) + min(floor(Int, x * nbin), nbin - 1)] += 1
    end
    return Y
end

# ---------------------------------------------------------------------------
# prepfold's statistics for folded profiles.
# ---------------------------------------------------------------------------

"""
    dofcorr(binsamples)
    dofcorr(f₀, δt, n)

The correction factor for the effective number of degrees of freedom of the
χ² of a drizzled profile (`standard = true` in [`fold!`](@ref)). Drizzling
spreads each sample over the bins it covers. This correlates neighbouring
bins, so the profile has fewer independent bins than `n`.

`binsamples` is the width of a profile bin in samples: `1 / (f₀ n δt)`, or
PRESTO's `p / proflen / dt`. The correction is

    binsamples · 0.96 · (1 + binsamples^1.806)^(-1/1.806).

It is semi-analytic (Paul Demorest and Walter Brisken), with constants fitted
to Monte Carlo simulations. It is good to a few percent for `binsamples ≳ 0.5`
(Bachetti et al. 2021, Appendix E). Its square root can also inflate the
profile rms, for example in radiometer-equation flux densities
(`rms / √dofcorr`).

This is PRESTO's `DOF_corr` (`src/fold.c`).
"""
dofcorr(binsamples::Real) = binsamples * 0.96 * (1 + binsamples^1.806)^(-1 / 1.806)
dofcorr(f₀::Real, δt::Real, n::Integer) = dofcorr(1 / (abs(f₀) * n * δt))

"""
    dofeff(n, f₀, δt; standard = true)

The effective number of degrees of freedom of the χ² of an `n`-bin profile
folded at frequency `f₀` from samples of length `δt`:

- `(n - 1) ×` [`dofcorr`](@ref)`(f₀, δt, n)` for a drizzled fold
  (`standard = true`);
- `n - 1` for a delta-mode fold (`standard = false`), whose bins are
  independent.

This is prepfold's `dofeff` (`src/prepfold_plot.c`); `-samples` and
`-events` folds use `n - 1`.
"""
function dofeff(n::Integer, f₀::Real, δt::Real; standard::Bool = true)
    return standard ? (n - 1) * dofcorr(f₀, δt, n) : float(n - 1)
end

"""
    redchi(stats, f₀, δt; standard = true)

The reduced χ² of a folded profile, as prepfold reports it. This is
`χ² / dofeff`, where `χ² = Σ(Yᵢ - μₚ)² / σₚ²` and `dofeff` is
[`dofeff`](@ref). `stats` is the [`FoldStatistics`](@ref) of the profile, from
[`fold!`](@ref) or [`combineprofs`](@ref). `stats.χᵣ²` uses `n - 1` degrees of
freedom; for a drizzled fold, this corrects it for the correlations between
bins.

This is `beststats.redchi` in prepfold's `.bestprof` ("Reduced chi-sqr"), and
`pfd.calc_redchi2()` in PRESTO's Python package. Neither includes the
`-fixchi` correction; for that, divide by [`offpulseredchi`](@ref).
"""
function redchi(stats::FoldStatistics, f₀::Real, δt::Real; standard::Bool = true)
    return stats.χᵣ² * (stats.n - 1) / dofeff(stats.n, f₀, δt; standard)
end

"""
    foldsigma(stats, f₀, δt; standard = true, fixchi = 1.0)

The significance of a folded profile, computed as prepfold does for its
`.bestprof` file. Returns a named tuple:

- `redchi`, the reduced χ² ([`redchi`](@ref)), divided by `fixchi`;
- `dof`, the effective degrees of freedom ([`dofeff`](@ref));
- `logp`, the natural log of the probability that noise gives a χ² at least
  `redchi × dof` ([`chi2logp`](@ref)). prepfold prints `exp(logp)` as
  "Prob(Noise)", or 0 if `logp < -700`;
- `sigma`, the equivalent Gaussian significance ([`equivsigma`](@ref)).

`fixchi` is the off-pulse reduced χ² from [`offpulseredchi`](@ref), for
prepfold's `-fixchi` option. It rescales the χ² so that the off-pulse reduced
χ² is 1. Leave it at 1 for prepfold's default.
"""
function foldsigma(
        stats::FoldStatistics, f₀::Real, δt::Real; standard::Bool = true, fixchi::Real = 1.0
    )
    dof = dofeff(stats.n, f₀, δt; standard)
    χᵣ² = redchi(stats, f₀, δt; standard) / fixchi
    logp = chi2logp(χᵣ² * dof, dof)
    return (redchi = χᵣ², dof = dof, logp = logp, sigma = equivsigma(logp))
end

"""
    combineprofs(Ys, stats; delays = nothing)

Sum the profiles `Ys` (such as sub-integrations, each from [`fold!`](@ref)) and
combine their [`FoldStatistics`](@ref) `stats` as prepfold does. With `delays`,
one per profile, in bins, profile `k` is first rotated to the right by
`delays[k]` bins, rounded to a whole bin (`combine_profs` in PRESTO). Returns
the summed profile and its statistics:

- `N` is the total number of samples;
- `μ` and `σ²` are the averages of the per-profile values (not pooled);
- `μₚ` and `σₚ²` are summed;
- `χᵣ²` is the nominal reduced χ² of the summed profile, `n - 1` degrees of
  freedom.

This is PRESTO's `combine_profs` (`src/fold.c`) or `CSS_profs`
(`src/prepfold_plot.c`). To use the result with
[`redchi`](@ref) or [`foldsigma`](@ref), pass the same `f₀` and `δt`.
"""
function combineprofs(Ys, stats; delays = nothing)
    length(Ys) == length(stats) ||
        throw(ArgumentError("need one set of statistics per profile"))
    isempty(Ys) && throw(ArgumentError("no profiles to combine"))
    isnothing(delays) ||
        length(delays) == length(Ys) ||
        throw(ArgumentError("need one delay per profile"))
    Y = zeros(Float64, axes(first(Ys)))
    buf = isnothing(delays) ? nothing : zeros(length(Y))
    s = FoldStatistics()
    for (k, (Yₖ, sₖ)) in enumerate(zip(Ys, stats))
        axes(Yₖ) == axes(Y) ||
            throw(ArgumentError("the profiles must have the same indices"))
        if isnothing(delays)
            Y .+= Yₖ
        else
            addrotated!(buf, Yₖ, delays[begin + k - 1])
        end
        s.N += sₖ.N
        s.μ += sₖ.μ
        s.σ² += sₖ.σ²
        s.μₚ += sₖ.μₚ
        s.σₚ² += sₖ.σₚ²
    end
    isnothing(buf) || copyto!(Y, buf)
    s.n = length(Y)
    s.μ /= length(stats)
    s.σ² /= length(stats)
    s.χᵣ² = sum(y -> (y - s.μₚ)^2, Y) / s.σₚ² / (s.n - 1)
    return Y, s
end

"""
    offpulseredchi(Ys, stats, f₀, δt; ntrials = 50, standard = true, rng = default_rng())

Estimate the reduced χ² of the "off-pulse" profile. In each of `ntrials`
trials, every profile in `Ys` (such as the sub-integrations of a fold) is
rotated by a random number of bins, and the results are summed. This wipes out
the pulse but keeps the noise, including any red noise or scintillation that
makes the profile bins vary more than `σₚ²` predicts. The reduced χ² of each
sum uses [`dofeff`](@ref); the result is their mean.

For pure white noise, this is close to 1. prepfold's `-fixchi` option divides
every reduced χ² by this value; pass it as `fixchi` to [`foldsigma`](@ref).

This is PRESTO's `estimate_offpulse_redchi2` (`src/prepfold_utils.c`), which
returns the inverse (prepfold uses 50 trials), and `estimate_offsignal_redchi2`
in PRESTO's Python package. The value is random; pass `rng` to make it
repeatable.
"""
function offpulseredchi(
        Ys,
        stats,
        f₀::Real,
        δt::Real;
        ntrials::Integer = 50,
        standard::Bool = true,
        rng::AbstractRNG = default_rng(),
    )
    length(Ys) == length(stats) ||
        throw(ArgumentError("need one set of statistics per profile"))
    isempty(Ys) && throw(ArgumentError("no profiles to combine"))
    n = length(first(Ys))
    dof = dofeff(n, f₀, δt; standard)
    μₚ = sum(s -> s.μₚ, stats)
    σₚ² = sum(s -> s.σₚ², stats)
    Y = zeros(n)
    total = 0.0
    for _ in 1:ntrials
        fill!(Y, 0.0)
        for Yₖ in Ys
            length(Yₖ) == n ||
                throw(ArgumentError("the profiles must have the same length"))
            Y .+= circshift(vec(collect(Yₖ)), -rand(rng, 0:(n - 1)))
        end
        total += sum(y -> (y - μₚ)^2, Y) / σₚ² / dof
    end
    return total / ntrials
end
