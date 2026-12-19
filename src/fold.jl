mutable struct FoldStatistics
    N::Int64
    n::Int64
    μ::Float64
    σ²::Float64
    μₚ::Float64
    σₚ²::Float64
    χᵣ²::Float64
end

FoldStatistics() = FoldStatistics(0, 0, 0.0, 0.0, 0.0, 0.0, 0.0)

"""Fractional part, keeping the sign of x (like C's `x - (int) x`)."""
frac(x) = x - trunc(x)

"""Cyclic phase in [0, 1)."""
cyclic(ϕ) = (ϕ < 0) ? 1 + frac(ϕ) : frac(ϕ)

"""
    phase(t, f₀, fd, fdd, ϕ₀)

The pulse phase `ϕ₀ + f₀ t + fd t² + fdd t³`, evaluated in Horner form. Note that
`fd` and `fdd` here are already divided by 2 and 6.
"""
phase(t, f₀, fd, fdd, ϕ₀) = t * (t * (t * fdd + fd) + f₀) + ϕ₀

"""
    sprinkle(Y, Ybuf, N, ϕlow, Δϕ, x, ϕadded)

Adds a data sample of size x and phase duration Δϕ to the buffer
Ybuf of length N. The starting phase is ϕlow, and the running
total of the amount added to the buffer is in ϕadded (which ranges
from 0 to 1). It should be set to 0.0 the first time this routine
is called.

This routine uses the "standard" PRESTO method of "drizzling"
finite duration samples into as many profile bins as it would
cover in time. This introduces some amount of correlation between
the profile bins.  If that is not desirable, try using the delta()
routine instead, which assumes delta function samples.
"""
function sprinkle(Y, Ybuf, N, ϕlow, Δϕ, x, ϕadded)
    Δξ = 1 / N
    valperϕ = x / Δϕ
    o = firstindex(Ybuf)                    # Offset from a 0-based bin number to an index.

    # NOTE: The buffer is always synced in phase with the profile.
    # We dump and clear it when one full wrap of datas has been
    # included.
    ξcurr = ϕlow * N
    while (Δϕ > 1.0e-12)                      # That is, Δϕ ≈ 0.
        ξᵢ = floor(Int, ξcurr + 1.0e-12)      # The integer bin number.
        δϕ = ((ξᵢ + 1.0) - ξcurr) * Δξ      # The amount of phase we get in current bin.
        # Make sure ξᵢ is not out of bounds. Can happen due to defn.
        ξᵢ = mod(ξᵢ, N)
        if (δϕ > Δϕ)
            δϕ = Δϕ
        end            # All of the sample can go in the current bin.
        ϕleft = 1 - ϕadded                  # How much phase is left to fill the buffer.
        # Will we need to dump the buffer?
        fracδϕ = (ϕleft > δϕ) ? δϕ : ϕleft
        Ybuf[o + ξᵢ] += fracδϕ * valperϕ
        ϕadded += fracδϕ
        # If we need to dump the buffer...
        # NOTE: This is an exact test, unlike PRESTO's TEST_ONE (|ϕadded - 1| < 1e-12).
        # The buffer is filled by adding ϕleft = 1 - ϕadded, and a + (1 - a) == 1.0
        # holds exactly in IEEE double precision for any a ∈ [0, 1]. See BUGS.md.
        if isone(ϕadded)
            for j in eachindex(Y, Ybuf)
                Y[j] += Ybuf[j]
            end  # Dump the buffer into the profile array.
            for j in eachindex(Ybuf)
                Ybuf[j] = 0.0
            end       # Reset the buffer with zeroes.
            fracδϕ = δϕ - ϕleft                             # Get the rest of δϕ...
            # ...and add the rest of the it to the new buffer.
            Ybuf[o + ξᵢ] += fracδϕ * valperϕ
            ϕadded = fracδϕ                           # Then, correct for the phase added.
        end
        Δϕ -= δϕ
        ξcurr += δϕ * N
    end
    return ϕadded
end

"""
    delta(Y, Ybuf, N, ϕlow, Δϕ, x)

Adds a data sample of size x and phase duration Δϕ to the buffer
Ybuf of length N. The starting phase is ϕlow.

This routine assumes that the sample is a delta function and so
will put it at phase ϕlow + 0.5 * Δϕ. The buffer is used to keep
track of how many samples have been placed in each bin.  This is
how most other codes fold data.
"""
function delta(Y, Ybuf, N, ϕlow, Δϕ, x)
    # The integer bin number. The mod is necessary due to the 1e-12 factor.
    # Unlike C's `%`, `mod` also keeps the bin in range for a negative phase.
    ξ = mod(floor(Int, (ϕlow + 0.5 * Δϕ) * N + 1.0e-12), N)
    Ybuf[firstindex(Ybuf) + ξ] += 1.0
    return Y[firstindex(Y) + ξ] += x
end

"""
    fold!(Y, X, δt, f₀, t₀ = 0.0, ϕ₀ = 0.0, fd = 0.0, fdd = 0.0, standard = true)

Fold the time series `X` (sampling time `δt`, first sample starting at time `t₀`)
into the profile `Y`. The phase is given by `ϕ(t) = ϕ₀ + f₀ t + fd t²/2 + fdd t³/6`,
so `f₀`, `fd` and `fdd` refer to `t = 0`. If `standard` is true, each sample is
"drizzled" over the bins it covers (PRESTO's default); otherwise each sample goes
into a single bin (see [`sprinkle`](@ref) and [`delta`](@ref)). Returns the fold
statistics and the cyclic phase at the end of the data.

This method starts from a fresh [`FoldState`](@ref), so the statistics only
describe `X`, and `Y` should be all zeros on entry. To fold a long time series
in consecutive pieces, use `fold!(Y, state, X, ...)` instead.

This is a port of `fold()` from PRESTO's `src/fold.c` with `flags = 0`: binary
delays and on/off pairs are not supported. As in PRESTO, which uses
`long double` here, the pulse phase is computed in extended (`Double64`)
precision.
"""
function fold!(
        Y::AbstractVector{<:AbstractFloat},
        X,
        δt,
        f₀,
        t₀ = 0.0,
        ϕ₀ = 0.0,
        fd = 0.0,
        fdd = 0.0,
        standard = true,
    )
    return fold!(Y, FoldState(Y), X, δt, f₀, t₀, ϕ₀, fd, fdd, standard)
end

"""
    FoldState(Y)

The state that [`fold!`](@ref) carries over between consecutive pieces of the
same time series: the drizzle buffer (with the same indices as the profile `Y`),
the amount of phase already added to it, and the running fold statistics.
Create one per profile before the first call, then pass it to every call.
These are the `buffer`, `phaseadded` and `stats` arguments of PRESTO's `fold()`.
"""
mutable struct FoldState{B <: AbstractVector{Float64}}
    Ybuf::B
    ϕadded::Float64
    stats::FoldStatistics
end

function FoldState(Y::AbstractVector)
    return FoldState(fill!(similar(Y, Float64), 0.0), 0.0, FoldStatistics())
end

"""
    fold!(Y, state, X, δt, f₀, t₀ = 0.0, ϕ₀ = 0.0, fd = 0.0, fdd = 0.0, standard = true)

Fold `X` into `Y`, continuing from `state` (a [`FoldState`](@ref)), which is
updated in place. Use this to fold a long time series in consecutive pieces:
pass the same `Y` and `state` each time, with `t₀` set to the start time of
each piece and the same `ϕ₀`, `f₀`, `fd` and `fdd`. The profile then
accumulates every piece, and the returned statistics (`state.stats`) describe
all the data folded so far.

As in PRESTO, data still in the drizzle buffer (the last partial turn) has not
yet reached `Y`.
"""
function fold!(
        Y::AbstractVector{<:AbstractFloat},
        state::FoldState,
        X,
        δt,
        f₀,
        t₀ = 0.0,
        ϕ₀ = 0.0,
        fd = 0.0,
        fdd = 0.0,
        standard = true,
    )
    axes(state.Ybuf) == axes(Y) || throw(
        ArgumentError(
            "the state's buffer and the profile must have the same indices"
        ),
    )
    n = length(Y)

    stats = state.stats
    Ybuf = state.Ybuf
    ϕadded = state.ϕadded

    # Phases and times are kept in extended precision, like the
    # `long double` variables in PRESTO.
    T = Double64
    f₀ = T(f₀)
    fd = T(fd) / 2
    fdd = T(fdd) / 6
    t₀ = T(t₀)
    δt = T(δt)  # So that k * δt below is not rounded to Float64.
    ϕ₀ = T(ϕ₀)
    ϕnext = zero(T)

    stats.n = n
    # Undo the normalisation from the previous call. Unlike PRESTO, skip it
    # for N < 2: there σ² was never divided, since dividing by N - 1 = 0
    # would turn σ² into NaN for every later call.
    if stats.N > 1
        stats.σ² *= (stats.N - 1.0)
    end

    ϕ = phase(t₀, f₀, fd, fdd, ϕ₀)
    ϕlow = cyclic(ϕ)
    for (k, i) in enumerate(eachindex(X))
        tnext = t₀ + k * δt
        ϕnext = phase(tnext, f₀, fd, fdd, ϕ₀)
        Δϕ = ϕnext - ϕ
        # As in PRESTO, the bin routines work in double precision.
        if standard
            ϕadded = sprinkle(Y, Ybuf, n, Float64(ϕlow), Float64(Δϕ), X[i], ϕadded)
        else
            delta(Y, Ybuf, n, Float64(ϕlow), Float64(Δϕ), X[i])
        end
        ϕhigh = ϕlow + Δϕ
        ϕlow = frac(ϕhigh)
        ϕ = ϕnext

        stats.N += 1
        σ = X[i] - stats.μ
        stats.μ += σ / stats.N
        stats.σ² += σ * (X[i] - stats.μ)
    end
    state.ϕadded = ϕadded

    stats.μₚ = 0.0
    for i in eachindex(Y)
        stats.μₚ += Y[i]
    end
    stats.μₚ /= n

    stats.χᵣ² = 0.0
    for i in eachindex(Y)
        stats.χᵣ² += (Y[i] - stats.μₚ)^2
    end
    if stats.N > 1
        stats.σ² /= (stats.N - 1.0)
    end
    stats.σₚ² = stats.σ² * stats.N * (1 / n)
    stats.χᵣ² /= (stats.σₚ² * (n - 1))
    return stats, Float64(cyclic(ϕnext))
end

"""
    fold(X, δt, f₀, n = 64, t₀ = 0.0, ϕ₀ = 0.0, fd = 0.0, fdd = 0.0, standard = true)

Fold the time series `X` into a new profile of `n` bins. Returns the profile,
the fold statistics and the cyclic phase at the end of the data. See
[`fold!`](@ref) for the meaning of the arguments.
"""
function fold(X, δt, f₀, n = 64, t₀ = 0.0, ϕ₀ = 0.0, fd = 0.0, fdd = 0.0, standard = true)
    Y = zeros(Float64, n)
    stats, ϕnext = fold!(Y, X, δt, f₀, t₀, ϕ₀, fd, fdd, standard)
    return Y, stats, ϕnext
end
