module EpochFolding

using DoubleFloats: Double64
using LinearAlgebra: Symmetric, cholesky!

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
    while (Δϕ > 1e-12)                      # That is, Δϕ ≈ 0.
        ξᵢ = floor(Int, ξcurr + 1e-12)      # The integer bin number.
        δϕ = ((ξᵢ + 1.0) - ξcurr) * Δξ      # The amount of phase we get in current bin.
        ξᵢ = mod(ξᵢ, N)                     # Make sure ξᵢ is not out of bounds. Can happen due to defn.
        if (δϕ > Δϕ) δϕ = Δϕ end            # All of the sample can go in the current bin.
        ϕleft = 1 - ϕadded                  # How much phase is left to fill the buffer.
        # Will we need to dump the buffer?
        fracδϕ = (ϕleft > δϕ) ? δϕ : ϕleft
        Ybuf[o+ξᵢ] += fracδϕ * valperϕ
        ϕadded += fracδϕ
        # If we need to dump the buffer...
        # NOTE: This is an exact test, unlike PRESTO's TEST_ONE (|ϕadded - 1| < 1e-12).
        # The buffer is filled by adding ϕleft = 1 - ϕadded, and a + (1 - a) == 1.0
        # holds exactly in IEEE double precision for any a ∈ [0, 1]. See BUGS.md.
        if isone(ϕadded)
            for j ∈ eachindex(Y, Ybuf) Y[j] += Ybuf[j] end  # Dump the buffer into the profile array.
            for j ∈ eachindex(Ybuf) Ybuf[j] = 0.0 end       # Reset the buffer with zeroes.
            fracδϕ = δϕ - ϕleft                             # Get the rest of δϕ...
            Ybuf[o+ξᵢ] += fracδϕ * valperϕ                  # ...and add the rest of the it to the new buffer.
            ϕadded = fracδϕ                           # Then, correct for the phase added.
        end
        Δϕ -= δϕ
        ξcurr += δϕ * N
    end
    ϕadded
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
    ξ = mod(floor(Int, (ϕlow + 0.5 * Δϕ) * N + 1e-12), N)
    Ybuf[firstindex(Ybuf)+ξ] += 1.0
    Y[firstindex(Y)+ξ] += x
end

"""
    fold!(Y, X, δt, f₀, t₀=0.0, ϕ₀=0.0, fd=0.0, fdd=0.0, standard=true)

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
    t₀=0.0,
    ϕ₀=0.0,
    fd=0.0,
    fdd=0.0,
    standard=true,
)
    fold!(Y, FoldState(Y), X, δt, f₀, t₀, ϕ₀, fd, fdd, standard)
end

"""
    FoldState(Y)

The state that [`fold!`](@ref) carries over between consecutive pieces of the
same time series: the drizzle buffer (with the same indices as the profile `Y`),
the amount of phase already added to it, and the running fold statistics.
Create one per profile before the first call, then pass it to every call.
These are the `buffer`, `phaseadded` and `stats` arguments of PRESTO's `fold()`.
"""
mutable struct FoldState{B<:AbstractVector{Float64}}
    Ybuf::B
    ϕadded::Float64
    stats::FoldStatistics
end

FoldState(Y::AbstractVector) = FoldState(fill!(similar(Y, Float64), 0.0), 0.0, FoldStatistics())

"""
    fold!(Y, state, X, δt, f₀, t₀=0.0, ϕ₀=0.0, fd=0.0, fdd=0.0, standard=true)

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
    t₀=0.0,
    ϕ₀=0.0,
    fd=0.0,
    fdd=0.0,
    standard=true,
)
    axes(state.Ybuf) == axes(Y) ||
        throw(ArgumentError("the state's buffer and the profile must have the same indices"))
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
    for (k, i) ∈ enumerate(eachindex(X))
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
    for i ∈ eachindex(Y)
        stats.μₚ += Y[i]
    end
    stats.μₚ /= n

    stats.χᵣ² = 0.0
    for i ∈ eachindex(Y)
        stats.χᵣ² += (Y[i] - stats.μₚ)^2
    end
    if stats.N > 1
        stats.σ² /= (stats.N - 1.0)
    end
    stats.σₚ² = stats.σ² * stats.N * (1 / n)
    stats.χᵣ² /= (stats.σₚ² * (n - 1))
    stats, Float64(cyclic(ϕnext))
end

"""
    fold(X, δt, f₀, n=64, t₀=0.0, ϕ₀=0.0, fd=0.0, fdd=0.0, standard=true)

Fold the time series `X` into a new profile of `n` bins. Returns the profile,
the fold statistics and the cyclic phase at the end of the data. See
[`fold!`](@ref) for the meaning of the arguments.
"""
function fold(
    X,
    δt,
    f₀,
    n=64,
    t₀=0.0,
    ϕ₀=0.0,
    fd=0.0,
    fdd=0.0,
    standard=true,
)
    Y = zeros(Float64, n)
    stats, ϕnext = fold!(Y, X, δt, f₀, t₀, ϕ₀, fd, fdd, standard)
    Y, stats, ϕnext
end

"""
    TLSMState(n)
    TLSMState(Y)

The normal equations that [`tlsm!`](@ref) accumulates for an `n`-bin profile
(or for a profile with the same indices as `Y`):

- `A = WᵀW`, an `n × n` matrix,
- `b = Wᵀx`, with the same indices as the profile,
- `nrot`, the number of turns the data covers (`Σ|Δϕ|`),
- `N`, the number of samples.

`Wᵢₖ` is the overlap, in bins, between sample `i` and bin `k`. Call
[`tlsmprofile`](@ref) to solve for the profile, and [`reset!`](@ref) to start
the next sub-integration. These are `mxWTW` and `vWTd_T` in PulsarX's
`ArchiveLite::runTRLSM`.
"""
mutable struct TLSMState{B<:AbstractVector{Float64}}
    A::Matrix{Float64}
    b::B
    nrot::Float64
    N::Int64
end

TLSMState(n::Integer) = TLSMState(zeros(n, n), zeros(n), 0.0, 0)
TLSMState(Y::AbstractVector) = TLSMState(zeros(length(Y), length(Y)), fill!(similar(Y, Float64), 0.0), 0.0, 0)

"""
    reset!(state::TLSMState)

Zero the accumulated normal equations, ready for the next sub-integration.
"""
function reset!(state::TLSMState)
    fill!(state.A, 0.0)
    fill!(state.b, 0.0)
    state.nrot = 0.0
    state.N = 0
    state
end

"""
    tlsmsample!(A, b, n, ϕlow, Δϕ, x)

Add a sample of value `x` to the normal equations. The sample sweeps the phases
from `ϕlow` to `ϕlow + Δϕ`. The sample's row of `W` holds the overlap, in bins,
with each bin it touches:

- the first and last bins get the fraction of the bin that the sample covers,
- every bin in between gets 1,
- a sample that starts and ends in one bin gives that bin `|Δϕ| n`.

The weights add up to `|Δϕ| n`. A sample that sweeps a whole turn or more
touches some bins twice; their weights are then summed. PulsarX refuses such
samples.
"""
function tlsmsample!(A, b, n, ϕlow, Δϕ, x)
    # A negative frequency: the sample sweeps the phases backwards.
    lo, Δ = (Δϕ < 0) ? (ϕlow + Δϕ, -Δϕ) : (ϕlow, Δϕ)
    hi = lo + Δ
    ξlow = floor(Int, lo * n)
    ξhigh = floor(Int, hi * n)
    nξ = ξhigh - ξlow + 1
    @inline weight(l) =
        nξ == 1 ? Δ * n :
        l == 0 ? (ξlow + 1) - lo * n :
        l == nξ - 1 ? hi * n - ξhigh : 1.0
    o = firstindex(b)
    for l ∈ 0:nξ-1
        wₗ = weight(l)
        k = mod(ξlow + l, n)
        b[o+k] += wₗ * x
        for m ∈ 0:nξ-1
            A[k+1, mod(ξlow + m, n)+1] += wₗ * weight(m)
        end
    end
end

"""
    tlsm!(state, X, δt, f₀, t₀=0.0, ϕ₀=0.0, fd=0.0, fdd=0.0)

Add the time series `X` to the normal equations in `state` (a
[`TLSMState`](@ref)). The arguments mean the same as in [`fold!`](@ref): sample
`k` covers the times `t₀ + (k-1)δt` to `t₀ + kδt`, and the phase is
`ϕ(t) = ϕ₀ + f₀ t + fd t²/2 + fdd t³/6`, computed in `Double64`. Call it again
on consecutive pieces of a time series to accumulate them, then solve with
[`tlsmprofile`](@ref). Returns the cyclic phase at the end of the data.
"""
function tlsm!(state::TLSMState, X, δt, f₀, t₀=0.0, ϕ₀=0.0, fd=0.0, fdd=0.0)
    n = length(state.b)
    T = Double64
    f₀ = T(f₀)
    fd = T(fd) / 2
    fdd = T(fdd) / 6
    t₀ = T(t₀)
    δt = T(δt)
    ϕ₀ = T(ϕ₀)

    ϕ = phase(t₀, f₀, fd, fdd, ϕ₀)
    for (k, i) ∈ enumerate(eachindex(X))
        ϕnext = phase(t₀ + k * δt, f₀, fd, fdd, ϕ₀)
        Δϕ = Float64(ϕnext - ϕ)
        tlsmsample!(state.A, state.b, n, Float64(cyclic(ϕ)), Δϕ, X[i])
        state.nrot += abs(Δϕ)
        ϕ = ϕnext
    end
    state.N += length(X)
    Float64(cyclic(ϕ))
end

"""
    tlsmprofile(state; λ=1.0)

Solve the normal equations in `state` (a [`TLSMState`](@ref)) for the profile,
with Tikhonov (ridge) regularisation of strength `λ`:

    Y = g (WᵀW / nrot + λI)⁻¹ Wᵀx,    g = sum(WᵀW) / (nrot n) + λ.

This is the "TRLSM" folding of PulsarX (`psrfold_* --render`; Men et al. 2023,
A&A 679, A20). Each sample is modelled as the integral of the profile over the
phase that it sweeps, and the fold undoes that smearing. PulsarX always uses
`λ = 1`. The gain `g` puts the result on the same scale as `Wᵀx`, which is what
an ordinary drizzled fold gives (up to a factor of the bins per sample). It
also keeps the limit `λ → ∞` equal to `Wᵀx`. A smaller `λ` gives a sharper but
noisier profile.

Deconvolution only matters when a sample spans about a bin or more. When samples
are much shorter than a bin, the result is close to `Wᵀx`.
"""
function tlsmprofile(state::TLSMState; λ=1.0)
    λ > 0 || throw(ArgumentError("λ must be positive"))
    state.nrot > 0 || throw(ArgumentError("no data has been added to the state"))
    n = length(state.b)
    M = state.A ./ state.nrot
    g = sum(M) / n + λ
    for k ∈ 1:n
        M[k, k] += λ
    end
    c = cholesky!(Symmetric(M)) \ collect(state.b)
    Y = similar(state.b)
    for (j, k) ∈ zip(eachindex(Y), 1:n)
        Y[j] = g * c[k]
    end
    Y
end

"""
    tlsmfold(X, δt, f₀, n=64, t₀=0.0, ϕ₀=0.0, fd=0.0, fdd=0.0; λ=1.0)

Fold the time series `X` into an `n`-bin profile with Tikhonov-regularised least
squares. Returns the profile and the cyclic phase at the end of the data. See
[`tlsm!`](@ref) and [`tlsmprofile`](@ref).
"""
function tlsmfold(X, δt, f₀, n=64, t₀=0.0, ϕ₀=0.0, fd=0.0, fdd=0.0; λ=1.0)
    state = TLSMState(n)
    ϕnext = tlsm!(state, X, δt, f₀, t₀, ϕ₀, fd, fdd)
    tlsmprofile(state; λ), ϕnext
end

# Folded cubes.

"""
    channels(X)

The channels of `X`: a vector is a single channel, and the rows of an
`nchan × nsamp` matrix (a dynamic spectrum) are the channels.
"""
channels(X::AbstractVector) = (X,)
channels(X::AbstractMatrix) = (view(X, c, :) for c ∈ axes(X, 1))
channels(_) = throw(ArgumentError("the data must be a time series (a vector) or a dynamic spectrum (an nchan × nsamp matrix)"))

nchannels(::AbstractVector) = 1
nchannels(X::AbstractMatrix) = size(X, 1)
nchannels(X) = channels(X)

"""
    subranges(ax, nsub)

Split the sample indices `ax` into `nsub` consecutive parts of `length(ax) ÷ nsub`
samples each, dropping the remainder (as prepfold does). Returns, for each part,
its indices and the 0-based offset of its first sample.
"""
function subranges(ax, nsub::Integer)
    ns = length(ax)
    1 ≤ nsub ≤ ns || throw(ArgumentError("need 1 ≤ nsub ≤ $ns (the number of samples), got $nsub"))
    m = ns ÷ nsub
    [(ax[begin+s*m:begin+(s+1)*m-1], s * m) for s ∈ 0:nsub-1]
end

"""The dispersion constant, in s MHz² pc⁻¹ cm³, as used by PRESTO."""
const KDM = 4.148808e3

"""
    dmdelays(nchan, dm, freqs, fref)

The dispersion delay, in seconds, of each channel relative to the frequency
`fref` (in MHz): `KDM dm (1/f² - 1/fref²)`. `fref` defaults to the highest
frequency, and `fref = Inf` gives the delays relative to infinite frequency.
For `dm = 0` the delays are all zero and `freqs` is not needed.
"""
function dmdelays(nchan, dm, freqs, fref)
    iszero(dm) && return zeros(nchan)
    isnothing(freqs) && throw(ArgumentError("a non-zero DM needs the channel frequencies, freqs"))
    length(freqs) == nchan ||
        throw(ArgumentError("need one frequency per channel: got $(length(freqs)) for $nchan channels"))
    fref = isnothing(fref) ? maximum(freqs) : fref
    [KDM * dm * (1 / f^2 - 1 / fref^2) for f ∈ freqs]
end

"""
    foldcube!(Y, X, δt, f₀, t₀=0.0, ϕ₀=0.0, fd=0.0, fdd=0.0, standard=true;
              dm=0.0, freqs=nothing, fref=nothing)

Fold `X` into the cube `Y`, of size `nbin × nchan × nsub`, so that `Y[:, c, s]`
is the profile of channel `c` in sub-integration `s`. `X` is either a time series
(a vector, so `nchan = 1`) or a dynamic spectrum: an `nchan × nsamp` matrix with
time along the rows. The samples are split into `nsub` equal parts of
`nsamp ÷ nsub` samples, and any remainder is dropped, as in prepfold. `Y` should
be all zeros on entry. The other arguments mean the same as in [`fold!`](@ref).

Each channel is folded as prepfold folds its sub-integrations: the drizzle buffer
carries over from one sub-integration to the next, but each sub-integration gets
its own statistics. As in PRESTO, the last partial turn, still in the buffer, does
not reach `Y`.

With a non-zero `dm` (in pc cm⁻³), each channel is shifted by its dispersion
delay relative to `fref` (see [`dmdelays`](@ref)). `freqs` holds the channel
frequencies in MHz, and `fref` defaults to the highest one. The delays shift the
phase model exactly, not by whole samples.

Returns an `nchan × nsub` matrix of [`FoldStatistics`](@ref), one per profile,
and the cyclic phase at the end of each channel. Use [`combine`](@ref) to add up
sub-integrations, e.g. `combine(eachslice(view(Y, :, c, :); dims=2), stats[c, :])`.
"""
function foldcube!(
    Y::AbstractArray{<:AbstractFloat,3},
    X,
    δt,
    f₀,
    t₀=0.0,
    ϕ₀=0.0,
    fd=0.0,
    fdd=0.0,
    standard=true;
    dm=0.0,
    freqs=nothing,
    fref=nothing,
)
    nchan = nchannels(X)
    n, nc, nsub = size(Y)
    nc == nchan || throw(ArgumentError("the cube has $nc channels, but the data has $nchan"))
    parts = subranges(axes(X, ndims(X)), nsub)
    delays = dmdelays(nchan, dm, freqs, fref)
    T = Double64
    stats = Matrix{FoldStatistics}(undef, nchan, nsub)
    ϕnext = zeros(nchan)
    for (c, (x, delay)) ∈ enumerate(zip(channels(X), delays))
        state = FoldState(zeros(n))
        for (s, (r, lo)) ∈ enumerate(parts)
            state.stats = FoldStatistics()
            # The start time is kept in extended precision; see BUGS.md #1.
            tstart = T(t₀) + lo * T(δt) - delay
            _, ϕnext[c] = fold!(view(Y, :, c, s), state, view(x, r), δt, f₀, tstart, ϕ₀, fd, fdd, standard)
            stats[c, s] = state.stats
        end
    end
    stats, ϕnext
end

"""
    foldcube(X, δt, f₀, n=64, t₀=0.0, ϕ₀=0.0, fd=0.0, fdd=0.0, standard=true;
             nsub=1, dm=0.0, freqs=nothing, fref=nothing)

Fold the time series or dynamic spectrum `X` into a new `n × nchan × nsub` cube.
Returns the cube, the statistics of each profile and the cyclic phase at the end
of each channel. See [`foldcube!`](@ref).
"""
function foldcube(
    X,
    δt,
    f₀,
    n=64,
    t₀=0.0,
    ϕ₀=0.0,
    fd=0.0,
    fdd=0.0,
    standard=true;
    nsub=1,
    dm=0.0,
    freqs=nothing,
    fref=nothing,
)
    Y = zeros(Float64, n, nchannels(X), nsub)
    stats, ϕnext = foldcube!(Y, X, δt, f₀, t₀, ϕ₀, fd, fdd, standard; dm, freqs, fref)
    Y, stats, ϕnext
end

"""
    tlsmfoldcube(X, δt, f₀, n=64, t₀=0.0, ϕ₀=0.0, fd=0.0, fdd=0.0;
                 λ=1.0, nsub=1, dm=0.0, freqs=nothing, fref=nothing)

Fold the time series or dynamic spectrum `X` into an `n × nchan × nsub` cube with
Tikhonov-regularised least squares: each profile `Y[:, c, s]` is
[`tlsmprofile`](@ref) of its own channel and sub-integration, as in PulsarX. The
data layout, the sub-integrations and the DM keywords are as in
[`foldcube!`](@ref). Returns the cube and the cyclic phase at the end of each
channel.
"""
function tlsmfoldcube(
    X,
    δt,
    f₀,
    n=64,
    t₀=0.0,
    ϕ₀=0.0,
    fd=0.0,
    fdd=0.0;
    λ=1.0,
    nsub=1,
    dm=0.0,
    freqs=nothing,
    fref=nothing,
)
    nchan = nchannels(X)
    parts = subranges(axes(X, ndims(X)), nsub)
    delays = dmdelays(nchan, dm, freqs, fref)
    T = Double64
    Y = zeros(Float64, n, nchan, nsub)
    ϕnext = zeros(nchan)
    state = TLSMState(n)
    for (c, (x, delay)) ∈ enumerate(zip(channels(X), delays))
        for (s, (r, lo)) ∈ enumerate(parts)
            reset!(state)
            tstart = T(t₀) + lo * T(δt) - delay
            ϕnext[c] = tlsm!(state, view(x, r), δt, f₀, tstart, ϕ₀, fd, fdd)
            Y[:, c, s] .= tlsmprofile(state; λ)
        end
    end
    Y, ϕnext
end

include("statistics.jl")
include("search.jl")

# Plotting: the methods live in the Makie extension (ext/EpochFoldingMakieExt.jl).

"""
    foldplot(Y, stats=nothing; f₀, δt, kwargs...) -> Makie.Figure

Plot the folded cube `Y` (`nbin × nchan × nsub`, from [`foldcube`](@ref) or
[`tlsmfoldcube`](@ref)) as a prepfold-style diagnostic page. Needs a Makie
backend: run `using CairoMakie` (or GLMakie, WGLMakie) first.

The page shows:

- the summed profile, over two turns;
- the sub-integrations against phase, with the cumulative reduced χ² against
  time;
- the channels against phase (if `nchan > 1`);
- the fold parameters and prepfold's significance ([`foldsigma`](@ref));
- the reduced χ² against DM (if `nchan > 1`), period and period derivative,
  and the P–Ṗ plane ([`dmsearch`](@ref), [`ppdotsearch`](@ref)).

Without `stats` (a TLSM cube has none), only the profile panels and the
parameters are drawn.

Keywords:

- `f₀`, `δt` (required), `fd=0.0`, `dm=0.0`, `freqs=nothing`, `fref=nothing`,
  `standard=true`: the fold's parameters, as passed to [`foldcube`](@ref);
- `search=true`: draw the search panels;
- `dms`, `Δfs`, `Δfds`: the trial grids (default: [`searchgrid`](@ref));
- `title=""`: a title for the page;
- `colormap=:binary`: the colour map of the greyscale panels;
- `figure=(;)`: keywords for `Makie.Figure`, such as `size`.

[`foldplot!`](@ref) draws the same page into an existing figure or grid
position.
"""
function foldplot end

"""
    foldplot!(gp, Y, stats=nothing; f₀, δt, kwargs...) -> Makie.GridLayout

Draw the page of [`foldplot`](@ref) into `gp`, a `Makie.Figure` or a grid
position within one (such as `fig[1, 2]`). Takes the same keywords as
[`foldplot`](@ref), except `figure`. Returns the layout that holds the panels.
"""
function foldplot! end

function __init__()
    Base.Experimental.register_error_hint(MethodError) do io, exc, _, _
        if exc.f === foldplot || exc.f === foldplot!
            print(io, "\nPlotting needs a Makie backend: run `using CairoMakie` (or GLMakie, WGLMakie) first.")
        end
    end
end

end
