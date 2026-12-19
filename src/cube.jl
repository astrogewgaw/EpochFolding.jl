"""
    channels(X)

The channels of `X`: a vector is a single channel, and the rows of an
`nchan × nsamp` matrix (a dynamic spectrum) are the channels.
"""
channels(X::AbstractVector) = (X,)
channels(X::AbstractMatrix) = (view(X, c, :) for c in axes(X, 1))
function channels(_)
    return throw(
        ArgumentError(
            "the data must be a time series (a vector) or a dynamic spectrum (an nchan × " *
                "nsamp matrix)",
        ),
    )
end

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
    1 ≤ nsub ≤ ns || throw(
        ArgumentError("need 1 ≤ nsub ≤ $ns (the number of samples), got $nsub")
    )
    m = ns ÷ nsub
    return [
        (ax[(begin + s * m):(begin + (s + 1) * m - 1)], s * m) for s in 0:(nsub - 1)
    ]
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
    isnothing(freqs) &&
        throw(ArgumentError("a non-zero DM needs the channel frequencies, freqs"))
    length(freqs) == nchan || throw(
        ArgumentError(
            "need one frequency per channel: got $(length(freqs)) for $nchan channels",
        ),
    )
    fref = isnothing(fref) ? maximum(freqs) : fref
    return [KDM * dm * (1 / f^2 - 1 / fref^2) for f in freqs]
end

"""
    foldcube!(
        Y, X, δt, f₀, t₀ = 0.0, ϕ₀ = 0.0, fd = 0.0, fdd = 0.0, standard = true;
        dm = 0.0, freqs = nothing, fref = nothing
    )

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
and the cyclic phase at the end of each channel. Use [`combineprofs`](@ref) to add up
sub-integrations, e.g. `combineprofs(eachslice(view(Y, :, c, :); dims=2), stats[c, :])`.
"""
function foldcube!(
        Y::AbstractArray{<:AbstractFloat, 3},
        X,
        δt,
        f₀,
        t₀ = 0.0,
        ϕ₀ = 0.0,
        fd = 0.0,
        fdd = 0.0,
        standard = true;
        dm = 0.0,
        freqs = nothing,
        fref = nothing,
    )
    nchan = nchannels(X)
    n, nc, nsub = size(Y)
    nc == nchan ||
        throw(ArgumentError("the cube has $nc channels, but the data has $nchan"))
    parts = subranges(axes(X, ndims(X)), nsub)
    delays = dmdelays(nchan, dm, freqs, fref)
    T = Double64
    stats = Matrix{FoldStatistics}(undef, nchan, nsub)
    ϕnext = zeros(nchan)
    for (c, (x, delay)) in enumerate(zip(channels(X), delays))
        state = FoldState(zeros(n))
        for (s, (r, lo)) in enumerate(parts)
            state.stats = FoldStatistics()
            # The start time is kept in extended precision; see BUGS.md #1.
            tstart = T(t₀) + lo * T(δt) - delay
            _, ϕnext[c] = fold!(
                view(Y, :, c, s),
                state,
                view(x, r),
                δt,
                f₀,
                tstart,
                ϕ₀,
                fd,
                fdd,
                standard,
            )
            stats[c, s] = state.stats
        end
    end
    return stats, ϕnext
end

"""
    foldcube(
        X, δt, f₀, n = 64, t₀ = 0.0, ϕ₀ = 0.0, fd = 0.0, fdd = 0.0, standard = true;
        nsub = 1, dm = 0.0, freqs = nothing, fref = nothing
    )

Fold the time series or dynamic spectrum `X` into a new `n × nchan × nsub` cube.
Returns the cube, the statistics of each profile and the cyclic phase at the end
of each channel. See [`foldcube!`](@ref).
"""
function foldcube(
        X,
        δt,
        f₀,
        n = 64,
        t₀ = 0.0,
        ϕ₀ = 0.0,
        fd = 0.0,
        fdd = 0.0,
        standard = true;
        nsub = 1,
        dm = 0.0,
        freqs = nothing,
        fref = nothing,
    )
    Y = zeros(Float64, n, nchannels(X), nsub)
    stats, ϕnext = foldcube!(
        Y, X, δt, f₀, t₀, ϕ₀, fd, fdd, standard; dm, freqs, fref
    )
    return Y, stats, ϕnext
end

"""
    tlsmfoldcube(
        X, δt, f₀, n = 64, t₀ = 0.0, ϕ₀ = 0.0, fd = 0.0, fdd = 0.0;
        λ = 1.0, nsub = 1, dm = 0.0, freqs = nothing, fref = nothing
    )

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
        n = 64,
        t₀ = 0.0,
        ϕ₀ = 0.0,
        fd = 0.0,
        fdd = 0.0;
        λ = 1.0,
        nsub = 1,
        dm = 0.0,
        freqs = nothing,
        fref = nothing,
    )
    nchan = nchannels(X)
    parts = subranges(axes(X, ndims(X)), nsub)
    delays = dmdelays(nchan, dm, freqs, fref)
    T = Double64
    Y = zeros(Float64, n, nchan, nsub)
    ϕnext = zeros(nchan)
    state = TLSMState(n)
    for (c, (x, delay)) in enumerate(zip(channels(X), delays))
        for (s, (r, lo)) in enumerate(parts)
            tlsmreset!(state)
            tstart = T(t₀) + lo * T(δt) - delay
            ϕnext[c] = tlsm!(state, view(x, r), δt, f₀, tstart, ϕ₀, fd, fdd)
            Y[:, c, s] .= tlsmprofile(state; λ)
        end
    end
    return Y, ϕnext
end
