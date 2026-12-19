# Methods on TimeDomainRadioData's containers. A `TimeSeries` or `DynamicSpectrum`
# carries its sampling time, start time and channel frequencies, and a
# `FoldEphemeris` the spin model, referenced to its epoch: so `δt`, `t₀`, `f₀`,
# `fd`, `fdd` and `freqs` need not be passed. The folded results keep the DM,
# reference frequency and sampling time that the searches on them need. The
# fold statistics are returned alongside, as for plain arrays.

const TDD = TimeDomainRadioData

"""
The start of `x` relative to the epoch of `eph`, in seconds, in extended
precision (as `fold!` keeps its times).
"""
function t₀(x, eph::FoldEphemeris)
    return (Double64(TDD.starttime(x)) - Double64(eph.epoch)) * 86400
end

"""
    fold(ts::TimeSeries, eph::FoldEphemeris; n = 64, ϕ₀ = 0.0, standard = true)
    fold(ts::TimeSeries, f₀; n = 64, fd = 0.0, fdd = 0.0, ϕ₀ = 0.0, standard = true)

Fold `ts` into an `n`-bin `PulseProfile` with the spin model `eph` (or `f₀`,
`fd` and `fdd` at the start of `ts`). Returns the profile, the fold statistics
and the cyclic phase at the end of the data. See [`fold!`](@ref).
"""
function fold(
        ts::TimeSeries, eph::FoldEphemeris; n::Integer = 64, ϕ₀ = 0.0, standard::Bool = true
    )
    δt = TDD.sampletime(ts)
    Y, stats, ϕ = fold(
        parent(ts), δt, eph.f0, n, t₀(ts, eph), ϕ₀, eph.f1, eph.f2, standard
    )
    return PulseProfile(Y, eph, ts.dm, TDD.info(ts), TDD.reffreq(ts), δt), stats, ϕ
end

function fold(ts::TimeSeries, f₀::Real; fd = 0.0, fdd = 0.0, kw...)
    return fold(ts, FoldEphemeris(f₀, fd, fdd, TDD.starttime(ts)); kw...)
end

"""
    tlsmfold(ts::TimeSeries, eph::FoldEphemeris; n = 64, ϕ₀ = 0.0, λ = 1.0)

Fold `ts` into an `n`-bin `PulseProfile` by regularised least squares. Returns
the profile and the cyclic phase at the end of the data. See
[`tlsmfold`](@ref).
"""
function tlsmfold(ts::TimeSeries, eph::FoldEphemeris; n::Integer = 64, ϕ₀ = 0.0, λ = 1.0)
    δt = TDD.sampletime(ts)
    Y, ϕ = tlsmfold(parent(ts), δt, eph.f0, n, t₀(ts, eph), ϕ₀, eph.f1, eph.f2; λ)
    return PulseProfile(Y, eph, ts.dm, TDD.info(ts), TDD.reffreq(ts), δt), ϕ
end

# The DM and reference frequency of data at DM `spec.dm`, folded with a further
# `dm` relative to `fref`: the two must share a reference to add up.
function folded(spec::DynamicSpectrum, dm, fref)
    iszero(dm) && return spec.dm, TDD.reffreq(spec)
    spec.dm == 0 ||
        TDD.reffreq(spec) == fref ||
        throw(
        ArgumentError(
            "spec is already dedispersed, referenced to $(TDD.reffreq(spec)) MHz: " *
                "folding it at a further " *
                "DM, referenced to $fref MHz, would mix the two",
        ),
    )
    return spec.dm + dm, Float64(fref)
end

"""
    foldcube(
        spec::DynamicSpectrum, eph::FoldEphemeris;
        n = 64, nsub = 1, ϕ₀ = 0.0, standard = true, dm = 0.0, fref = fhigh(spec)
    )

Fold every channel of `spec` into a `FoldedCube` of `n` bins and `nsub`
sub-integrations, with the spin model `eph`, shifting the channels by their
delays at a further `dm` relative to `fref`. The cube is at DM
`dm(spec) + dm`. Returns the cube, the statistics of each profile and the
cyclic phase at the end of each channel. See [`foldcube!`](@ref).
"""
function foldcube(
        spec::DynamicSpectrum,
        eph::FoldEphemeris;
        n::Integer = 64,
        nsub::Integer = 1,
        ϕ₀ = 0.0,
        standard::Bool = true,
        dm = 0.0,
        fref = TDD.fhigh(spec),
    )
    δt = TDD.sampletime(spec)
    fs = collect(TDD.freqs(spec))
    cubedm, cubefref = folded(spec, dm, fref)
    Y, stats, ϕ = foldcube(
        parent(spec),
        δt,
        eph.f0,
        n,
        t₀(spec, eph),
        ϕ₀,
        eph.f1,
        eph.f2,
        standard;
        nsub,
        dm,
        freqs = fs,
        fref,
    )
    cube = FoldedCube(
        Y, fs, subtimes(stats, δt), eph, cubedm, TDD.info(spec), cubefref, δt
    )
    return cube, stats, ϕ
end

"""
    tlsmfoldcube(
        spec::DynamicSpectrum, eph::FoldEphemeris; n = 64, nsub = 1, ϕ₀ = 0.0, λ = 1.0,
        dm = 0.0, fref = fhigh(spec)
    )

As `foldcube(spec, eph)`, by regularised least squares. Returns the cube and
the cyclic phase at the end of each channel. See [`tlsmfoldcube`](@ref).
"""
function tlsmfoldcube(
        spec::DynamicSpectrum,
        eph::FoldEphemeris;
        n::Integer = 64,
        nsub::Integer = 1,
        ϕ₀ = 0.0,
        λ = 1.0,
        dm = 0.0,
        fref = TDD.fhigh(spec),
    )
    δt = TDD.sampletime(spec)
    fs = collect(TDD.freqs(spec))
    cubedm, cubefref = folded(spec, dm, fref)
    Y, ϕ = tlsmfoldcube(
        parent(spec),
        δt,
        eph.f0,
        n,
        t₀(spec, eph),
        ϕ₀,
        eph.f1,
        eph.f2;
        λ,
        nsub,
        dm,
        freqs = fs,
        fref,
    )
    m = TDD.nsamples(spec) ÷ nsub
    return FoldedCube(
            Y, fs, (0:(nsub - 1)) .* (m * δt), eph, cubedm, TDD.info(spec), cubefref, δt
        ),
        ϕ
end

# The keywords that describe a cube to the array methods.
reference(c::FoldedCube) = isnan(TDD.reffreq(c)) ? nothing : TDD.reffreq(c)

function sampling(c::FoldedCube, δt)
    isnothing(δt) || return δt
    isnan(TDD.sampletime(c)) && throw(
        ArgumentError("the cube does not record its sampling time: pass it as δt"),
    )
    return TDD.sampletime(c)
end

"""
    dedisperse(cube::FoldedCube, stats, trialdm) -> (FoldedCube, stats)

Sum the channels of `cube` at the DM `trialdm`, as `dedisperse(Y, stats, dm)`.
Returns a one-channel cube at `trialdm`, at the reference frequency, and the
statistics of each sub-integration.
"""
function dedisperse(
        c::FoldedCube, stats::AbstractMatrix{FoldStatistics}, trialdm::Real
    )
    eph = TDD.ephemeris(c)
    P, S = dedisperse(
        parent(c),
        stats,
        trialdm;
        f₀ = eph.f0,
        foldeddm = c.dm,
        freqs = TDD.freqs(c),
        fref = reference(c),
    )
    fref = something(reference(c), TDD.fhigh(c))
    n, nsub = size(P)
    return FoldedCube(
            reshape(P, n, 1, nsub),
            [fref],
            TDD.times(c),
            eph,
            trialdm,
            TDD.info(c),
            fref,
            TDD.sampletime(c),
        ),
        S
end

"""
    dmsearch(cube::FoldedCube, stats, dms; δt = sampletime(cube), standard = true)

Search `cube` over the trial DMs `dms`, as `dmsearch(Y, stats, dms)`.
"""
function dmsearch(
        c::FoldedCube,
        stats::AbstractMatrix{FoldStatistics},
        dms;
        δt = nothing,
        standard::Bool = true,
    )
    return dmsearch(
        parent(c),
        stats,
        dms;
        f₀ = TDD.ephemeris(c).f0,
        δt = sampling(c, δt),
        dm = c.dm,
        freqs = TDD.freqs(c),
        fref = reference(c),
        standard,
    )
end

"""
    ppdotsearch(
        cube::FoldedCube, stats, Δfs, Δfds; δt = sampletime(cube), atdm = dm(cube),
        standard = true
    )

Search `cube` over offsets in frequency and frequency derivative from its
ephemeris, as `ppdotsearch(Y, stats, Δfs, Δfds)`.
"""
function ppdotsearch(
        c::FoldedCube,
        stats::AbstractMatrix{FoldStatistics},
        Δfs,
        Δfds;
        δt = nothing,
        atdm = c.dm,
        standard::Bool = true,
    )
    return ppdotsearch(
        parent(c),
        stats,
        Δfs,
        Δfds;
        f₀ = TDD.ephemeris(c).f0,
        δt = sampling(c, δt),
        dm = c.dm,
        freqs = TDD.freqs(c),
        fref = reference(c),
        atdm,
        standard,
    )
end

"""
    searchgrid(cube::FoldedCube, stats; δt = sampletime(cube), kw...)

prepfold's default search grid for `cube`, as `searchgrid(stats; f₀, δt, nbin)`.
"""
function searchgrid(
        c::FoldedCube, stats::AbstractMatrix{FoldStatistics}; δt = nothing, kw...
    )
    return searchgrid(
        stats;
        f₀ = TDD.ephemeris(c).f0,
        δt = sampling(c, δt),
        nbin = TDD.nbins(c),
        dm = c.dm,
        freqs = TDD.freqs(c),
        kw...,
    )
end
