# Searching a folded cube in DM, frequency and frequency derivative, as prepfold
# does after folding: the profiles are not refolded, but rotated by whole bins and
# summed. See `prepfold_pipeline.c` (the search loop), `prepfold_utils.c`
# (`correct_subbands_for_DM`) and `fold.c` (`combine_profs`) in PRESTO.

"""
    nearestint(x)

Round to the nearest integer, with halves away from zero: PRESTO's `NEAREST_INT`.
"""
nearestint(x) = round(Int, x, RoundNearestTiesAway)

"""
    rotation(delay, n)

The offset, in bins, that PRESTO's `combine_profs` gives a profile of `n` bins
delayed by `delay` bins: bin `j` of the profile goes to bin `j - offset`
(mod `n`), so a positive delay shifts the profile to the right.
"""
function rotation(delay, n)
    d = rem(-delay, n)
    d < 0 && (d += n)
    return floor(Int, d + 0.5)
end

"""
    addrotated!(out, Y, delay)

Add the profile `Y`, delayed by `delay` bins as in [`combineprofs`](@ref), to `out`
(with indices `1:n`).
"""
function addrotated!(out, Y, delay)
    n = length(out)
    o = rotation(delay, n)
    for (j, i) in enumerate(eachindex(Y))
        out[mod(j - 1 - o, n) + 1] += Y[i]
    end
    return out
end

"""
    subtimes(stats, δt)

The start time of each sub-integration of a folded cube, relative to the first,
from the number of samples in each (`stats[1, s].N`, as returned by
[`foldcube!`](@ref)). These are prepfold's `parttimes`.
"""
function subtimes(stats::AbstractMatrix{FoldStatistics}, δt)
    N = [s.N for s in view(stats, firstindex(stats, 1), :)]
    return δt .* (cumsum(N) .- N)
end

"""
    duration(stats, δt)

The length of the data in a folded cube, in seconds.
"""
function duration(stats::AbstractMatrix{FoldStatistics}, δt)
    return δt * sum(s -> s.N, view(stats, firstindex(stats, 1), :))
end

"""
    dmshifts(dm, f₀, n; foldeddm = 0.0, freqs = nothing, fref = nothing)

The delay of each channel of a cube folded at `foldeddm` but dispersed at `dm`,
in whole bins of an `n`-bin profile at frequency `f₀`, with the sign that
[`combineprofs`](@ref) needs to align the channels: the residual dispersion delay
`dmdelays(dm) - dmdelays(foldeddm)`, converted to bins and rounded with
[`nearestint`](@ref), as in prepfold's `correct_subbands_for_DM`.
"""
function dmshifts(dm, f₀, n; foldeddm = 0.0, freqs = nothing, fref = nothing)
    nchan = isnothing(freqs) ? 1 : length(freqs)
    d = dmdelays(nchan, dm, freqs, fref) .- dmdelays(nchan, foldeddm, freqs, fref)
    return [-nearestint(dₖ * abs(f₀) * n) for dₖ in d]
end

"""
    dedisperse(Y, stats, dm; f₀, foldeddm = 0.0, freqs = nothing, fref = nothing)

Sum the channels of the folded cube `Y` (`nbin × nchan × nsub`, with the
statistics `stats` from [`foldcube!`](@ref)) after shifting each by its residual
dispersion delay at the trial `dm` ([`dmshifts`](@ref)). `foldeddm` is the DM the
cube was folded at, and `freqs`/`fref` are as in [`foldcube!`](@ref). Returns an
`nbin × nsub` matrix of profiles and the statistics of each sub-integration,
summed with [`combineprofs`](@ref). This is prepfold's `correct_subbands_for_DM`.
"""
function dedisperse(
        Y::AbstractArray{<:Real, 3},
        stats::AbstractMatrix{FoldStatistics},
        dm;
        f₀,
        foldeddm = 0.0,
        freqs = nothing,
        fref = nothing,
    )
    n, nchan, nsub = size(Y)
    size(stats) == (nchan, nsub) ||
        throw(ArgumentError("need one set of statistics per profile"))
    delays = nchan == 1 ? [0] : dmshifts(dm, f₀, n; foldeddm, freqs, fref)
    length(delays) == nchan || throw(ArgumentError("need one frequency per channel"))
    P = zeros(n, nsub)
    S = Vector{FoldStatistics}(undef, nsub)
    for (s, ks) in enumerate(axes(Y, 3))
        Yₛ, S[s] = combineprofs(
            [view(Y, :, c, ks) for c in axes(Y, 2)], view(stats, :, s); delays
        )
        P[:, s] .= Yₛ
    end
    return P, S
end

"""
    shiftedredchi(P, μₚ, σₚ², delays, buf, dof)

The reduced χ² of the profiles in the columns of `P` combined with `delays`, for
the summed profile mean `μₚ` and variance `σₚ²` and `dof` degrees of freedom,
using `buf` as workspace. With `dof = dofeff(n, f₀, δt)`, this is a faster
`redchi(last(combineprofs(eachcol(P), stats; delays)), f₀, δt)`.
"""
function shiftedredchi(P, μₚ, σₚ², delays, buf, dof)
    fill!(buf, 0.0)
    for (k, s) in enumerate(axes(P, 2))
        addrotated!(buf, view(P, :, s), delays[k])
    end
    return sum(y -> (y - μₚ)^2, buf) / σₚ² / dof
end

"""
    dmsearch(Y, stats, dms; f₀, δt, dm = 0.0, freqs, fref = nothing, standard = true)

Search the folded cube `Y` (`nbin × nchan × nsub`, from [`foldcube!`](@ref)
with the statistics `stats`) over the trial DMs `dms`: for each, shift every
channel by its residual dispersion delay ([`dmshifts`](@ref)), sum all profiles
and compute the reduced χ² ([`redchi`](@ref)). `dm` is the DM the cube was folded
at; `f₀` and `δt` are the folding frequency and the sampling time. Returns a
vector with the reduced χ² of each trial.

This is the DM loop of prepfold's search, at the folding period.
"""
function dmsearch(
        Y::AbstractArray{<:Real, 3},
        stats::AbstractMatrix{FoldStatistics},
        dms;
        f₀,
        δt,
        dm = 0.0,
        freqs,
        fref = nothing,
        standard::Bool = true,
    )
    n, nchan, nsub = size(Y)
    size(stats) == (nchan, nsub) ||
        throw(ArgumentError("need one set of statistics per profile"))
    μₚ = sum(s -> s.μₚ, stats)
    σₚ² = sum(s -> s.σₚ², stats)
    dof = dofeff(n, f₀, δt; standard)
    P = reshape(collect(Float64, Y), n, nchan * nsub)
    buf = zeros(n)
    return map(dms) do trial
        delays = repeat(dmshifts(trial, f₀, n; foldeddm = dm, freqs, fref), nsub)
        return shiftedredchi(P, μₚ, σₚ², delays, buf, dof)
    end
end

"""
    ppdotsearch(
        Y, stats, Δfs, Δfds; f₀, δt, dm = 0.0, freqs = nothing, fref = nothing,
        atdm = dm, standard = true
    )

Search the folded cube `Y` (`nbin × nchan × nsub`, from [`foldcube!`](@ref)
with the statistics `stats`) over offsets in frequency, `Δfs`, and in frequency
derivative, `Δfds`, from the folding values. The channels are first summed at
the DM `atdm` ([`dedisperse`](@ref); `dm` is the DM the cube was folded at).
For each pair, sub-integration `s`, which starts at time `tₛ`
([`subtimes`](@ref)), is delayed by the phase `Δf tₛ + Δfd tₛ²/2` (in bins),
then all are summed and the reduced χ² ([`redchi`](@ref)) is computed.

Returns a `length(Δfs) × length(Δfds)` matrix of reduced χ². The best trial
frequency is `f₀ + Δf`, and the best derivative is the folding one plus `Δfd`.
This is the P–Ṗ plane of prepfold's search (`combine_profs` with the delays of
`prepfold_plot.c`).
"""
function ppdotsearch(
        Y::AbstractArray{<:Real, 3},
        stats::AbstractMatrix{FoldStatistics},
        Δfs,
        Δfds;
        f₀,
        δt,
        dm = 0.0,
        freqs = nothing,
        fref = nothing,
        atdm = dm,
        standard::Bool = true,
    )
    n = size(Y, 1)
    P, S = dedisperse(Y, stats, atdm; f₀, foldeddm = dm, freqs, fref)
    t = subtimes(stats, δt)
    μₚ = sum(s -> s.μₚ, S)
    σₚ² = sum(s -> s.σₚ², S)
    dof = dofeff(n, f₀, δt; standard)
    buf = zeros(n)
    delays = similar(t)
    χ = zeros(length(Δfs), length(Δfds))
    for (j, Δfd) in enumerate(Δfds), (i, Δf) in enumerate(Δfs)
        @. delays = (Δf * t + Δfd * t^2 / 2) * n
        χ[i, j] = shiftedredchi(P, μₚ, σₚ², delays, buf, dof)
    end
    return χ
end

"""
    searchgrid(
        stats; f₀, δt, nbin, dm = 0.0, freqs = nothing, npfact = 2, ndmfact = 3,
        pstep = 2, pdstep = 4, dmstep = 2
    )

prepfold's default search grid for a cube of `nbin`-bin profiles with the
statistics `stats`. Returns a named tuple:

- `Δfs`: `2 npfact nbin + 1` frequency offsets, in steps that drift the pulse by
  `pstep` bins over the observation (`Δf = k pstep / (nbin T)`);
- `Δfds`: as many frequency-derivative offsets, in steps that drift it by
  `pdstep` bins (`Δfd = 2 k pdstep / (nbin T²)`);
- `dms`: `2 ndmfact nbin + 1` DMs around `dm`, in steps that delay the lowest
  channel by `dmstep` bins (none at all for a single channel), never below 0.

The defaults are prepfold's `-npfact`, `-ndmfact`, `-pstep`, `-pdstep` and
`-dmstep`.
"""
function searchgrid(
        stats::AbstractMatrix{FoldStatistics};
        f₀,
        δt,
        nbin::Integer,
        dm = 0.0,
        freqs = nothing,
        npfact::Integer = 2,
        ndmfact::Integer = 3,
        pstep::Integer = 2,
        pdstep::Integer = 4,
        dmstep::Integer = 2,
    )
    T = duration(stats, δt)
    k = (-npfact * nbin):(npfact * nbin)
    Δfs = k .* pstep ./ (nbin * T)
    Δfds = 2 .* k .* pdstep ./ (nbin * T^2)
    if isnothing(freqs) || length(freqs) < 2
        dms = [float(dm)]
    else
        # prepfold's dm_from_delay, for a delay of dmstep bins at the lowest frequency.
        Δdm = dmstep / (abs(f₀) * nbin) * 0.000241 * minimum(freqs)^2
        m = ndmfact * nbin
        lo = max(0.0, dm - m * Δdm)
        dms = lo .+ (0:2m) .* Δdm
    end
    return (; Δfs, Δfds, dms)
end
