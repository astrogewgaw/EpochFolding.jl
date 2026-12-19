module EpochFoldingMakieExt

using EpochFolding
using EpochFolding:
    FoldStatistics,
    combineprofs,
    redchi,
    foldsigma,
    dedisperse,
    dmsearch,
    ppdotsearch,
    searchgrid,
    subtimes,
    duration
using Makie

const Position = Union{Makie.GridPosition, Makie.GridSubposition}

function EpochFolding.foldplot(
        Y::AbstractArray{<:Real, 3}, stats = nothing; figure = (;), kwargs...
    )
    fig = Figure(; size = (1300, 900), figure...)
    EpochFolding.foldplot!(fig[1, 1], Y, stats; kwargs...)
    return fig
end

function EpochFolding.foldplot!(
        fig::Figure, Y::AbstractArray{<:Real, 3}, stats = nothing; kwargs...
    )
    return EpochFolding.foldplot!(fig[1, 1], Y, stats; kwargs...)
end

"""Two turns of each column of `P`, each scaled to [0, 1], as rows of a heatmap."""
function twoturns(P::AbstractMatrix)
    M = vcat(P, P)
    for c in eachcol(M)
        lo, hi = extrema(c)
        c .= hi > lo ? (c .- lo) ./ (hi - lo) : zero.(c)
    end
    return M
end

"""Bin edges for the (sorted) bin centres `x`."""
function edges(x)
    length(x) == 1 && return [x[1] - 0.5, x[1] + 0.5]
    mid = (x[1:(end - 1)] .+ x[2:end]) ./ 2
    return [2x[1] - mid[1]; mid; 2x[end] - mid[end]]
end

fmt(x; digits = 6) = string(round(x; sigdigits = digits) + 0.0)  # + 0.0 turns -0.0 into 0.0

function EpochFolding.foldplot!(
        gp::Position,
        Y::AbstractArray{<:Real, 3},
        stats::Union{Nothing, AbstractMatrix{FoldStatistics}} = nothing;
        f₀,
        δt,
        fd = 0.0,
        dm = 0.0,
        freqs = nothing,
        fref = nothing,
        standard::Bool = true,
        search::Bool = true,
        dms = nothing,
        Δfs = nothing,
        Δfds = nothing,
        title = "",
        colormap = :binary,
    )
    n, nchan, nsub = size(Y)
    isnothing(stats) ||
        size(stats) == (nchan, nsub) ||
        throw(
        ArgumentError(
            "need one set of statistics per profile: $(size(stats)) for $((nchan, nsub))",
        ),
    )
    isnothing(freqs) ||
        length(freqs) == nchan ||
        throw(
        ArgumentError(
            "need one frequency per channel: got $(length(freqs)) for $nchan channels",
        ),
    )
    hasstats = !isnothing(stats)
    search &= hasstats

    # The sub-integrations, summed over channels at the folding DM, and the
    # channels, summed over sub-integrations.
    P, S = if hasstats
        dedisperse(Y, stats, dm; f₀, foldeddm = dm, freqs, fref)
    else
        (dropdims(sum(Y; dims = 2); dims = 2), nothing)
    end
    F = dropdims(sum(Y; dims = 3); dims = 3)
    profile = vec(sum(P; dims = 2))
    ϕedges = range(0, 2; length = 2n + 1)
    ϕcentres = (ϕedges[1:(end - 1)] .+ ϕedges[2:end]) ./ 2

    # Time along the sub-integrations, if we know how long each is.
    if hasstats
        tstart = subtimes(stats, δt)
        T = duration(stats, δt)
        tedges = [tstart; T]
        tlabel = "Time (s)"
    else
        tedges = 0:nsub
        tlabel = "Sub-integration"
    end

    # Statistics and searches.
    if hasstats
        Ssum = last(combineprofs(eachcol(P), S))
        sig = foldsigma(Ssum, f₀, δt; standard)
        cumχ = [
            redchi(
                last(combineprofs(eachcol(view(P, :, 1:k)), view(S, 1:k))),
                f₀,
                δt;
                standard,
            ) for k in 1:nsub
        ]
    end
    dmsearched = search && nchan > 1 && !isnothing(freqs)
    χdm, bestdm = Float64[], dm
    if search
        grid = searchgrid(stats; f₀, δt, nbin = n, dm, freqs)
        dms = something(dms, grid.dms)
        Δfs = something(Δfs, grid.Δfs)
        Δfds = something(Δfds, grid.Δfds)
        if dmsearched
            χdm = dmsearch(Y, stats, dms; f₀, δt, dm, freqs, fref, standard)
            bestdm = dms[argmax(χdm)]
        end
        χpp = ppdotsearch(
            Y, stats, Δfs, Δfds; f₀, δt, dm, freqs, fref, atdm = bestdm, standard
        )
        ib, jb = Tuple(argmax(χpp))
        # Offsets in period (ms) and period derivative (s/s) from the folding values.
        ΔP = [(1 / (f₀ + Δf) - 1 / f₀) * 1.0e3 for Δf in Δfs]
        ΔṖ = [-Δfd / f₀^2 for Δfd in Δfds]
    end

    gl = GridLayout(gp)
    row = isempty(title) ? 0 : 1

    # Column 1: the profile and the sub-integrations.
    axprof = Axis(gl[row + 1, 1]; ylabel = "Intensity", title = "Profile")
    lines!(axprof, ϕcentres, vcat(profile, profile); color = :black)
    hidexdecorations!(axprof; grid = false, ticks = false)
    axtime = Axis(
        gl[(row + 2):(row + 3), 1];
        xlabel = "Phase",
        ylabel = tlabel,
        title = "Sub-integrations",
    )
    heatmap!(axtime, ϕedges, tedges, twoturns(P); colormap)
    linkxaxes!(axprof, axtime)
    xlims!(axtime, 0, 2)

    if hasstats
        axχt = Axis(gl[(row + 2):(row + 3), 2]; xlabel = "χ²ᵣ", title = "Cumulative")
        lines!(axχt, cumχ, (tstart .+ [tstart[2:end]; T]) ./ 2; color = :black)
        linkyaxes!(axtime, axχt)
        hideydecorations!(axχt; grid = false, ticks = false)
        colsize!(gl, 2, Relative(0.1))
    end
    col = hasstats ? 3 : 2

    # Column 3: the channels and the DM search.
    if nchan > 1
        fc = isnothing(freqs) ? collect(1.0:nchan) : collect(float.(freqs))
        order = sortperm(fc)
        axfreq = Axis(
            gl[(row + 1):(row + 2), col];
            xlabel = "Phase",
            ylabel = isnothing(freqs) ? "Channel" : "Frequency (MHz)",
            title = "Channels",
        )
        heatmap!(axfreq, ϕedges, edges(fc[order]), twoturns(F[:, order]); colormap)
        xlims!(axfreq, 0, 2)
        if dmsearched
            axdm = Axis(gl[row + 3, col]; xlabel = "DM (pc cm⁻³)", ylabel = "χ²ᵣ")
            lines!(axdm, dms, χdm; color = :black)
            vlines!(axdm, [bestdm]; color = :red, linestyle = :dash)
        end
        col += 1
    end

    # Last column: the parameters and the P–Ṗ search.
    P₀ = 1 / f₀
    info = String[
        "f₀ = $(fmt(f₀; digits = 12)) Hz",
        "P = $(fmt(1.0e3P₀; digits = 12)) ms",
        "ḟ = $(fmt(fd)) Hz/s",
        "Ṗ = $(fmt(-fd / f₀^2)) s/s",
        "DM = $(fmt(dm)) pc cm⁻³",
        "nbin = $n, nchan = $nchan, nsub = $nsub",
    ]
    if hasstats
        append!(
            info,
            [
                "T = $(fmt(T)) s, N = $(sum(s -> s.N, view(stats, 1, :)))",
                "χ²ᵣ = $(fmt(sig.redchi; digits = 5)) ($(fmt(sig.dof; digits = 5)) dof)",
                "log₁₀ P(noise) = $(fmt(sig.logp / log(10); digits = 4))",
                "σ = $(fmt(sig.sigma; digits = 4))",
            ],
        )
    end
    if search
        append!(
            info,
            [
                "Best: P = $(fmt(1.0e3 / (f₀ + Δfs[ib]); digits = 12)) ms",
                # as prepfold's switch_pfdot
                "      Ṗ = $(fmt(-(fd + Δfds[jb]) / f₀^2)) s/s",
            ],
        )
        dmsearched && push!(info, "      DM = $(fmt(bestdm))")
    end
    Label(
        gl[row + 1, col],
        join(info, "\n");
        justification = :left,
        halign = :left,
        valign = :top,
        tellwidth = false,
        font = :regular,
    )

    if search
        sub = GridLayout(gl[row + 2, col])
        axP = Axis(sub[1, 1]; xlabel = "P - P₀ (ms)", ylabel = "χ²ᵣ")
        lines!(axP, ΔP, χpp[:, jb]; color = :black)
        axṖ = Axis(sub[2, 1]; xlabel = "Ṗ - Ṗ₀ (s/s)", ylabel = "χ²ᵣ")
        lines!(axṖ, ΔṖ, χpp[ib, :]; color = :black)
        axpp = Axis(
            gl[row + 3, col];
            xlabel = "P - P₀ (ms)",
            ylabel = "Ṗ - Ṗ₀ (s/s)",
            title = "P–Ṗ",
        )
        # Sort the axes: the period falls as the frequency rises.
        iP, iṖ = sortperm(ΔP), sortperm(ΔṖ)
        heatmap!(axpp, ΔP[iP], ΔṖ[iṖ], χpp[iP, iṖ]; colormap = :viridis)
        scatter!(
            axpp, [ΔP[ib]], [ΔṖ[jb]]; color = :red, marker = :xcross, markersize = 12
        )
    end

    isempty(title) ||
        Label(gl[1, 1:ncols(gl)], title; fontsize = 20, font = :bold, tellwidth = false)
    return gl
end

end
