# Plotting: the methods live in the Makie extension (ext/EpochFoldingMakieExt.jl).

"""
    foldplot(Y, stats = nothing; f₀, δt, kwargs...) -> Makie.Figure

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
    foldplot!(gp, Y, stats = nothing; f₀, δt, kwargs...) -> Makie.GridLayout

Draw the page of [`foldplot`](@ref) into `gp`, a `Makie.Figure` or a grid
position within one (such as `fig[1, 2]`). Takes the same keywords as
[`foldplot`](@ref), except `figure`. Returns the layout that holds the panels.
"""
function foldplot! end

function __init__()
    Base.Experimental.register_error_hint(MethodError) do io, exc, _, _
        if exc.f === foldplot || exc.f === foldplot!
            print(
                io,
                "\nPlotting needs a Makie backend: run `using CairoMakie` (or GLMakie, " *
                    "WGLMakie) first.",
            )
        end
    end
end
