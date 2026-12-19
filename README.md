<div align="center">
<h1><code>EpochFolding.jl</code></h1>
<h4><i>Epoch folding, in Julia.</i></h4>
<br/>

![License][license]
![GitHub Stars][stars]
[![Gitmoji Badge][gitmoji_badge]][gitmoji]
[![CI][ci_badge]][ci]
[![Coverage][coverage_badge]][coverage]
[![Code Style: Blue][blue_badge]][blue]
[![Code Style: Runic][runic_badge]][runic]

<br/>
</div>

<div align="justify">

This package implements **epoch folding** in pure Julia. Epoch folding is a technique used to determine the periodicity of pulsed emission, as seen from sources like pulsars, magnetars, and others. Quoting from [**Bachetti et al. (2021)**](https://iopscience.iop.org/article/10.3847/1538-4357/abda4a):

>Let $(t _{j}, X _{j}) \forall j = 1, \dots N$ be pairs of flux measurements $X _{j}$ at times $t _{j}$. If we define $f$ as the candidate, and $\dot f, \ddot f, \dots$ as the frequency derivatives measured at a reference time $t _{\mathrm{ref}}$, we calculate the pulse phase of each $X _{j}$ as:
>
>$$\phi _{j}(t) = \phi _{0} + f(t _{j} - t _{\mathrm{ref}}) + 0.5 \dot{f} (t _{j} - t _{\mathrm{ref}})^{2} + \cdots ,$$
>
>where $\phi _{0}$ is the pulse phase at $t _{\mathrm{ref}}$, which is set to zero for unknown or candidate pulsars. [...] The folded or pulsed profile is then a histogram of these phases falling into $N _{\mathrm{bin}}$ equal phase bins between zero and $2\pi$, weighted by the flux in each sample:
>
>$$p _{i} = \sum _{j = 1} ^{N} X _{j} \theta (\phi _{j} - \phi _{\mathrm{mid}, i}), \quad i = 1, \dots, N _{\mathrm{bin}},$$
>
>where
>
>$$\phi _{\mathrm{mid}, i} = 2\pi \frac{i - 0.5}{N _{\mathrm{bin}}}$$
>
>is the phase corresponding to the middle of bin $i$ and
>
>$$
  \theta (x) =
  \begin{cases}
    1, & \text{if}\ |x| < 0.5 / N _{\mathrm{bin}} \\
    0, & \text{otherwise.}
  \end{cases}
$$

While the approach described above is the most common way to fold radio data, some software packages like [**`PRESTO`**][presto] use a slightly different approach: they assume that each sample is finite in duration and "drizzle" it over the appropriate pulse phase bins. Both approaches are implemented in this package; in fact, the code for both approaches is almost directly inspired from the code in `PRESTO`, with the occasional change made for Julia. Like `PRESTO`, this code also calculates and returns the statistics associated with the folded profile, including the $\chi^{2}$ statistic ([**Leahy et al. 1983**](https://ui.adsabs.harvard.edu/abs/1983ApJ...272..256L/abstract)). Note that only the basic folding mode of `PRESTO`'s `fold()` is supported: binary delays and on/off pairs (i.e., `flags = 0`) are not implemented.

Install it by typing and running:

```bash
] add EpochFolding
```

in the Julia REPL.

## Usage

```julia
using EpochFolding

# X: a time series, sampled every δt seconds, folded at the frequency f₀ (Hz).
Y, stats, ϕ = fold(X, δt, f₀, 64)                             # a 64-bin profile, its statistics, the end phase
Y, stats, ϕ = fold(X, δt, f₀, 64, 0.0, 0.0, fd, fdd)          # with frequency derivatives
Y, stats, ϕ = fold(X, δt, f₀, 64, 0.0, 0.0, 0.0, 0.0, false)  # each sample into one bin, not drizzled
```

`fold!(Y, state, X, …)` folds into an existing profile, with a `FoldState`, so that a long time series can be folded in consecutive pieces. A [**`TimeDomainRadioData.jl`**][tdd] `TimeSeries` is folded with the spin model of a `FoldEphemeris`, or with `f₀` at its start, and gives a `PulseProfile`:

```julia
using EpochFolding, TimeDomainRadioData

prof, stats, ϕ = fold(ts, f₀; n = 64, fd)
```

## Tikhonov-regularised folding

The package also implements the **Tikhonov-regularised least-squares (TLSM)** folding of [**`PulsarX`**][pulsarx] ([**Men et al. 2023**](https://www.aanda.org/articles/aa/full_html/2023/11/aa47356-23/aa47356-23.html)). It models each sample as the integral of the profile over the pulse phase that the sample sweeps, $x _{i} = \sum _{k} W _{ik} c _{k}$, where $W _{ik}$ is the overlap (in bins) between sample $i$ and bin $k$. It then solves for the profile with ridge regularisation:

$$c = g \left(\frac{W^{T} W}{n _{\mathrm{rot}}} + \lambda I\right)^{-1} W^{T} x,$$

where $n _{\mathrm{rot}}$ is the number of turns folded, and the gain $g$ keeps the profile on the same scale as $W^{T} x$, the ordinary drizzled fold. Ordinary folding smears the profile by the width of a sample; this undoes that smearing. It helps most when a sample spans about one profile bin or more, as for millisecond pulsars with coarse sampling. Use `tlsmfold` for a single call, or `tlsm!` and `tlsmprofile` to fold in pieces or in sub-integrations. `λ = 1` is `PulsarX`'s choice. A smaller value gives a sharper but noisier profile. The implementation is tested against `PulsarX`'s `psrfold_tim --render`.

## Folded cubes

Both kinds of folding can also produce a **folded cube**: one profile per frequency channel and sub-integration, as `prepfold` and `PulsarX` store them. `foldcube` (or `foldcube!`, into an existing cube) and `tlsmfoldcube` take either a time series (a vector) or a dynamic spectrum (an $N _{\mathrm{chan}} \times N _{\mathrm{samp}}$ matrix, with time along the rows), and return an $N _{\mathrm{bin}} \times N _{\mathrm{chan}} \times N _{\mathrm{sub}}$ cube. The keyword `nsub` splits the data into that many equal sub-integrations; as in `prepfold`, the drizzle buffer carries over from one sub-integration to the next, and each profile gets its own statistics. With `dm` (in pc cm $^{-3}$) and `freqs` (the channel frequencies, in MHz), each channel is shifted by its dispersion delay relative to `fref` (by default the highest frequency).

## Statistics

The package also computes the **statistics** of folded profiles and event phases, as described by [**Bachetti et al. (2021)**](https://iopscience.iop.org/article/10.3847/1538-4357/abda4a). These came from [**`PulsarSearch.jl`**][pulsarsearch] (Matteo Bachetti and contributors), which has been merged into this package.

- **prepfold's significance.**
  - `foldsigma` gives the reduced $\chi^{2}$, the probability that noise produces it, and the equivalent Gaussian significance, computed exactly as `prepfold` does for its `.bestprof` files.
  - Drizzling correlates neighbouring profile bins, so the $\chi^{2}$ has fewer degrees of freedom than $N _{\mathrm{bin}} - 1$. As in `prepfold`, `dofcorr` and `dofeff` correct for this (Bachetti et al. 2021, Appendix E).
  - `combineprofs` sums sub-integrations and their statistics.
  - `offpulseredchi` estimates the off-pulse reduced $\chi^{2}$ (`prepfold -fixchi`).
  - `chi2logp`, `chi2sigma` and `equivsigma` are ports of `PRESTO`'s routines for the far tails of these distributions.
- **The $Z^{2} _{n}$ statistic and the H-test.**
  - `zn` and `htest` work on event phases.
  - `znbinned` and `htestbinned` work on binned profiles. Use Poisson weights for counts, or Gaussian weights, from the expected noise variance, for folded radio data.
  - `znsearch` runs a $Z^{2} _{n}$ search over trial frequencies.
  - `znprob`, `zndetlevel` and `hprob` give probabilities and detection levels.
- **Multiple trials.** `multitrialp` and `singletrialp` convert between single-trial and multi-trial probabilities.

These are tested against `PRESTO` 6.3.3: `prepfold` and its Python package.

## Searching folded cubes

A folded cube can be **searched** as `prepfold` searches it: the profiles are not refolded, but rotated by whole bins and summed, and the reduced $\chi^{2}$ of each trial is computed. `dmsearch` tries a range of DMs, shifting each channel by its residual dispersion delay; `ppdotsearch` tries offsets in frequency and its derivative, shifting each sub-integration by the phase drift they cause. `searchgrid` gives `prepfold`'s default trials (`-npfact`, `-ndmfact`, `-pstep`, `-pdstep` and `-dmstep`), and `combineprofs` takes the `delays` of each profile, as `PRESTO`'s `combine_profs` does.

## Plotting

`foldplot` **plots** a folded cube as a `prepfold`-style diagnostic page: the profile, the sub-integrations and channels against phase, the cumulative $\chi^{2}$, the significance, and the DM, period and period-derivative searches. It is a [**Makie**][makie] extension, so load a backend first:

```julia
using EpochFolding, CairoMakie
Y, stats, = foldcube(X, δt, f₀, 64; nsub=32, dm, freqs)
fig = foldplot(Y, stats; f₀, δt, dm, freqs, title="My pulsar")
save("fold.png", fig)
```

`foldplot!` draws the same page into part of an existing figure. Without `stats` (as from `tlsmfoldcube`), only the profile panels are drawn.

## Example

Here is PSR J1643−1224, folded and plotted with `EpochFolding.jl`. The data is `GBT_Lband_PSR.fil`, the sample observation of Scott Ransom's [**`PRESTO` search tutorial**](https://www.cv.nrao.edu/~sransom/PRESTO_search_tutorial.pdf): 38 s with the Green Bank Telescope at L band, in 96 channels. The cube is folded at the tutorial's period and DM, searched in DM, period and period derivative, and folded again at the best trial. To make this figure yourself, run `julia --project=examples examples/foldplot.jl` from the root of the repository; it downloads the data (25 MB) to `examples/data/` on the first run.

![PSR J1643−1224, folded and plotted via EpochFolding.jl](./assets/example.png)

</div>

[gitmoji]: https://gitmoji.dev
[presto]: https://github.com/scottransom/presto
[tdd]: https://github.com/astrogewgaw/TimeDomainRadioData.jl
[pulsarx]: https://github.com/ypmen/PulsarX
[makie]: https://docs.makie.org
[pulsarsearch]: https://github.com/JuliaAstro/PulsarSearch.jl
[stars]: https://img.shields.io/github/stars/astrogewgaw/EpochFolding.jl?style=for-the-badge
[gitmoji_badge]: https://img.shields.io/badge/gitmoji-%20😜%20😍-FFDD67.svg?style=for-the-badge
[license]: https://img.shields.io/github/license/astrogewgaw/EpochFolding.jl?style=for-the-badge
[ci]: https://github.com/astrogewgaw/EpochFolding.jl/actions/workflows/CI.yml
[ci_badge]: https://img.shields.io/github/actions/workflow/status/astrogewgaw/EpochFolding.jl/CI.yml?branch=main&label=CI&style=for-the-badge
[coverage]: https://codecov.io/gh/astrogewgaw/EpochFolding.jl
[coverage_badge]: https://img.shields.io/codecov/c/github/astrogewgaw/EpochFolding.jl?style=for-the-badge
[blue]: https://github.com/JuliaDiff/BlueStyle
[blue_badge]: https://img.shields.io/badge/code%20style-blue-4495d1.svg?style=for-the-badge
[runic]: https://github.com/fredrikekre/Runic.jl
[runic_badge]: https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black?style=for-the-badge
