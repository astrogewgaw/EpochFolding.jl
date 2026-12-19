using Aqua
using EpochFolding
using EpochFolding: FoldState, FoldStatistics, fold, fold!
using EpochFolding: TLSMState, tlsmreset!, tlsm!, tlsmfold, tlsmprofile
using EpochFolding: foldcube, foldcube!, tlsmfoldcube, dmdelays
using EpochFolding: chi2logp, chi2sigma, equivsigma, psigma
using EpochFolding: multitrialp, logmultitrialp, singletrialp, logsingletrialp
using EpochFolding:
    zn, znbinned, znsearch, znprob, znlogprob, zndetlevel, htest, htestbinned, hprob
using EpochFolding: dofcorr, dofeff, redchi, foldsigma, combineprofs, offpulseredchi
using EpochFolding:
    dmsearch, ppdotsearch, searchgrid, dedisperse, subtimes, foldplot, foldplot!
using Distributions: Chisq, Normal, cquantile, logccdf
using OffsetArrays
using Random: Xoshiro
using Test
using TOML

const DATA = joinpath(@__DIR__, "data")

# The PRESTO foldstats fields, in the order stored in the reference file.
statsvec(s::FoldStatistics) = [s.N, s.μ, s.σ², s.n, s.μₚ, s.σₚ², s.χᵣ²]

"""
Fold `x` the way prepfold folds a single-channel time series: `npart`
sub-integrations, each read in blocks of `blocklen` samples. The drizzle buffer
carries over between sub-integrations, but each sub-integration gets its own
profile and statistics. Start times are computed exactly as prepfold does,
in double precision. Returns the profiles and statistics as matrices (one row
per sub-integration), and the statistics as a vector of `FoldStatistics`.
"""
function prepfold_like(x, ref, standard)
    dt, npart, nbin, blocklen = ref["dt"],
        ref["npart"], ref["proflen"],
        ref["blocklen"]
    reads_per_part = ref["pts_per_part"] ÷ blocklen
    proftime = blocklen * dt
    state = FoldState(zeros(nbin))
    profs = zeros(npart, nbin)
    stats = zeros(npart, 7)
    parts = FoldStatistics[]
    for ii in 0:(npart - 1)
        Y = zeros(nbin)
        state.stats = FoldStatistics()
        push!(parts, state.stats)
        parttime = ii * reads_per_part * proftime
        for jj in 0:(reads_per_part - 1)
            lo = (ii * reads_per_part + jj) * blocklen
            block = view(x, (lo + 1):(lo + blocklen))
            fold!(
                Y,
                state,
                block,
                dt,
                ref["f"],
                parttime + jj * proftime,
                ref["phs"],
                ref["fd"],
                ref["fdd"],
                standard,
            )
        end
        profs[ii + 1, :] = Y
        stats[ii + 1, :] = statsvec(state.stats)
    end
    return profs, stats, parts
end

reldiff(a, b) = maximum(abs.(a .- b)) / maximum(abs.(b))

# PulsarX computes in Float32 and stores Int16 profiles: one quantisation step is
# 1/32767 ≈ 3e-5 of the peak. Its TRLSM and PRESTO-style profiles differ by ~6e-2.
const PULSARX_RTOL = 1.0e-4

"""
Fold `x` the way PulsarX's `psrfold_tim --nosearch` does, and return the
profiles as it stores them in the archive. With `render = true` the fold is
TRLSM (`tlsmprofile`); otherwise it is PulsarX's PRESTO-style fold, `Wᵀx`.

- **Blocks.** The data is read in blocks of `ndump = ceil(blocksize/dt)`
  samples, and `nblock = ceil(tsubint) ÷ blocksize` blocks make a
  sub-integration. A trailing partial block is dropped, and so is a trailing
  partial sub-integration.
- **Equalisation.** Each `Float32` block is standardised with its own mean and
  rms. These come from `DataBuffer::get_mean_rms`, which adds to the previous
  values instead of starting from zero. `Equalize::filter` resets the mean to 0
  and the variance to 1 after every block, so only the variance keeps a `+1`
  from the second block on.
- **Normalisation.** `GridSearch::normalize` subtracts the mean of the
  half-profile window with the smallest sum. It then divides by the noise rms
  that `runTRLSM` accumulates from the equalised data (mean 0, variance 1).
"""
function pulsarx_like(x, ref, render)
    dt, f0, nbin = ref["dt"], ref["f0"], ref["nbin"]
    ndump = ceil(Int, ref["blocksize"] / dt)
    nblock = ceil(Int, ref["tsubint"]) ÷ ref["blocksize"]
    nsub = (length(x) ÷ ndump) ÷ nblock
    profs = zeros(nsub, nbin)
    vprev = 0.0
    for k in 0:(nsub - 1)
        state = TLSMState(nbin)
        for j in 0:(nblock - 1)
            lo = (k * nblock + j) * ndump
            blk = Float32.(view(x, (lo + 1):(lo + ndump)))
            m, v = 0.0, vprev
            for y in blk
                m += y
                v += y * y                              # A Float32 product, as in C++.
            end
            m /= ndump
            v = v / ndump - m * m
            sd = (v == 0) ? 1.0 : sqrt(v)
            blk .= Float32.((blk .- m) ./ sd)
            vprev = 1.0
            tlsm!(state, blk, dt, f0, lo * EpochFolding.Double64(dt))  # Exact start times.
        end
        p = render ? tlsmprofile(state) : copy(state.b)
        # GridSearch::normalize.
        h = nbin ÷ 2
        boxsum = sum(p[1:h])
        lowest, istart = boxsum, 0
        for i in 0:(nbin - 1)
            boxsum += p[mod(i + h, nbin) + 1] - p[i + 1]
            if boxsum < lowest
                lowest, istart = boxsum, i + 1
            end
        end
        μ = sum(p[mod(i, nbin) + 1] for i in istart:(istart + h - 1)) / h
        σ = sqrt(nblock * (ndump ÷ nbin) * (dt * nbin * f0)^2)
        profs[k + 1, :] = (p .- μ) ./ σ
    end
    return profs
end

@testset "EpochFolding.jl" begin
    ref = TOML.parsefile(joinpath(DATA, "J1643_reference.toml"))
    npts = ref["npart"] * ref["pts_per_part"]
    x = Float64.(read!(joinpath(DATA, "J1643.dat"), Vector{Float32}(undef, npts)))

    @testset "matches prepfold on PSR J1643-1224 ($mode)" for (mode, standard) in (
            ("drizzle", true), ("samples", false),
        )
        refprofs = permutedims(reduce(hcat, ref[mode]["profs"]))
        refstats = permutedims(reduce(hcat, ref[mode]["stats"]))
        profs, stats = prepfold_like(x, ref, standard)
        @test size(profs) == size(refprofs)
        # PRESTO rounds each sample time to double precision (≈ 1e-12 turns here),
        # while this package computes it in Double64. In drizzle mode, that moves
        # slivers of a sample between neighbouring bins, so the per-part profiles
        # differ by about 1e-11 (relative). Delta-mode profiles are identical.
        @test reldiff(profs, refprofs) < (standard ? 1.0e-10 : 1.0e-15)
        @test reldiff(sum(profs; dims = 1), sum(refprofs; dims = 1)) < 1.0e-12
        @testset "stats: $name" for (k, name) in enumerate(
                (
                    "numdata",
                    "data_avg",
                    "data_var",
                    "numprof",
                    "prof_avg",
                    "prof_var",
                    "redchi",
                )
            )
            @test stats[:, k] ≈ refstats[:, k] rtol = 1.0e-9
        end
    end

    @testset "matches PulsarX on PSR J1643-1224 ($mode)" for (mode, render) in (
            ("render", true), ("presto", false),
        )
        pref = TOML.parsefile(joinpath(DATA, "J1643_pulsarx_reference.toml"))
        pref["dt"] = ref["dt"]
        refprofs = permutedims(reduce(hcat, pref[mode]["profs"]))
        profs = pulsarx_like(x, pref, render)
        @test size(profs) == size(refprofs) == (pref["nsubint"], pref["nbin"])
        @test reldiff(profs, refprofs) < PULSARX_RTOL
    end

    @testset "folding in pieces matches a single call ($mode)" for (
            mode, standard,
        ) in (
            ("drizzle", true), ("samples", false),
        )
        dt, f = ref["dt"], ref["f"]
        Y1, s1, ϕ1 = fold(x, dt, f, 64, 0.0, 0.25, ref["fd"], 0.0, standard)
        Y = zeros(64)
        state = FoldState(Y)
        # incl. 1-sample and empty pieces
        bounds = [0, 1, 2, 2, 1000, 77777, 200000, length(x)]
        s, ϕ = state.stats, 0.0
        for (lo, hi) in zip(bounds[1:(end - 1)], bounds[2:end])
            s, ϕ = fold!(
                Y,
                state,
                view(x, (lo + 1):hi),
                dt,
                f,
                lo * dt,
                0.25,
                ref["fd"],
                0.0,
                standard,
            )
        end
        @test reldiff(Y, Y1) < 1.0e-12
        @test s.N == s1.N == length(x)
        @test s.μ ≈ s1.μ rtol = 1.0e-12
        @test s.σ² ≈ s1.σ² rtol = 1.0e-12
        @test s.χᵣ² ≈ s1.χᵣ² rtol = 1.0e-9
        @test isfinite(s.σ²)
        @test ϕ ≈ ϕ1 atol = 1.0e-9
    end

    @testset "array types and indexing" begin
        x = randn(5000)
        for standard in (true, false)
            Y, s, ϕ = fold(x, 1.0e-3, 7.3, 32, 0.2, 0.3, 1.0e-3, 0.0, standard)

            Yo = OffsetVector(zeros(32), -5)
            so, ϕo = fold!(
                Yo,
                OffsetVector(x, 100),
                1.0e-3,
                7.3,
                0.2,
                0.3,
                1.0e-3,
                0.0,
                standard,
            )
            @test parent(Yo) == Y
            @test so.χᵣ² == s.χᵣ²
            @test ϕo == ϕ

            Y32 = zeros(Float32, 32)
            fold!(Y32, x, 1.0e-3, 7.3, 0.2, 0.3, 1.0e-3, 0.0, standard)
            @test Y32 ≈ Y rtol = 1.0e-5
        end
        @test_throws MethodError fold!(zeros(Int, 32), x, 1.0e-3, 7.3)
        @test_throws ArgumentError fold!(
            zeros(16), FoldState(zeros(32)), x, 1.0e-3, 7.3
        )
    end

    @testset "TLSM folding" begin
        n, δt, ϕ₀ = 32, 1.0e-4, 0.1
        z = randn(100_000)

        @testset "Wᵀx is the drizzled fold, scaled by the bins per sample" begin
            f = 237.3                                   # 0.76 bins per sample
            st = TLSMState(n)
            tlsm!(st, z, δt, f, 0.0, ϕ₀)
            Y = zeros(n)
            fs = FoldState(Y)
            fold!(Y, fs, z, δt, f, 0.0, ϕ₀)
            @test reldiff(st.b, f * δt * n .* (Y .+ fs.Ybuf)) < 1.0e-12
            @test st.N == length(z)
            @test st.nrot ≈ f * δt * length(z) rtol = 1.0e-10
            @test sum(st.A) ≈ sum(abs2, f * δt * n) * length(z) rtol = 1.0e-3
            @test st.A ≈ st.A'
            # Strong regularisation gives back Wᵀx.
            @test reldiff(tlsmprofile(st; λ = 1.0e9), st.b) < 1.0e-8
        end

        @testset "recovers a noise-free profile as λ → 0" begin
            f = 741.0                                   # 2.37 bins per sample
            c = [exp(-((k - 10) / 1.5)^2) for k in 0:(n - 1)]
            # Each sample is the exact integral of the step profile c over the
            # phases it sweeps, i.e. its row of W times c.
            xs = map(1:50_000) do i
                a, b = f * (i - 1) * δt + ϕ₀, f * i * δt + ϕ₀
                tmp = TLSMState(n)
                EpochFolding.tlsmsample!(tmp.A, tmp.b, n, a - floor(a), b - a, 1.0)
                sum(tmp.b .* c)
            end
            st = TLSMState(n)
            tlsm!(st, xs, δt, f, 0.0, ϕ₀)
            κ = sum(st.A) / n                           # The gain times nrot as λ → 0.
            @test maximum(abs.(tlsmprofile(st; λ = 1.0e-8) ./ κ .- c)) < 1.0e-7
            # The default λ = 1 is biased, but sharper than the drizzled fold.
            Yd, = fold(xs, δt, f, n, 0.0, ϕ₀)
            @test maximum(tlsmprofile(st)) / κ > maximum(Yd) / sum(Yd) * sum(c)
        end

        @testset "folding in pieces matches a single call" begin
            f, fd = 337.1, -1.0e-3
            Y1, ϕ1 = tlsmfold(z, δt, f, n, 0.5, ϕ₀, fd)
            st = TLSMState(n)
            bounds = [0, 1, 1, 999, 54321, length(z)]
            ϕ = 0.0
            for (lo, hi) in zip(bounds[1:(end - 1)], bounds[2:end])
                ϕ = tlsm!(st, view(z, (lo + 1):hi), δt, f, 0.5 + lo * δt, ϕ₀, fd)
            end
            # Float64 piece start times, see BUGS.md #1
            @test reldiff(tlsmprofile(st), Y1) < 1.0e-10
            @test ϕ ≈ ϕ1 atol = 1.0e-9
            tlsmreset!(st)
            @test iszero(st.A) && iszero(st.b) && st.nrot == 0 && st.N == 0
        end

        @testset "negative frequency, wide samples and indices" begin
            # Folding at -f reverses the phases, so the profile comes out reversed.
            Yp, = tlsmfold(z, δt, 337.1, n)
            Ym, = tlsmfold(z, δt, -337.1, n)
            # Bin k (phases k/n to (k+1)/n) maps to -(k+1)/n to -k/n, which is bin n-1-k.
            @test reldiff(Ym, reverse(Yp)) < 1.0e-9
            # Samples longer than a turn are allowed (PulsarX refuses them).
            Yw, = tlsmfold(z[1:1000], 1.0e-2, 150.0, 8)
            @test all(isfinite, Yw)
            # Offset profiles and inputs, and Float32 data.
            so = TLSMState(OffsetVector(zeros(n), -3))
            tlsm!(so, OffsetVector(z, 100), δt, 337.1)
            Yo = tlsmprofile(so)
            @test axes(Yo) == axes(so.b)
            @test parent(Yo) == Yp
            Y32, = tlsmfold(Float32.(z), δt, 337.1, n)
            @test Y32 ≈ Yp rtol = 1.0e-5
        end

        @test_throws ArgumentError tlsmprofile(TLSMState(n))
        @test_throws ArgumentError tlsmprofile(TLSMState(n); λ = 0.0)
    end

    @testset "Folded cubes" begin
        dt, fj, nbin, npart = ref["dt"], ref["f"], ref["proflen"], ref["npart"]
        # Read the data again: some testsets above assign to `x`.
        xj = Float64.(
            read!(joinpath(DATA, "J1643.dat"), Vector{Float32}(undef, npts))
        )

        @testset "matches prepfold's sub-integrations ($mode)" for (
                mode, standard,
            ) in (
                ("drizzle", true), ("samples", false),
            )
            refprofs = permutedims(reduce(hcat, ref[mode]["profs"]))
            refstats = permutedims(reduce(hcat, ref[mode]["stats"]))
            Y, stats, = foldcube(
                xj,
                dt,
                fj,
                nbin,
                0.0,
                ref["phs"],
                ref["fd"],
                ref["fdd"],
                standard;
                nsub = npart,
            )
            @test size(Y) == (nbin, 1, npart)
            @test size(stats) == (1, npart)
            profs = permutedims(Y[:, 1, :])
            @test reldiff(profs, refprofs) < (standard ? 1.0e-10 : 1.0e-15)
            @test reduce(vcat, statsvec.(permutedims(stats[1, :]))') ≈ refstats rtol =
                1.0e-9
            pl, = prepfold_like(xj, ref, standard)
            @test reldiff(profs, pl) < 1.0e-10
        end

        z = randn(Xoshiro(3), 50_001)
        δt, f, n = 1.0e-4, 237.3, 32

        @testset "nsub = 1 is fold / tlsmfold" begin
            for standard in (true, false)
                Y, s, ϕ = fold(z, δt, f, n, 0.2, 0.1, 1.0e-3, 0.0, standard)
                Yc, sc, ϕc = foldcube(z, δt, f, n, 0.2, 0.1, 1.0e-3, 0.0, standard)
                @test Yc[:, 1, 1] == Y
                @test statsvec(sc[1, 1]) == statsvec(s)
                @test ϕc == [ϕ]
            end
            Yt, ϕt = tlsmfold(z, δt, f, n, 0.2, 0.1, 1.0e-3)
            Ytc, ϕtc = tlsmfoldcube(z, δt, f, n, 0.2, 0.1, 1.0e-3)
            @test Ytc[:, 1, 1] == Yt
            @test ϕtc == [ϕt]
        end

        @testset "TLSM sub-integrations" begin
            nsub = 7
            Y, ϕ = tlsmfoldcube(z, δt, f, n, 0.2, 0.1; nsub)
            m = length(z) ÷ nsub
            for s in 1:nsub
                Ys, ϕs = tlsmfold(
                    z[((s - 1) * m + 1):(s * m)],
                    δt,
                    f,
                    n,
                    0.2 + EpochFolding.Double64((s - 1) * m) * δt,
                    0.1,
                )
                @test reldiff(Y[:, 1, s], Ys) < 1.0e-12
                s == nsub && @test ϕ[1] ≈ ϕs atol = 1.0e-12
            end
        end

        @testset "dynamic spectrum at DM = 0" begin
            D = repeat(permutedims(z), 3)
            Y1, _, ϕ1 = foldcube(z, δt, f, n; nsub = 4)
            Y, _, ϕ = foldcube(D, δt, f, n; nsub = 4)
            @test size(Y) == (n, 3, 4)
            @test all(Y[:, c, :] == Y1[:, 1, :] for c in 1:3)
            @test ϕ == fill(ϕ1[1], 3)
            Yt1, = tlsmfoldcube(z, δt, f, n; nsub = 4)
            Yt, = tlsmfoldcube(D, δt, f, n; nsub = 4)
            @test all(Yt[:, c, :] == Yt1[:, 1, :] for c in 1:3)
        end

        @testset "dispersion delays" begin
            freqs = [300.0, 333.0, 366.0, 400.0]
            # Local, so that the testsets below keep the outer f, δt and n.
            local f, δt, n
            dm, f, δt, n, ns = 50.0, 1.7, 1.0e-3, 64, 20_000
            delays = dmdelays(4, dm, freqs, nothing)
            @test delays[end] == 0
            @test delays[1] ≈ EpochFolding.KDM * dm * (1 / 300^2 - 1 / 400^2)
            # A noise-free, dispersed pulse train, peaking at phase 0.3.
            pulse(ϕ) = exp(-(mod(ϕ - 0.3 + 0.5, 1) - 0.5)^2 / (2 * 0.02^2))
            D = [pulse(f * ((k - 0.5) * δt - delays[c])) for c in 1:4, k in 1:ns]
            peaks(Y) = [argmax(Y[:, c, 1]) for c in 1:size(Y, 2)]
            for cube in (foldcube, tlsmfoldcube)
                Y = first(cube(D, δt, f, n; dm, freqs))
                @test allequal(peaks(Y))
                @test peaks(Y)[1] == floor(Int, 0.3 * n) + 1
                @test !allequal(peaks(first(cube(D, δt, f, n))))
                # Relative to infinite frequency, every channel moves by the same phase.
                Yinf = first(cube(D, δt, f, n; dm, freqs, fref = Inf))
                @test allequal(peaks(Yinf))
            end
            @test_throws ArgumentError foldcube(D, δt, f, n; dm)
            @test_throws ArgumentError foldcube(D, δt, f, n; dm, freqs = freqs[1:3])
            @test_throws ArgumentError tlsmfoldcube(
                D, δt, f, n; dm, freqs = freqs[1:3]
            )
        end

        @testset "indices, types and argument checks" begin
            D = randn(Xoshiro(4), 3, 10_000)
            Y, _, ϕ = foldcube(D, δt, f, n; nsub = 5)
            Yo, _, ϕo = foldcube(OffsetArray(D, -1, 7), δt, f, n; nsub = 5)
            @test Yo == Y && ϕo == ϕ
            Yt, = tlsmfoldcube(D, δt, f, n; nsub = 5)
            Yto, = tlsmfoldcube(OffsetArray(D, -1, 7), δt, f, n; nsub = 5)
            @test Yto == Yt
            Y32, = foldcube(Float32.(D), δt, f, n; nsub = 5)
            @test Y32 ≈ Y rtol = 1.0e-5
            Yp = zeros(Float32, n, 3, 5)
            foldcube!(Yp, D, δt, f)
            @test Yp ≈ Y rtol = 1.0e-5
            @test_throws ArgumentError foldcube!(zeros(n, 2, 5), D, δt, f)
            @test_throws ArgumentError foldcube(D, δt, f, n; nsub = 0)
            @test_throws ArgumentError foldcube(D, δt, f, n; nsub = 10_001)
            @test_throws ArgumentError tlsmfoldcube(D, δt, f, n; nsub = 0)
            @test_throws ArgumentError foldcube(randn(2, 2, 2), δt, f, n)
        end
    end

    @testset "negative phase in delta mode" begin
        # A large negative fd makes the frequency, and so the phase, negative.
        x = randn(10_000)
        Y, _, ϕ = fold(x, 1.0e-3, 1.0, 32, 0.0, 0.0, -50.0, 0.0, false)
        @test sum(Y) ≈ sum(x)
        @test 0 ≤ ϕ < 1
    end

    @testset "Statistics" begin
        sref = TOML.parsefile(joinpath(DATA, "J1643_stats_reference.toml"))
        # Read the data again: some testsets above assign to `x`.
        xj = Float64.(
            read!(joinpath(DATA, "J1643.dat"), Vector{Float32}(undef, npts))
        )

        # The tests and examples of PulsarSearch.jl, under the new names.
        @testset "Z²ₙ (from PulsarSearch.jl)" begin
            @test zn(Float64[], 2) == 0
            # One event: 2n. PulsarSearch.jl returned 0.
            @test zn([0.5], 2) == 4
            @test zn(collect(1:10) / 10, 2) < 1.0e-10
            @test zn(ones(10), 2) == 40
            @test zn([10.0, 0.0, 0.0, 0.0, 0.0], 2) == 20
            @test znbinned(zeros(10), 2) == 0
            @test znbinned(ones(10), 2) < 1.0e-10
            @test znbinned([10.0, 0.0, 0.0, 0.0, 0.0], 2) == 40

            rng = Xoshiro(1)
            f = 1.123
            ϕ = 0.5 .+ 0.1 .* randn(rng, 10_000)
            t = sort((ϕ .+ floor.(1000 .* rand(rng, 10_000))) ./ f)
            freqs, z = znsearch(t, 2, 1.0, 1.5; oversample = 4)
            freqsb, zb = znsearch(t, 2, 1.0, 1.5; oversample = 4, nbin = 256)
            @test freqs == freqsb
            @test abs(freqs[argmax(z)] - f) < 1.0e-3
            @test abs(freqsb[argmax(zb)] - f) < 1.0e-3
            @test zb[argmax(z)] ≈ z[argmax(z)] rtol = 0.1
            # Absolute times far from zero give the same result.
            _, z9 = znsearch(t .+ 1.0e9, 2, 1.0, 1.5; oversample = 4)
            @test z9 ≈ z rtol = 1.0e-4
        end

        @testset "probabilities (from PulsarSearch.jl)" begin
            @testset "multi-trial round trip, ntrial = $n" for n in (
                    1, 10, 100, 1000, 10_000, 100_000,
                )
                # Keep pₙ well below 1, where it can still be inverted.
                for p₁ in (1.0e-8, 1.0e-5, 0.1 / n)
                    @test singletrialp(multitrialp(p₁, n), n) ≈ p₁ rtol = 1.0e-8
                end
                @test logsingletrialp(logmultitrialp(-1000.0, n), n) ≈ -1000.0
            end
            @test multitrialp(1.0e-3, 1) ≈ 1.0e-3
            @test multitrialp(0.5, 2) ≈ 0.75
            @test singletrialp(0.75, 2) ≈ 0.5

            @test zndetlevel(2) ≈ 13.276704135987625
            @test zndetlevel(4, 0.01; ntrial = 2) ≈
                zndetlevel(4, singletrialp(0.01, 2))
            @test zndetlevel(2, 0.01; nsummed = 3) ≈ cquantile(Chisq(12), 0.01) / 3
            @testset "detection level ↔ probability, ntrial = $n" for n in (
                    1, 10, 100, 1000, 100_000,
                )
                level = zndetlevel(2, 0.1; ntrial = n)
                @test znprob(level, 2; ntrial = n) ≈ 0.1
                @test znlogprob(level, 2; ntrial = n) ≈ log(0.1)
            end
            @test znprob(0.0, 3) == 1

            pvalues = [
                0.15865525393145707,
                0.0013498980316301035,
                9.865877e-10,
                6.22096e-16,
                3.0567e-138,
            ]
            @test psigma.(pvalues) ≈ [1, 3, 6, 8, 25] atol = 0.1
            @test equivsigma.(log.(pvalues)) == psigma.(pvalues)
        end

        @testset "against Distributions.jl" begin
            for dof in (1, 2, 5, 31.5, 64, 300),
                    χ² in
                    (0.1, 1.0, 10.0, 50.0, 99.0, 101.0, 300.0, 1199.0, 1201.0, 3000.0)
                # Distributions.jl itself throws here (from SpecialFunctions.expintx).
                (dof, χ²) == (300, 3000.0) && continue
                exact = logccdf(Chisq(dof), χ²)
                asymptotic = χ² > 1200 || (dof > 30 && χ² > 100)
                # atol: near p = 1, log p is about -1e-30, and 0 is as good.
                @test chi2logp(χ², dof) ≈ exact rtol = (
                    asymptotic ? 1.0e-4 : 1.0e-10
                ) atol = 1.0e-14
            end
            for p in (0.4, 0.1, 1.0e-3, 1.0e-10, 1.0e-100, 1.0e-250)
                @test equivsigma(log(p)) ≈ cquantile(Normal(), p) rtol = 1.0e-10
            end
            @test equivsigma(log(0.7)) == 0                 # Clamped.
            @test chi2logp(0.0, 3) == 0
            @test chi2sigma(0.0, 3) == 0
            @test chi2sigma(-1.0, 3) == 0
        end

        @testset "against PRESTO" begin
            g = sref["grid"]
            for (χ², dof, logp, σ) in
                zip(g["chi2"], g["dof"], g["chi2_logp"], g["chi2_sigma"])
                @test chi2logp(χ², dof) ≈ logp rtol = 1.0e-10
                @test chi2sigma(χ², dof) ≈ σ rtol = 1.0e-10
            end
            for (logp, σ) in zip(g["logp"], g["equivalent_gaussian_sigma"])
                @test equivsigma(logp) ≈ σ rtol = 1.0e-10 atol = 1.0e-12
            end
            @test dofcorr.(g["DOF_corr_dt_per_bin"]) ≈ g["DOF_corr"] rtol = 1.0e-14

            h = sref["htest"]
            H, m = htest(h["phases"])
            @test H ≈ h["h"] rtol = 1.0e-12
            @test m == h["m"]
            @test hprob(h["h"]) ≈ h["prob"]
        end

        @testset "prepfold's significance of PSR J1643-1224 ($mode)" for (
                mode, standard,
            ) in (
                ("drizzle", true), ("samples", false),
            )
            r = sref[mode]
            dt, f = ref["dt"], ref["f"]
            profs, _, parts = prepfold_like(xj, ref, standard)
            Y, s = combineprofs(eachrow(profs), parts)
            @test s.N == length(xj)
            @test s.n == ref["proflen"]
            @test Y ≈ vec(sum(profs; dims = 1))
            # See the prepfold test above: drizzled profiles differ by about 1e-11.
            rtol = standard ? 1.0e-10 : 1.0e-12
            @test dofeff(s.n, f, dt; standard) ≈ r["dofeff"] rtol = 1.0e-12
            @test redchi(s, f, dt; standard) ≈ r["redchi"] rtol = rtol
            fs = foldsigma(s, f, dt; standard)
            @test fs.redchi ≈ r["redchi"] rtol = rtol
            @test fs.dof ≈ r["dofeff"] rtol = 1.0e-12
            @test fs.logp ≈ r["logp"] rtol = rtol
            @test fs.sigma ≈ r["sigma"] rtol = rtol
            # What prepfold prints in the .bestprof.
            @test round(fs.redchi; digits = 3) == r["bestprof_redchi"]
            @test round(fs.sigma; digits = 1) == r["bestprof_sigma"]
            @test (fs.logp < -700 ? 0.0 : exp(fs.logp)) ≈ r["bestprof_prob"] rtol =
                1.0e-3
            # PRESTO's z2n is half of Z²ₙ.
            @test [znbinned(Y, s, n) for n in 1:8] ≈ 2 .* r["z2n"] rtol = rtol
            if standard
                # PRESTO's estimate is random too, from 2000 trials.
                @test offpulseredchi(
                    eachrow(profs), parts, f, dt; ntrials = 2000, rng = Xoshiro(0)
                ) ≈ r["offpulse_redchi"] rtol = 0.05
                @test foldsigma(s, f, dt; fixchi = 2.0).redchi ≈ fs.redchi / 2
            end
        end

        @testset "Gaussian Z²ₙ and the H-test on profiles" begin
            nbin, A = 64, 3.0
            Y = [A * cospi(2 * (i - 1) / nbin) + 10 for i in 1:nbin]
            @test znbinned(Y, 1; σ² = 1.0) ≈ A^2 * nbin / 2
            @test znbinned(Y, 5; σ² = 2.0) ≈ A^2 * nbin / 4
            H, m = htestbinned(Y; σ² = 1.0)
            @test m == 1
            @test H ≈ znbinned(Y, 1; σ² = 1.0)
            Y2 = Y .+ [cospi(6 * (i - 1) / nbin) for i in 1:nbin]
            H, m = htestbinned(Y2; σ² = 0.01)
            @test m == 3
            @test H ≈ znbinned(Y2, 3; σ² = 0.01) - 8
            @test htestbinned(zeros(8)) == (0.0, 1)
            @test htest(Float64[]) == (0.0, 1)
        end

        @testset "noise: χ² and Z²ₙ follow their null distributions" begin
            rng = Xoshiro(2)
            n, δt, ntrial = 32, 1.0e-3, 200
            mean(v) = sum(v) / length(v)
            for (binsamples, standard) in ((1.0, true), (4.0, true), (1.0, false))
                f = 1 / (binsamples * n * δt)
                χ², z1, z4 = Float64[], Float64[], Float64[]
                for _ in 1:ntrial
                    Y, s, _ = fold(
                        randn(rng, 10_000),
                        δt,
                        f,
                        n,
                        0.0,
                        rand(rng),
                        0.0,
                        0.0,
                        standard,
                    )
                    push!(χ², s.χᵣ² * (n - 1))
                    push!(z1, znbinned(Y, s, 1))
                    push!(z4, znbinned(Y, s, 4))
                end
                # The mean χ² is the effective number of degrees of freedom.
                @test mean(χ²) ≈ dofeff(n, f, δt; standard) rtol = 0.08
                # The lowest harmonics are unaffected by drizzling.
                @test mean(z1) ≈ 2 rtol = 0.2
                standard || @test mean(z4) ≈ 8 rtol = 0.1
            end
            # Uniform event phases.
            z = [zn(rand(rng, 1000), 3) for _ in 1:500]
            @test mean(z) ≈ 6 rtol = 0.1
            @test count(>(zndetlevel(3, 0.05)), z) / 500 ≈ 0.05 atol = 0.03
        end

        @testset "argument checks" begin
            @test_throws ArgumentError zn(rand(10), 0)
            @test_throws ArgumentError znbinned(ones(8), 1; σ² = 0.0)
            @test_throws ArgumentError znsearch(Float64[], 1, 1.0, 2.0)
            @test_throws ArgumentError znsearch(ones(5), 1, 1.0, 2.0)
            @test_throws ArgumentError combineprofs([ones(4)], FoldStatistics[])
            @test_throws ArgumentError combineprofs(
                [ones(4), ones(5)], [FoldStatistics(), FoldStatistics()]
            )
            @test_throws ArgumentError offpulseredchi(
                [ones(4)], FoldStatistics[], 1.0, 1.0e-3
            )
        end
    end

    @testset "Search" begin
        dt, f, nbin, npart = ref["dt"], ref["f"], ref["proflen"], ref["npart"]
        xj = Float64.(
            read!(joinpath(DATA, "J1643.dat"), Vector{Float32}(undef, npts))
        )
        Y, stats, = foldcube(
            xj, dt, f, nbin, 0.0, ref["phs"], ref["fd"], ref["fdd"]; nsub = npart
        )
        Ys = eachslice(Y[:, 1, :]; dims = 2)
        P, S = combineprofs(Ys, stats[1, :])

        @testset "combine with delays" begin
            @test combineprofs(Ys, stats[1, :]; delays = zeros(npart))[1] == P
            @test combineprofs(Ys, stats[1, :]; delays = fill(nbin, npart))[1] ≈ P
            # A delay rotates to the right, rounded to whole bins, as in combine_profs.
            for d in (1, 2.4, -3, 70)
                Q, = combineprofs(Ys, stats[1, :]; delays = fill(d, npart))
                @test Q == circshift(P, round(Int, d))
            end
            @test combineprofs(
                OffsetArray.(Ys, -1), stats[1, :]; delays = fill(1, npart)
            )[1] == OffsetArray(circshift(P, 1), -1)
            @test_throws ArgumentError combineprofs(
                Ys, stats[1, :]; delays = zeros(3)
            )
        end

        @testset "sub-integration times" begin
            m = npts ÷ npart
            @test subtimes(stats, dt) ≈ (0:(npart - 1)) .* m .* dt
        end

        @testset "J1643: finds prepfold's best period" begin
            g = searchgrid(stats; f₀ = f, δt = dt, nbin)
            # prepfold searches 257 periods and p-dots for these options.
            @test length(g.Δfs) == length(g.Δfds) == 4nbin + 1 == 257
            @test g.dms == [0.0]
            χ = ppdotsearch(Y, stats, g.Δfs, g.Δfds; f₀ = f, δt = dt)
            mid = 2nbin + 1
            @test χ[mid, mid] ≈ redchi(S, f, dt)
            # The same fold without -nosearch (see test/data/README.md) gives, in
            # its .bestprof, P_topo = 4.62139072066388 ms and
            # P'_topo = -2.13565985424e-13.
            i, j = Tuple(argmax(χ))
            @test 1.0e3 / (f + g.Δfs[i]) ≈ 4.62139072066388 rtol = 1.0e-13
            @test -(ref["fd"] + g.Δfds[j]) / f^2 ≈ -2.13565985424e-13 rtol = 1.0e-10
        end

        rng = Xoshiro(5)
        pulse(ϕ) = exp(-0.5 * ((mod(ϕ, 1) - 0.5) / 0.02)^2)

        @testset "recovers a frequency and derivative offset" begin
            local f
            δt, f, n, ns = 1.0e-3, 7.3, 32, 2^16
            T = ns * δt
            # Drifts of 16 trial steps each, well within the grid.
            δf, δfd = 0.5 / T, 1 / T^2
            z =
                [
                10pulse(f * t + δfd * t^2 / 2) for
                    t in ((0:(ns - 1)) .+ 0.5) .* δt
            ] .+ randn(rng, ns)
            Y, s, = foldcube(z, δt, f - δf, n; nsub = 32)
            g = searchgrid(s; f₀ = f - δf, δt, nbin = n, pstep = 1, pdstep = 1)
            χ = ppdotsearch(Y, s, g.Δfs, g.Δfds; f₀ = f - δf, δt)
            i, j = Tuple(argmax(χ))
            @test g.Δfs[i] ≈ δf atol = 2.01step(g.Δfs)
            @test g.Δfds[j] ≈ δfd atol = 2.01step(g.Δfds)
        end

        @testset "recovers the DM" begin
            local f
            freqs, dm, f, δt, n, ns = range(1400.0, 1200.0; length = 16),
                30.0, 7.3, 1.0e-3, 32,
                2^15
            d = dmdelays(16, dm, freqs, nothing)
            D = [
                10pulse(f * ((k - 0.5) * δt - dc)) + randn(rng) for
                    dc in d, k in 1:ns
            ]
            Y, s, = foldcube(D, δt, f, n; nsub = 8)
            g = searchgrid(s; f₀ = f, δt, nbin = n, freqs, ndmfact = 1, dmstep = 1)
            @test first(g.dms) == 0 && length(g.dms) == 2n + 1
            χ = dmsearch(Y, s, g.dms; f₀ = f, δt, freqs)
            @test χ[1] ≈ redchi(
                last(combineprofs(vec(eachslice(Y; dims = (2, 3))), vec(s))), f, δt
            )
            # One bin of delay across the band is this much DM.
            bin = 1 / (f * n) / (EpochFolding.KDM * (1 / 1200^2 - 1 / 1400^2))
            @test abs(g.dms[argmax(χ)] - dm) ≤ bin / 2 + step(g.dms)
            # Folded at the true DM, the channels are aligned already.
            Yd, sd, = foldcube(D, δt, f, n; nsub = 8, dm, freqs)
            P, = dedisperse(Yd, sd, dm; f₀ = f, foldeddm = dm, freqs)
            @test P ≈ dropdims(sum(Yd; dims = 2); dims = 2)
            χd = dmsearch(Yd, sd, [0.0, dm]; f₀ = f, δt, dm, freqs)
            @test χd[2] > χd[1]
            @test ppdotsearch(Yd, sd, [0.0], [0.0]; f₀ = f, δt, dm, freqs)[1] ≈ χd[2]
        end
    end

    @testset "Aqua" begin
        Aqua.test_all(EpochFolding)
    end
end

# The plotting extension. These are top-level, so that loading CairoMakie takes
# effect before the plots are drawn.
@testset "foldplot needs Makie" begin
    @test !hasmethod(foldplot, Tuple{Array{Float64, 3}})
    @test occursin(
        "using CairoMakie",
        sprint(showerror, MethodError(foldplot, (zeros(4, 1, 1),))),
    )
    @test occursin(
        "using CairoMakie",
        sprint(showerror, MethodError(foldplot!, (1, zeros(4, 1, 1)))),
    )
end

using CairoMakie

@testset "Plotting" begin
    @test !isnothing(Base.get_extension(EpochFolding, :EpochFoldingMakieExt))
    ref = TOML.parsefile(joinpath(DATA, "J1643_reference.toml"))
    npts = ref["npart"] * ref["pts_per_part"]
    x = Float64.(read!(joinpath(DATA, "J1643.dat"), Vector{Float32}(undef, npts)))
    dt, f = ref["dt"], ref["f"]
    Y, stats, = foldcube(
        x,
        dt,
        f,
        ref["proflen"],
        0.0,
        ref["phs"],
        ref["fd"],
        ref["fdd"];
        nsub = ref["npart"],
    )
    dir = mktempdir()

    axes_of(fig) = filter(c -> c isa Axis, fig.content)

    fig = foldplot(Y, stats; f₀ = f, δt = dt, fd = ref["fd"], title = "PSR J1643-1224")
    @test fig isa Figure
    @test length(axes_of(fig)) == 6      # profile, sub-ints, cumulative χ², P, Ṗ, P–Ṗ
    file = joinpath(dir, "j1643.png")
    save(file, fig)
    @test filesize(file) > 0

    @test length(axes_of(foldplot(Y, stats; f₀ = f, δt = dt, search = false))) == 3

    # A dynamic spectrum: channels and DM panels too.
    freqs = range(400.0, 300.0; length = 4)
    D = randn(Xoshiro(6), 4, 20_000)
    Yd, sd, = foldcube(D, 1.0e-3, 1.7, 32; nsub = 5, dm = 10.0, freqs)
    @test length(axes_of(foldplot(Yd, sd; f₀ = 1.7, δt = 1.0e-3, dm = 10.0, freqs))) == 8

    # No statistics (TLSM): profile panels only.
    Yt, = tlsmfoldcube(D, 1.0e-3, 1.7, 32; nsub = 5)
    @test length(axes_of(foldplot(Yt; f₀ = 1.7, δt = 1.0e-3))) == 3

    # Into part of a larger figure.
    big = Figure(size = (2000, 900))
    gl = foldplot!(big[1, 2], Y, stats; f₀ = f, δt = dt, search = false)
    @test gl isa GridLayout
    save(joinpath(dir, "big.png"), big)

    @test_throws ArgumentError foldplot(Yd, sd[:, 1:2]; f₀ = 1.7, δt = 1.0e-3)
    @test_throws ArgumentError foldplot(Yd, sd; f₀ = 1.7, δt = 1.0e-3, freqs = freqs[1:3])
end

include("timedomain.jl")
