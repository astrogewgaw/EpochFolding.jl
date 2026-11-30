using EpochFolding
using EpochFolding: FoldState, FoldStatistics, fold, fold!
using EpochFolding: TLSMState, reset!, tlsm!, tlsmfold, tlsmprofile
using OffsetArrays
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
in double precision.
"""
function prepfold_like(x, ref, standard)
    dt, npart, nbin, blocklen = ref["dt"], ref["npart"], ref["proflen"], ref["blocklen"]
    reads_per_part = ref["pts_per_part"] ÷ blocklen
    proftime = blocklen * dt
    state = FoldState(zeros(nbin))
    profs = zeros(npart, nbin)
    stats = zeros(npart, 7)
    for ii ∈ 0:npart-1
        Y = zeros(nbin)
        state.stats = FoldStatistics()
        parttime = ii * reads_per_part * proftime
        for jj ∈ 0:reads_per_part-1
            lo = (ii * reads_per_part + jj) * blocklen
            block = view(x, lo+1:lo+blocklen)
            fold!(Y, state, block, dt, ref["f"], parttime + jj * proftime,
                  ref["phs"], ref["fd"], ref["fdd"], standard)
        end
        profs[ii+1, :] = Y
        stats[ii+1, :] = statsvec(state.stats)
    end
    profs, stats
end

reldiff(a, b) = maximum(abs.(a .- b)) / maximum(abs.(b))

# PulsarX computes in Float32 and stores Int16 profiles: one quantisation step is
# 1/32767 ≈ 3e-5 of the peak. Its TRLSM and PRESTO-style profiles differ by ~6e-2.
const PULSARX_RTOL = 1e-4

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
    for k ∈ 0:nsub-1
        state = TLSMState(nbin)
        for j ∈ 0:nblock-1
            lo = (k * nblock + j) * ndump
            blk = Float32.(view(x, lo+1:lo+ndump))
            m, v = 0.0, vprev
            for y ∈ blk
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
        for i ∈ 0:nbin-1
            boxsum += p[mod(i + h, nbin)+1] - p[i+1]
            if boxsum < lowest
                lowest, istart = boxsum, i + 1
            end
        end
        μ = sum(p[mod(i, nbin)+1] for i ∈ istart:istart+h-1) / h
        σ = sqrt(nblock * (ndump ÷ nbin) * (dt * nbin * f0)^2)
        profs[k+1, :] = (p .- μ) ./ σ
    end
    profs
end

@testset "EpochFolding.jl" begin
    ref = TOML.parsefile(joinpath(DATA, "J1643_reference.toml"))
    npts = ref["npart"] * ref["pts_per_part"]
    x = Float64.(read!(joinpath(DATA, "J1643.dat"), Vector{Float32}(undef, npts)))

    @testset "matches prepfold on PSR J1643-1224 ($mode)" for (mode, standard) ∈
            (("drizzle", true), ("samples", false))
        refprofs = permutedims(reduce(hcat, ref[mode]["profs"]))
        refstats = permutedims(reduce(hcat, ref[mode]["stats"]))
        profs, stats = prepfold_like(x, ref, standard)
        @test size(profs) == size(refprofs)
        # PRESTO rounds each sample time to double precision (≈ 1e-12 turns here),
        # while this package computes it in Double64. In drizzle mode, that moves
        # slivers of a sample between neighbouring bins, so the per-part profiles
        # differ by about 1e-11 (relative). Delta-mode profiles are identical.
        @test reldiff(profs, refprofs) < (standard ? 1e-10 : 1e-15)
        @test reldiff(sum(profs; dims=1), sum(refprofs; dims=1)) < 1e-12
        @testset "stats: $name" for (k, name) ∈ enumerate(("numdata", "data_avg", "data_var",
                                                           "numprof", "prof_avg", "prof_var", "redchi"))
            @test stats[:, k] ≈ refstats[:, k] rtol = 1e-9
        end
    end

    @testset "matches PulsarX on PSR J1643-1224 ($mode)" for (mode, render) ∈
            (("render", true), ("presto", false))
        pref = TOML.parsefile(joinpath(DATA, "J1643_pulsarx_reference.toml"))
        pref["dt"] = ref["dt"]
        refprofs = permutedims(reduce(hcat, pref[mode]["profs"]))
        profs = pulsarx_like(x, pref, render)
        @test size(profs) == size(refprofs) == (pref["nsubint"], pref["nbin"])
        @test reldiff(profs, refprofs) < PULSARX_RTOL
    end

    @testset "folding in pieces matches a single call ($mode)" for (mode, standard) ∈
            (("drizzle", true), ("samples", false))
        dt, f = ref["dt"], ref["f"]
        Y1, s1, ϕ1 = fold(x, dt, f, 64, 0.0, 0.25, ref["fd"], 0.0, standard)
        Y = zeros(64)
        state = FoldState(Y)
        bounds = [0, 1, 2, 2, 1000, 77777, 200000, length(x)]  # incl. 1-sample and empty pieces
        local s, ϕ
        for (lo, hi) ∈ zip(bounds[1:end-1], bounds[2:end])
            s, ϕ = fold!(Y, state, view(x, lo+1:hi), dt, f, lo * dt, 0.25, ref["fd"], 0.0, standard)
        end
        @test reldiff(Y, Y1) < 1e-12
        @test s.N == s1.N == length(x)
        @test s.μ ≈ s1.μ rtol = 1e-12
        @test s.σ² ≈ s1.σ² rtol = 1e-12
        @test s.χᵣ² ≈ s1.χᵣ² rtol = 1e-9
        @test isfinite(s.σ²)
        @test ϕ ≈ ϕ1 atol = 1e-9
    end

    @testset "array types and indexing" begin
        x = randn(5000)
        for standard ∈ (true, false)
            Y, s, ϕ = fold(x, 1e-3, 7.3, 32, 0.2, 0.3, 1e-3, 0.0, standard)

            Yo = OffsetVector(zeros(32), -5)
            so, ϕo = fold!(Yo, OffsetVector(x, 100), 1e-3, 7.3, 0.2, 0.3, 1e-3, 0.0, standard)
            @test parent(Yo) == Y
            @test so.χᵣ² == s.χᵣ²
            @test ϕo == ϕ

            Y32 = zeros(Float32, 32)
            fold!(Y32, x, 1e-3, 7.3, 0.2, 0.3, 1e-3, 0.0, standard)
            @test Y32 ≈ Y rtol = 1e-5
        end
        @test_throws MethodError fold!(zeros(Int, 32), x, 1e-3, 7.3)
        @test_throws ArgumentError fold!(zeros(16), FoldState(zeros(32)), x, 1e-3, 7.3)
    end

    @testset "TLSM folding" begin
        n, δt, ϕ₀ = 32, 1e-4, 0.1
        z = randn(100_000)

        @testset "Wᵀx is the drizzled fold, scaled by the bins per sample" begin
            f = 237.3                                   # 0.76 bins per sample
            st = TLSMState(n)
            tlsm!(st, z, δt, f, 0.0, ϕ₀)
            Y = zeros(n)
            fs = FoldState(Y)
            fold!(Y, fs, z, δt, f, 0.0, ϕ₀)
            @test reldiff(st.b, f * δt * n .* (Y .+ fs.Ybuf)) < 1e-12
            @test st.N == length(z)
            @test st.nrot ≈ f * δt * length(z) rtol = 1e-10
            @test sum(st.A) ≈ sum(abs2, f * δt * n) * length(z) rtol = 1e-3
            @test st.A ≈ st.A'
            # Strong regularisation gives back Wᵀx.
            @test reldiff(tlsmprofile(st; λ=1e9), st.b) < 1e-8
        end

        @testset "recovers a noise-free profile as λ → 0" begin
            f = 741.0                                   # 2.37 bins per sample
            c = [exp(-((k - 10) / 1.5)^2) for k ∈ 0:n-1]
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
            @test maximum(abs.(tlsmprofile(st; λ=1e-8) ./ κ .- c)) < 1e-7
            # The default λ = 1 is biased, but sharper than the drizzled fold.
            Yd, = fold(xs, δt, f, n, 0.0, ϕ₀)
            @test maximum(tlsmprofile(st)) / κ > maximum(Yd) / sum(Yd) * sum(c)
        end

        @testset "folding in pieces matches a single call" begin
            f, fd = 337.1, -1e-3
            Y1, ϕ1 = tlsmfold(z, δt, f, n, 0.5, ϕ₀, fd)
            st = TLSMState(n)
            bounds = [0, 1, 1, 999, 54321, length(z)]
            local ϕ
            for (lo, hi) ∈ zip(bounds[1:end-1], bounds[2:end])
                ϕ = tlsm!(st, view(z, lo+1:hi), δt, f, 0.5 + lo * δt, ϕ₀, fd)
            end
            @test reldiff(tlsmprofile(st), Y1) < 1e-10  # Float64 piece start times, see BUGS.md #1
            @test ϕ ≈ ϕ1 atol = 1e-9
            reset!(st)
            @test iszero(st.A) && iszero(st.b) && st.nrot == 0 && st.N == 0
        end

        @testset "negative frequency, wide samples and indices" begin
            # Folding at -f reverses the phases, so the profile comes out reversed.
            Yp, = tlsmfold(z, δt, 337.1, n)
            Ym, = tlsmfold(z, δt, -337.1, n)
            # Bin k (phases k/n to (k+1)/n) maps to -(k+1)/n to -k/n, which is bin n-1-k.
            @test reldiff(Ym, reverse(Yp)) < 1e-9
            # Samples longer than a turn are allowed (PulsarX refuses them).
            Yw, = tlsmfold(z[1:1000], 1e-2, 150.0, 8)
            @test all(isfinite, Yw)
            # Offset profiles and inputs, and Float32 data.
            so = TLSMState(OffsetVector(zeros(n), -3))
            tlsm!(so, OffsetVector(z, 100), δt, 337.1)
            Yo = tlsmprofile(so)
            @test axes(Yo) == axes(so.b)
            @test parent(Yo) == Yp
            Y32, = tlsmfold(Float32.(z), δt, 337.1, n)
            @test Y32 ≈ Yp rtol = 1e-5
        end

        @test_throws ArgumentError tlsmprofile(TLSMState(n))
        @test_throws ArgumentError tlsmprofile(TLSMState(n); λ=0.0)
    end

    @testset "negative phase in delta mode" begin
        # A large negative fd makes the frequency, and so the phase, negative.
        x = randn(10_000)
        Y, s, ϕ = fold(x, 1e-3, 1.0, 32, 0.0, 0.0, -50.0, 0.0, false)
        @test sum(Y) ≈ sum(x)
        @test 0 ≤ ϕ < 1
    end
end
