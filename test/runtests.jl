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
