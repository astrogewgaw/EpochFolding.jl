using EpochFolding
using EpochFolding: FoldState, FoldStatistics, fold, fold!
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

    @testset "negative phase in delta mode" begin
        # A large negative fd makes the frequency, and so the phase, negative.
        x = randn(10_000)
        Y, s, ϕ = fold(x, 1e-3, 1.0, 32, 0.0, 0.0, -50.0, 0.0, false)
        @test sum(Y) ≈ sum(x)
        @test 0 ≤ ϕ < 1
    end
end
