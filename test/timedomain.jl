# Explicit imports: CairoMakie, loaded above, also exports `TimeSeries` and `timeseries`.
using TimeDomainRadioData:
    DynamicSpectrum,
    FoldEphemeris,
    FoldedCube,
    ObservationInfo,
    PulseProfile,
    TimeSeries,
    dm,
    ephemeris,
    freqs,
    reffreq,
    sampletime,
    source,
    times

@testset "TimeDomainRadioData" begin
    ref = TOML.parsefile(joinpath(DATA, "J1643_reference.toml"))
    npts = ref["npart"] * ref["pts_per_part"]
    dt, f, nbin = ref["dt"], ref["f"], ref["proflen"]
    phs, fd, fdd = ref["phs"], ref["fd"], ref["fdd"]
    x = Float64.(read!(joinpath(DATA, "J1643.dat"), Vector{Float32}(undef, npts)))
    epoch = 58000.25
    eph = FoldEphemeris(f, fd, fdd, epoch)
    ts = TimeSeries(
        x;
        tsamp = dt,
        tstart = epoch,
        dm = 62.4,
        fref = 1500.0,
        info = ObservationInfo(source = "J1643-1224"),
    )

    @testset "fold" begin
        for standard in (true, false)
            p, s, ϕ = fold(ts, eph; n = nbin, ϕ₀ = phs, standard)
            Y, s′, ϕ′ = fold(x, dt, f, nbin, 0.0, phs, fd, fdd, standard)
            @test p isa PulseProfile && parent(p) == Y
            @test statsvec(s) == statsvec(s′) && ϕ == ϕ′
            @test (ephemeris(p), dm(p), reffreq(p), sampletime(p), source(p)) ==
                (eph, 62.4, 1500.0, dt, "J1643-1224")
        end
        # A spin model at the start of the data.
        p, = fold(ts, f; n = nbin, fd, fdd, ϕ₀ = phs)
        @test parent(p) == fold(x, dt, f, nbin, 0.0, phs, fd, fdd)[1]
        @test ephemeris(p).epoch == epoch
        # Data starting 10 s after the epoch: the phase model is evaluated at the
        # start time's offset from the epoch, which a Float64 MJD gives to within
        # about a microsecond.
        late = TimeSeries(x; tsamp = dt, tstart = epoch + 10 / 86400)
        t = EpochFolding.t₀(late, eph)
        @test t ≈ 10 atol = 2.0e-6
        @test parent(fold(late, eph; n = nbin, ϕ₀ = phs)[1]) ==
            fold(x, dt, f, nbin, t, phs, fd, fdd)[1]

        q, ϕ = tlsmfold(ts, eph; n = nbin, ϕ₀ = phs, λ = 0.5)
        Yt, ϕt = tlsmfold(x, dt, f, nbin, 0.0, phs, fd, fdd; λ = 0.5)
        @test q isa PulseProfile && parent(q) == Yt && ϕ == ϕt
    end

    # A small dynamic spectrum: noise in four channels, highest first.
    Z = randn(Xoshiro(11), 4, 40_000)
    fs = [1500.0, 1450.0, 1400.0, 1350.0]
    δt, f₀, n = 1.0e-4, 237.3, 32
    spec = DynamicSpectrum(
        Z;
        fch1 = 1500,
        foff = -50,
        tsamp = δt,
        tstart = epoch,
        info = ObservationInfo(source = "SIM"),
    )
    e = FoldEphemeris(f₀, 1.0e-3, 0.0, epoch)

    @testset "foldcube" begin
        cube, stats, ϕ = foldcube(spec, e; n, nsub = 5, dm = 30.0)
        Y, s, ϕ′ = foldcube(
            Z,
            δt,
            f₀,
            n,
            0.0,
            0.0,
            1.0e-3,
            0.0;
            nsub = 5,
            dm = 30.0,
            freqs = fs,
            fref = 1500.0,
        )
        @test cube isa FoldedCube && parent(cube) == Y
        @test statsvec.(stats) == statsvec.(s) && ϕ == ϕ′
        @test freqs(cube) == fs
        @test times(cube) == subtimes(stats, δt)
        @test (
            dm(cube), reffreq(cube), sampletime(cube), ephemeris(cube), source(cube),
        ) == (30.0, 1500.0, δt, e, "SIM")
        # Folded without a DM, the cube keeps the spectrum's (unrecorded) reference.
        c0, = foldcube(spec, e; n)
        @test dm(c0) == 0 && isnan(reffreq(c0))

        tc, ϕt = tlsmfoldcube(spec, e; n, nsub = 5, dm = 30.0)
        Yt, ϕt′ = tlsmfoldcube(
            Z,
            δt,
            f₀,
            n,
            0.0,
            0.0,
            1.0e-3,
            0.0;
            nsub = 5,
            dm = 30.0,
            freqs = fs,
            fref = 1500.0,
        )
        @test parent(tc) == Yt && ϕt == ϕt′
        @test times(tc) == times(cube) && reffreq(tc) == 1500.0

        # Already dedispersed relative to another frequency: a further DM would mix them.
        other = DynamicSpectrum(
            Z; fch1 = 1500, foff = -50, tsamp = δt, dm = 10, fref = 1400
        )
        @test_throws ArgumentError foldcube(other, e; n, dm = 5.0)
        @test dm(foldcube(other, e; n, dm = 5.0, fref = 1400)[1]) == 15
    end

    @testset "searches on a cube" begin
        cube, stats, = foldcube(spec, e; n, nsub = 5, dm = 30.0)
        Y = parent(cube)
        kw = (; f₀, freqs = fs, fref = 1500.0)

        d, S = dedisperse(cube, stats, 40.0)
        P, S′ = dedisperse(Y, stats, 40.0; f₀, foldeddm = 30.0, freqs = fs, fref = 1500.0)
        @test d isa FoldedCube && size(d) == (n, 1, 5) && parent(d)[:, 1, :] == P
        @test statsvec.(S) == statsvec.(S′)
        @test (dm(d), freqs(d), reffreq(d), times(d)) ==
            (40.0, [1500.0], 1500.0, times(cube))

        trials = 20.0:2.0:40.0
        @test dmsearch(cube, stats, trials) ==
            dmsearch(Y, stats, trials; δt, dm = 30.0, kw...)
        g = searchgrid(cube, stats)
        @test g == searchgrid(stats; f₀, δt, nbin = n, dm = 30.0, freqs = fs)
        @test ppdotsearch(cube, stats, g.Δfs[1:5], g.Δfds[1:5]) ==
            ppdotsearch(Y, stats, g.Δfs[1:5], g.Δfds[1:5]; δt, dm = 30.0, kw...)

        # A cube that does not record its sampling time needs it passed.
        bare = FoldedCube(Y; freqs = fs, subtimes = times(cube), ephemeris = e, dm = 30.0)
        @test_throws ArgumentError dmsearch(bare, stats, trials)
        @test dmsearch(bare, stats, trials; δt) ==
            dmsearch(Y, stats, trials; δt, dm = 30.0, f₀, freqs = fs)
    end
end
