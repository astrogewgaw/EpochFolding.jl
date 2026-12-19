# Fold a real observation of PSR J1643-1224 and plot it with `foldplot`. This
# makes the example image in the README (assets/example.png).
#
# Run it from the root of the repository with:
#
#     julia --project=examples examples/foldplot.jl
#
# The data is GBT_Lband_PSR.fil (25 MB), the sample observation of Scott
# Ransom's PRESTO search tutorial: 38 s of the Green Bank Telescope at L band,
# 96 channels of 1 MHz, 72 µs samples, 4 bits per sample. It is downloaded to
# examples/data/ on the first run and checked against its SHA-256.

using EpochFolding
using CairoMakie
using Downloads: download
using SHA: sha256

const E = EpochFolding

const URL = "https://www.cv.nrao.edu/~sransom/GBT_Lband_PSR.fil"
const SHA256 = "0ef6a018fc717bb21af368360a4c90f8e90cf9cc08705b728836c150047205e8"
const FILE = joinpath(@__DIR__, "data", "GBT_Lband_PSR.fil")
const OUT = joinpath(@__DIR__, "..", "assets", "example.png")

function fetch()
    if !isfile(FILE)
        mkpath(dirname(FILE))
        @info "Downloading $URL"
        download(URL, FILE)
    end
    bytes2hex(open(sha256, FILE)) == SHA256 ||
        error("$FILE does not have the expected SHA-256")
    return FILE
end

"""
Read a SIGPROC filterbank file with 4-bit samples. Returns the header (a
`Dict`) and the data as an `nchan × nsamp` matrix in file order, with channel
`k` (from 0) at `fch1 + k foff` MHz.
"""
function readfil(path)
    return open(path) do io
        str() = String(read(io, read(io, Int32)))
        str() == "HEADER_START" || error("not a SIGPROC filterbank file")
        ints = (
            "telescope_id",
            "machine_id",
            "data_type",
            "nchans",
            "nbits",
            "nifs",
            "nbeams",
            "ibeam",
            "barycentric",
            "pulsarcentric",
            "nsamples",
        )
        doubles = (
            "fch1",
            "foff",
            "tsamp",
            "tstart",
            "src_raj",
            "src_dej",
            "az_start",
            "za_start",
            "refdm",
            "period",
        )
        header = Dict{String, Any}()
        while (key = str()) != "HEADER_END"
            header[key] = if key ∈ ints
                read(io, Int32)
            elseif key ∈ doubles
                read(io, Float64)
            elseif key ∈ ("source_name", "rawdatafile")
                str()
            else
                error("unknown header keyword $key")
            end
        end
        nchan, nbits = header["nchans"], header["nbits"]
        nbits == 4 || error("this reader only handles 4-bit data, not $nbits-bit")
        raw = read(io)
        nsamp = length(raw) * 2 ÷ nchan
        X = Matrix{Float32}(undef, nchan, nsamp)
        # Two samples per byte: the low nibble is the first channel.
        for (i, b) in enumerate(view(raw, 1:(nsamp * nchan ÷ 2)))
            X[2i - 1] = b & 0x0f
            X[2i] = b >> 4
        end
        return header, X
    end
end

header, X = readfil(fetch())
nchan, nsamp = size(X)
δt = header["tsamp"]
freqs = header["fch1"] .+ (0:(nchan - 1)) .* header["foff"]
# Remove each channel's mean, so the bandpass does not dominate the profiles.
X .-= sum(X; dims = 2) ./ nsamp

# The period and DM from the PRESTO tutorial; nbin and nsub as in prepfold.
P₀, dm, nbin, nsub = 4.62132e-3, 62.0, 64, 64

# Fold once, search the cube in DM, period and period derivative as prepfold
# does, then fold again at the best trial.
Y, stats, = E.foldcube(X, δt, 1 / P₀, nbin; nsub, dm, freqs)
g = E.searchgrid(stats; f₀ = 1 / P₀, δt, nbin, dm, freqs)
bestdm = g.dms[argmax(E.dmsearch(Y, stats, g.dms; f₀ = 1 / P₀, δt, dm, freqs))]
χ = E.ppdotsearch(Y, stats, g.Δfs, g.Δfds; f₀ = 1 / P₀, δt, dm, freqs, atdm = bestdm)
i, j = Tuple(argmax(χ))
f₀, fd, dm = 1 / P₀ + g.Δfs[i], g.Δfds[j], bestdm
@info "Best trial" P_ms = 1.0e3 / f₀ fd dm
Y, stats, = E.foldcube(X, δt, f₀, nbin, 0.0, 0.0, fd; nsub, dm, freqs)

fig = E.foldplot(
    Y,
    stats;
    f₀,
    δt,
    fd,
    dm,
    freqs,
    title = "PSR J1643−1224, GBT L band (PRESTO tutorial data)",
)
save(OUT, fig)
@info "Saved $OUT"
