module EpochFolding

using DoubleFloats: Double64
using TimeDomainRadioData: DynamicSpectrum, FoldEphemeris, FoldedCube, PulseProfile, TimeDomainRadioData, TimeSeries

# Folding.
export FoldState, FoldStatistics, fold, fold!
export TLSMState, tlsm!, tlsmfold, tlsmprofile, tlsmreset!
export dmdelays, foldcube, foldcube!, tlsmfoldcube

# Statistics.
export chi2logp, chi2sigma, equivsigma, psigma
export logmultitrialp, logsingletrialp, multitrialp, singletrialp
export hprob, htest, htestbinned, zn, znbinned, zndetlevel, znlogprob, znprob, znsearch
export combineprofs, dofcorr, dofeff, foldsigma, offpulseredchi, redchi

# Searches and plotting.
export dedisperse, dmsearch, ppdotsearch, searchgrid, subtimes
export foldplot, foldplot!

include("fold.jl")
include("tlsm.jl")
include("cube.jl")
include("stats.jl")
include("search.jl")
include("plot.jl")
include("timedomain.jl")

end
