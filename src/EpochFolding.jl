module EpochFolding

mutable struct FoldStatistics
    N::Int64
    n::Int64
    μ::Float64
    σ²::Float64
    μₚ::Float64
    σₚ²::Float64
    χᵣ²::Float64
end

FoldStatistics() = FoldStatistics(0, 0, 0.0, 0.0, 0.0, 0.0, 0.0)

function isone(x)
    abs((x) - 1.0) < 1e-12
end

"""
    sprinkle(Y, Ybuf, N, ϕlow, Δϕ, x, ϕadded)

Adds a data sample of size x and phase duration Δϕ to the buffer
Ybuf of length N. The starting phase is ϕlow, and the running
total of the amount added to the buffer is in ϕadded (which ranges
from 0 to 1). It should be set to 0.0 the first time this routine
is called.

This routine uses the "standard" PRESTO method of "drizzling"
finite duration samples into as many profile bins as it would
cover in time. This introduces some amount of correlation between
the profile bins.  If that is not desirable, try using the delta()
routine instead, which assumes delta function samples.
"""
function sprinkle(Y, Ybuf, N, ϕlow, Δϕ, x, ϕadded)
    Δξ = 1 / N
    valperϕ = x / Δϕ

    # NOTE: The buffer is always synced in phase with the profile.
    # We dump and clear it when one full wrap of datas has been
    # included.
    ξcurr = ϕlow * N
    while (Δϕ > 1e-12)                      # That is, Δϕ ≈ 0.
        ξᵢ = floor(Int, ξcurr + 1e-12)      # The integer bin number.
        δϕ = ((ξᵢ + 1.0) - ξcurr) * Δξ      # The amount of phase we get in current bin.
        ξᵢ = mod(ξᵢ, N)                     # Make sure ξᵢ is not out of bounds. Can happen due to defn.
        if (δϕ > Δϕ) δϕ = Δϕ end            # All of the sample can go in the current bin.
        ϕleft = 1 - ϕadded                  # How much phase is left to fill the buffer.
        # Will we need to dump the buffer?
        fracδϕ = (ϕleft > δϕ) ? δϕ : ϕleft
        Ybuf[ξᵢ+1] += fracδϕ * valperϕ
        ϕadded += fracδϕ
        # If we need to dump the buffer...
        if isone(ϕadded)
            for j ∈ eachindex(Y) Y[j] += Ybuf[j] end  # Dump the buffer into the profile array.
            for j ∈ eachindex(Ybuf) Ybuf[j] = 0.0 end # Reset the buffer with zeroes.
            fracδϕ = δϕ - ϕleft                       # Get the rest of δϕ...
            Ybuf[ξᵢ+1] += fracδϕ * valperϕ            # ...and add the rest of the it to the new buffer.
            ϕadded = fracδϕ                           # Then, correct for the phase added.
        end
        Δϕ -= δϕ
        ξcurr += δϕ * N
    end
    ϕadded
end

"""
    delta(Y, Ybuf, N, ϕlow, Δϕ, x)

Adds a data sample of size x and phase duration Δϕ to the buffer
Ybuf of length N. The starting phase is ϕlow.

This routine assumes that the sample is a delta function and so
will put it at phase ϕlow + 0.5 * Δϕ. The buffer is used to keep
track of how many samples have been placed in each bin.  This is
how most other codes fold data.
"""
function delta(Y, Ybuf, N, ϕlow, Δϕ, x)
    # The integer bin number. The mod is necessary due to the 1e-12 factor.
    ξ = (Int(floor((ϕlow + 0.5 * Δϕ) * N + 1e-12)) % N) + 1
    Ybuf[ξ] += 1.0
    Y[ξ] += x
end

function fold!(
    Y,
    X,
    δt,
    f₀,
    t₀=0.0,
    ϕ₀=0.0,
    fd=0.0,
    fdd=0.0,
    standard=true,
)
    n = size(Y, 1)

    stats = FoldStatistics()
    Ybuf = zeros(eltype(Y), n)

    ϕnext = 0.0
    ϕadded = 0.0

    fd /= 2.0
    fdd /= 6.0
    stats.n = n
    stats.σ² *= (stats.N - 1.0)

    ϕ = t₀ * (t₀ * (t₀ * fdd + fd) + f₀) + ϕ₀
    ϕlow = (ϕ < 0.0) ? 1.0 + modf(ϕ)[1] : modf(ϕ)[1]
    for i ∈ eachindex(X)
        tnext = t₀ + i * δt
        ϕnext = tnext * (tnext * (tnext * fdd + fd) + f₀) + ϕ₀
        Δϕ = ϕnext - ϕ
        if standard
            ϕadded = sprinkle(Y, Ybuf, n, ϕlow, Δϕ, X[i], ϕadded)
        else
            delta(Y, Ybuf, n, ϕlow, Δϕ, X[i])
        end
        ϕhigh = ϕlow + Δϕ
        ϕlow = modf(ϕhigh)[1]
        ϕ = ϕnext

        stats.N += 1.0
        σ = X[i] - stats.μ
        stats.μ += σ / stats.N
        stats.σ² += σ * (X[i] - stats.μ)
    end
    for i ∈ eachindex(Y)
        stats.μₚ += Y[i]
    end
    stats.μₚ /= n

    stats.χᵣ² = 0.0
    for i ∈ eachindex(Y)
        stats.χᵣ² += (Y[i] - stats.μₚ)^2
    end
    stats.σ² /= (stats.N - 1.0)
    stats.σₚ² = stats.σ² * stats.N * (1 / n)
    stats.χᵣ² /= (stats.σₚ² * (n - 1))
    ϕnext = (ϕnext < 0.0) ? 1.0 + modf(ϕnext)[1] : modf(ϕnext)[1]
    stats, ϕnext
end

function fold(
    X,
    δt,
    f₀,
    n=64,
    t₀=0.0,
    ϕ₀=0.0,
    fd=0.0,
    fdd=0.0,
    standard=true,
)
    Y = zeros(Float64, n)
    stats, ϕnext = fold!(Y, X, δt, f₀, t₀, ϕ₀, fd, fdd, standard)
    Y, stats, ϕnext
end

end
