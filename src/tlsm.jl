"""
    TLSMState(n)
    TLSMState(Y)

The normal equations that [`tlsm!`](@ref) accumulates for an `n`-bin profile
(or for a profile with the same indices as `Y`):

- `A = WᵀW`, an `n × n` matrix,
- `b = Wᵀx`, with the same indices as the profile,
- `nrot`, the number of turns the data covers (`Σ|Δϕ|`),
- `N`, the number of samples.

`Wᵢₖ` is the overlap, in bins, between sample `i` and bin `k`. Call
[`tlsmprofile`](@ref) to solve for the profile, and [`tlsmreset!`](@ref) to start
the next sub-integration. These are `mxWTW` and `vWTd_T` in PulsarX's
`ArchiveLite::runTRLSM`.
"""
mutable struct TLSMState{B <: AbstractVector{Float64}}
    A::Matrix{Float64}
    b::B
    nrot::Float64
    N::Int64
end

TLSMState(n::Integer) = TLSMState(zeros(n, n), zeros(n), 0.0, 0)
function TLSMState(Y::AbstractVector)
    return TLSMState(zeros(length(Y), length(Y)), fill!(similar(Y, Float64), 0.0), 0.0, 0)
end

"""
    tlsmreset!(state::TLSMState)

Zero the accumulated normal equations, ready for the next sub-integration.
"""
function tlsmreset!(state::TLSMState)
    fill!(state.A, 0.0)
    fill!(state.b, 0.0)
    state.nrot = 0.0
    state.N = 0
    return state
end

"""
    tlsmsample!(A, b, n, ϕlow, Δϕ, x)

Add a sample of value `x` to the normal equations. The sample sweeps the phases
from `ϕlow` to `ϕlow + Δϕ`. The sample's row of `W` holds the overlap, in bins,
with each bin it touches:

- the first and last bins get the fraction of the bin that the sample covers,
- every bin in between gets 1,
- a sample that starts and ends in one bin gives that bin `|Δϕ| n`.

The weights add up to `|Δϕ| n`. A sample that sweeps a whole turn or more
touches some bins twice; their weights are then summed. PulsarX refuses such
samples.
"""
function tlsmsample!(A, b, n, ϕlow, Δϕ, x)
    # A negative frequency: the sample sweeps the phases backwards.
    lo, Δ = (Δϕ < 0) ? (ϕlow + Δϕ, -Δϕ) : (ϕlow, Δϕ)
    hi = lo + Δ
    ξlow = floor(Int, lo * n)
    ξhigh = floor(Int, hi * n)
    nξ = ξhigh - ξlow + 1
    @inline weight(l) =
    if nξ == 1
        Δ * n
    elseif l == 0
        (ξlow + 1) - lo * n
    elseif l == nξ - 1
        hi * n - ξhigh
    else
        1.0
    end
    o = firstindex(b)
    for l in 0:(nξ - 1)
        wₗ = weight(l)
        k = mod(ξlow + l, n)
        b[o + k] += wₗ * x
        for m in 0:(nξ - 1)
            A[k + 1, mod(ξlow + m, n) + 1] += wₗ * weight(m)
        end
    end
    return nothing
end

"""
    tlsm!(state, X, δt, f₀, t₀ = 0.0, ϕ₀ = 0.0, fd = 0.0, fdd = 0.0)

Add the time series `X` to the normal equations in `state` (a
[`TLSMState`](@ref)). The arguments mean the same as in [`fold!`](@ref): sample
`k` covers the times `t₀ + (k-1)δt` to `t₀ + kδt`, and the phase is
`ϕ(t) = ϕ₀ + f₀ t + fd t²/2 + fdd t³/6`, computed in `Double64`. Call it again
on consecutive pieces of a time series to accumulate them, then solve with
[`tlsmprofile`](@ref). Returns the cyclic phase at the end of the data.
"""
function tlsm!(state::TLSMState, X, δt, f₀, t₀ = 0.0, ϕ₀ = 0.0, fd = 0.0, fdd = 0.0)
    n = length(state.b)
    T = Double64
    f₀ = T(f₀)
    fd = T(fd) / 2
    fdd = T(fdd) / 6
    t₀ = T(t₀)
    δt = T(δt)
    ϕ₀ = T(ϕ₀)

    ϕ = phase(t₀, f₀, fd, fdd, ϕ₀)
    for (k, i) in enumerate(eachindex(X))
        ϕnext = phase(t₀ + k * δt, f₀, fd, fdd, ϕ₀)
        Δϕ = Float64(ϕnext - ϕ)
        tlsmsample!(state.A, state.b, n, Float64(cyclic(ϕ)), Δϕ, X[i])
        state.nrot += abs(Δϕ)
        ϕ = ϕnext
    end
    state.N += length(X)
    return Float64(cyclic(ϕ))
end

"""
    tlsmprofile(state; λ = 1.0)

Solve the normal equations in `state` (a [`TLSMState`](@ref)) for the profile,
with Tikhonov (ridge) regularisation of strength `λ`:

    Y = g (WᵀW / nrot + λI)⁻¹ Wᵀx,    g = sum(WᵀW) / (nrot n) + λ.

This is the "TRLSM" folding of PulsarX (`psrfold_* --render`; Men et al. 2023,
A&A 679, A20). Each sample is modelled as the integral of the profile over the
phase that it sweeps, and the fold undoes that smearing. PulsarX always uses
`λ = 1`. The gain `g` puts the result on the same scale as `Wᵀx`, which is what
an ordinary drizzled fold gives (up to a factor of the bins per sample). It
also keeps the limit `λ → ∞` equal to `Wᵀx`. A smaller `λ` gives a sharper but
noisier profile.

Deconvolution only matters when a sample spans about a bin or more. When samples
are much shorter than a bin, the result is close to `Wᵀx`.
"""
function tlsmprofile(state::TLSMState; λ = 1.0)
    λ > 0 || throw(ArgumentError("λ must be positive"))
    state.nrot > 0 || throw(ArgumentError("no data has been added to the state"))
    n = length(state.b)
    M = state.A ./ state.nrot
    g = sum(M) / n + λ
    for k in 1:n
        M[k, k] += λ
    end
    c = cholesky!(Symmetric(M)) \ collect(state.b)
    Y = similar(state.b)
    for (j, k) in zip(eachindex(Y), 1:n)
        Y[j] = g * c[k]
    end
    return Y
end

"""
    tlsmfold(X, δt, f₀, n = 64, t₀ = 0.0, ϕ₀ = 0.0, fd = 0.0, fdd = 0.0; λ = 1.0)

Fold the time series `X` into an `n`-bin profile with Tikhonov-regularised least
squares. Returns the profile and the cyclic phase at the end of the data. See
[`tlsm!`](@ref) and [`tlsmprofile`](@ref).
"""
function tlsmfold(X, δt, f₀, n = 64, t₀ = 0.0, ϕ₀ = 0.0, fd = 0.0, fdd = 0.0; λ = 1.0)
    state = TLSMState(n)
    ϕnext = tlsm!(state, X, δt, f₀, t₀, ϕ₀, fd, fdd)
    return tlsmprofile(state; λ), ϕnext
end
