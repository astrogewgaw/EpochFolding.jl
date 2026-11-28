# Bugs and deviations vs. PRESTO `fold.c`

Reference: `src/fold.c` in scottransom/presto (`master`): `add_to_prof`,
`add_to_prof_sample`, `fold`. This review covers the working-tree version of
`src/EpochFolding.jl`.

## Summary

The core algorithm is a faithful port. I checked it numerically: I compiled
PRESTO's `fold()` (with `flags = 0`, so no delays and no on/off pairs) and ran it
next to `EpochFolding.fold`. The input was 100 000 samples, with `dt = 1e-3`,
`tlo = 0.5`, `startphs = 0.1`, `f = 13.37`, `fdot = 1e-4`, `fdotdot = 1e-7` and
64 bins. These outputs agree to about 1e-12 relative, in both `standard = true`
(drizzling) and `standard = false` (delta) modes:

- the profile
- the reduced χ²
- the data mean and variance
- the returned phase

So `sprinkle` ≡ `add_to_prof`, `delta` ≡ `add_to_prof_sample`, and the
time indexing (`tnext = t₀ + i*δt` with 1-based `i`, which equals
`tlo + (ii+1)*dt` with 0-based `ii`), the derivative scaling (`fd/2`, `fdd/6`)
and the statistics all match for a single call.

The problems below are about how the routines are used across calls and about
numerical precision. None of them changes the result of a single call on
ordinary data.

---

## 1. `fold!` cannot fold data in consecutive chunks; stats and χ² are wrong if `Y` is not zero on entry (bug)

`src/EpochFolding.jl`, `fold!`: `stats = FoldStatistics()`,
`Ybuf = zeros(...)` and `ϕadded = 0.0`.

In PRESTO, `fold()` is built to be called again and again on consecutive pieces
of the same time series. prepfold does exactly this. The caller owns `stats`,
`buffer` and `phaseadded`, and `fold()` updates them in place:

```c
stats->data_var *= (stats->numdata - 1.0);   // undo the previous normalisation
...
stats->numdata += 1.0;                        // keep accumulating
```

The Julia port copies the line `stats.σ² *= (stats.N - 1.0)`, but it always
applies it to a freshly made `FoldStatistics()` (where `N = 0`), so the line does
nothing. As a result:

- **Statistics cover only the current chunk, but the profile covers all of
  them.** `fold!` adds into `Y`. If `Y` already holds earlier chunks, `μₚ` and
  the χ² sum are computed over the whole profile. `σₚ² = σ²·N/n` uses only this
  call's `N` and `σ²`. So χᵣ² comes out too large by roughly the number of
  chunks folded so far.
- **The drizzle buffer is thrown away at the end of every call.** Any data still
  in `Ybuf` (the last partial turn, when `ϕadded < 1`) never reaches `Y`, and
  the next call starts again with `ϕadded = 0`. In PRESTO, the buffer and
  `phaseadded` carry over, so only the final partial turn of the *whole*
  dataset is lost. In the Julia port, one partial turn is lost *per chunk*.
- The same applies to `ϕ₀` and the returned `ϕnext`. The return value suggests
  the caller can chain calls, but the buffer state is not chained with it.

Possible fix: let `fold!` take `stats`, `Ybuf` and `ϕadded` (for example, a
mutable state struct) and return or update them, as the C API does.

## 2. Phase is computed in `Float64`; PRESTO uses `long double` (precision deviation)

In `fold()`, PRESTO declares `phase`, `phasenext`, `deltaphase`, `T`, `Tnext`,
`TD`, `TDnext`, `lophase` and `hiphase` as `long double` (80-bit extended
precision on x86). The Julia port computes all of them in `Float64`.

`Δϕ = ϕnext - ϕ` is the difference of two large, nearly equal numbers, so it
loses precision as the total phase grows. Take a millisecond pulsar (f ≈ 600 Hz)
folded over a long observation (T ≈ 10⁴ s), which reaches about 10⁷ turns. The
absolute error in `ϕ` is then about 10⁻⁹ turns. That is about 11 bits less
headroom than in PRESTO. The relative error in each per-sample `Δϕ` (and hence
in `valperϕ = x/Δϕ`) is about 10⁻⁸.

The error is small for typical inputs, but it does differ from the reference. It
also grows when `t₀` is large, for example an absolute time rather than a time
since the start of the data. Possible fix: compute the phase polynomial in
`Double64` (DoubleFloats.jl) or `BigFloat`, or evaluate `Δϕ` analytically:
`Δϕ = δt·(f₀ + fd·(t+tn) + fdd·(t²+t·tn+tn²))`.

## 3. Minor / robustness notes (not deviations in normal use)

- **`delta` with a negative phase.** Julia's `%` keeps the sign of the dividend,
  like C's. If `ϕlow + Δϕ/2 < 0`, the index becomes ≤ 0. Julia then throws a
  `BoundsError`, where C would silently write out of bounds. This can happen
  only when `Δϕ < 0`, for example when a large negative `fd` makes the folding
  frequency negative. `mod(…, N)` would make it safe. In `sprinkle`, the code
  already uses `mod` instead of C's `%=`. That is an improvement, and it does not
  change the result for non-negative bins.
- **The element type of `Ybuf` follows `Y`** (`zeros(eltype(Y), n)`). If `Y` is
  an integer array (or `Float32`), `fracδϕ * valperϕ` throws an `InexactError`
  (or loses precision). PRESTO always uses `double` for both arrays.
- **`for i ∈ eachindex(X)` with `tnext = t₀ + i*δt`** assumes 1-based indexing.
  With an `OffsetArray`, the timestamps would be shifted. Use
  `for (k, i) in enumerate(eachindex(X))` with `tnext = t₀ + k*δt`.
- **`isone` shadows `Base.isone`** inside the module. It works as written, but
  `Base.isone` can replace it (see the suggested fix below).
- **`FoldStatistics.N` and `.n` are `Int64`,** while PRESTO uses `double`.
  `stats.N += 1.0` silently converts back to `Int` on every iteration. This is
  harmless, but it is inconsistent.
- **On/off pairs and delays (`flags`) are not implemented.** That is presumably
  intentional, but worth documenting as a scope difference from `fold()`.

### Suggested fixes for the minor notes

**`delta` with a negative phase.** Use `mod`, which always returns a value in
`0:N-1`, instead of `%`. This matches `sprinkle`, and the result is the same for
non-negative phases:

```julia
ξ = mod(floor(Int, (ϕlow + 0.5Δϕ) * N + 1e-12), N) + 1
```

**Element type of `Ybuf`.** Always make the buffer `Float64`, as in PRESTO, and
require `Y` to be a float array:

```julia
function fold!(Y::AbstractVector{<:AbstractFloat}, X, δt, f₀, ...)
    Ybuf = zeros(Float64, n)
```

An integer `Y` would fail at `Y[j] += Ybuf[j]` anyway, so it is clearer to
reject it up front with a `MethodError`. `Float32` keeps working.

**1-based indexing.** Separate the sample count from the array index, so
`t₀ + k*δt` keeps matching PRESTO's `tlo + (ii+1)*dt`:

```julia
for (k, i) ∈ enumerate(eachindex(X))
    tnext = t₀ + k * δt
    ... X[i] ...
```

Also use `n = length(Y)`, and index the buffer and profile in `sprinkle` and
`delta` with `firstindex(Ybuf) + ξ` instead of `ξ + 1`. The simpler alternative
is to require plain 1-based arrays by calling
`Base.require_one_based_indexing(Y, X)` at the top of `fold!`.

**`isone` hiding `Base.isone`.** Delete the local definition and use
`Base.isone`. The two are not identical: `Base.isone(x)` tests `x == 1.0`
exactly, while the local version (like PRESTO's `TEST_ONE`) tests
`abs(x - 1.0) < 1e-12`. In `sprinkle`, though, the buffer is normally filled by
adding the remainder `1 - ϕadded`, and in IEEE double precision
`a + (1 - a) == 1.0` holds exactly for every `a` in `[0, 1]`. So the dump
branch is reached with `ϕadded` exactly `1.0`.

The checks differ only when a sample stops less than 1e-12 short of a full
buffer. With the tolerance check, the buffer is dumped at once and a leftover of
about −1e-13 goes into the new buffer. With `Base.isone`, the dump happens on
the next step instead. This moves about 1e-13 of one sample's weight between
neighbouring dumps, which is negligible. Checked empirically: with
`Base.isone`, the comparison against PRESTO gives bit-for-bit the same output.
In a simulation, all 1.5 million dumps out of 10 million samples happened at
exactly `1.0`.

**Integer sample counts.** Keep `N` and `n` as `Int` and use `stats.N += 1`. The
divisions (`σ / stats.N`, `stats.σ² / (stats.N - 1)`) already promote to
`Float64`, so the results do not change.

**Delays and on/off pairs.** Document the gap rather than implement it now: add
a line to the `fold!` docstring and the README saying the package covers
PRESTO's `fold()` with `flags = 0` only. If these are added later, optional
keyword arguments such as `delays = nothing` and `onoff = nothing` would keep
the current signature working. This work fits best alongside the fix for bug 1,
since both affect the loop structure in `fold!`.

After applying these fixes, rerun the comparison against PRESTO to confirm the
output is unchanged for ordinary inputs.
