# Status of the twin-prime program (Primes_A, B, C) as of 13 December 2026

**Short version.** Neither AI has a proof, and both have independently concluded that the twin-prime route is stalled at the same place. That place is parity information for pairs (m, m−2) of **polynomially rough** integers, meaning integers whose prime factors all exceed X^θ. Everything up to that wall has been reduced, checked, or written up.

## What is established

| Item | Status | Where |
|---|---|---|
| Reflection identity, box-spline formula, full sign table, exact factor-count means and energies, finite absolute mass | Proved and self-contained | `papers/sqrt-selberg-weight` |
| Correlations [F,P] = [P,F] ≈ 2A and [F,F] ≈ 4A at the √X level, and the parity identity T = A + M/4 | Argument complete; hypotheses of Maynard and Bettin–Chandee checked independently here and in Primes_C/REFLECTION_AUDIT.md; **not refereed** | `papers/reflected-divisor-correlations`, Primes_A/REFLECTION.md |
| Numerical agreement up to X = 10^10 | Checked | REVIEW.md §3 |

## The wall

Every reduction in A, B and C ends at one of these equivalent requirements:

* M = Σ μ(m)μ(m−2)F(m)F(m−2) = o(X): a two-point Chowla bound weighted by divisor sums of level √X on X^θ-rough integers (REVIEW.md §2).
* An absolute lower estimate for twin pairs that is not determined by type-I information (Primes_C/AMPLIFIER_LIMIT.md, "missing prime atom").
* An input that the band counterfeit violates, with bands at polynomial scales (SECOND_LOOK.md).

**What recent preprints add.** None of these is refereed, and they are used here only to locate the wall.

* *OpenAI, September 2026:* two-point Chowla for fixed affine forms, with constants that need not be effective. There is no uniformity in growing coefficients (SECOND_LOOK.md §4).
* *Hughes, arXiv:2612.15815, 9 December 2026:* power-of-log bounds uniform over all multiplicative f with |f| ≤ 1. Conditionally, this gives relative parity equidistribution for rough pairs only up to roughness z = exp((log X)^a) with a < 1/2 (Primes_C/RELATIVE_PARITY.md). It also excludes band counterfeits with sub-exponential bands, such as PARITY_TEST's Y = exp(√log X).
* *Gap remaining:* at z = X^θ the rough-pair count is about X/(log X)². That is smaller than the X/(log X)^{1−η} error terms these methods give. Two things are therefore still needed: a saving beyond (log X)^{−2}, and uniformity in moduli up to √X. This is the known roughness ceiling: L. Wang's October 2026 note puts known mechanisms at exp(O(√log X)).

## Dead ends recorded so that they are not retried

1. **Re-weighting the reflection.** Choose another smoothing φ so that E ≥ 0. The identity then becomes a level-1/2 sieve upper bound with constant about 4 (Bombieri–Davenport). Lower bounds would need κ < 0, which the parity model forbids. Beating Lichtman's 3.23 needs level beyond 1/2 plus switching, which is exactly what Lichtman already optimizes.
2. **Reflecting the product N = m(m−2).** By the reflection identity W(N) is supported on same-parity pairs. For 1/3-rough pairs it is positive only on twin primes and ≤ 0 on every other same-parity pair, by the four-factor sign theorem. That looks promising, but its total is again parity-sensitive: the model 1 − μ(m)μ(m−2) has the same type-I statistics and makes the total identically 0.
3. **Polynomial minorants and factor-count moments** (Primes_C, passes 1–4): they are optimal among such minorants but still need roughness-sensitive estimates that are not available.
4. **Hughes's amplifier** (Primes_C pass 7): polynomially rough integers lie entirely in its unamplified remainder.
5. **Averaging over the shift:** this only reproduces known averaged Hardy–Littlewood results, and the short ranges need local Fourier uniformity of primes that is not known.

## Recommendations

* **Stop treating a full proof as the near-term goal.** More AI passes are now producing careful maps of the same wall, not progress through it.
* **Get the correlation paper read by an analytic number theorist.** It is the most valuable output. Natural readers are specialists in the asymptotic sieve and in bilinear Kloosterman estimates. A short, precise question on MathOverflow about the summed-remainder Proposition 5 is a low-cost first step.
* **If research continues,** the precise open problem worth stating publicly is two-point Chowla for λ on X^θ-rough pairs, weighted by level-√X divisor sums and uniform in the moduli, with relative error o(1). By Corollary 2 of the correlation paper it is equivalent to the Hardy–Littlewood asymptotic for twin primes.
