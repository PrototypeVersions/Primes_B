# Primes_B — twin primes after the reflected divisor sum

Research workspace · 13 December 2026 · continues from [Primes_A](https://github.com/PrototypeVersions/Primes_A), which is used read-only and was not modified.

**Status.** There is no proof of the twin prime conjecture here. The main note, [REVIEW.md](REVIEW.md), is an independent check of Primes_A's latest reduction, the [reflected divisor sum](https://github.com/PrototypeVersions/Primes_A/blob/main/REFLECTION.md). It also says what that reduction does and does not leave to prove.

## Findings

1. **The exact identities hold.** The reflection identity, the semiprime and four-factor formulas, and the vanishing on odd factor counts are all confirmed in exact integer arithmetic up to 300,000.
2. **One correction.** Composites with six or eight prime factors take **both** signs, so the higher-factor terms are not all negative. The first six-factor case with a negative weight is 182,490, just past Primes_A's check range.
3. **A closed form.** $W(n)=2G_n^{(k-2)}(\tfrac12\log n)$, where $G_n$ is the box spline (density of a sum of uniforms) built from the logs of the prime factors. This explains the whole sign table and gives a short proof of the four-factor sign.
4. **What is left to prove, exactly.** Given the analytic claims, twin-prime count $=\mathcal A+\tfrac14 M+\text{error}$. Here $M=\sum\mu(m)\mu(m-2)F(m)F(m-2)$ is a weighted two-point Chowla sum on rough integers. The reduction moves the problem; it does not shrink it.
5. **The numerics agree with the reduction.** Up to $X=10^{10}$ the brackets match the predicted values 4, 2, 2, and the even-composite correlation tracks the twin count more closely as $X$ grows.
6. **The proposed next step is blocked by parity.** Reweighting each pair by $1-\mu(m)\mu(m-2)$ leaves every bracket the proof computes within 0.14%. The same reweighting makes both the twin count and the even-composite correlation exactly zero. Also, the higher-factor terms have net mean $-0.386$ but absolute mass of about 2, so they cannot be controlled by absolute values. An earlier version said this mass was unbounded; a proof from the GPT conversation shows it is finite, and REVIEW.md §5 has the correction.
7. **Ranked ways forward** are in Section 6 of REVIEW.md. The most realistic is to get the unconditional square-root-level computation checked and published as a result in its own right.

## Status

[STATUS.md](STATUS.md) gives a one-page map of the whole program (Primes_A, B and C): what is established, the exact wall, the dead ends, and next steps.

## Papers

There are two companion preprints; titles and abstracts for Zenodo are in [papers/ZENODO.md](papers/ZENODO.md).

* [papers/sqrt-selberg-weight/](papers/sqrt-selberg-weight/): the square-root Selberg weight. It covers the box-spline formula, the sign theorem, exact factor-count means and energies, and the finite absolute mass. It is fully proved and independent of the unrefereed analysis.
* [papers/reflected-divisor-correlations/](papers/reflected-divisor-correlations/): the correlation theorem and the parity reduction for twin primes. It is a revision of the GPT draft and its analysis still needs a specialist's review.

## Running the checks

```sh
python3 check_reflection_b.py      # exact checks, ~1 s
./run_all.sh                        # regenerates results/ (~15 min on 2 cores)
```

Only `gcc` and `python3` are needed: no packages and no network access.

| File | Contents |
|---|---|
| [SECOND_LOOK.md](SECOND_LOOK.md) | Every Primes_A route in one table; why the September 2026 two-point Chowla theorem still leaves a parity counterfeit |
| [REVIEW.md](REVIEW.md) | The note: checks, closed form, exact restatement, numerics, parity test, directions |
| [check_reflection_b.py](check_reflection_b.py) | Exact-arithmetic checks of the weight and the box-spline form |
| [src/reflect.c](src/reflect.c) | Brackets, factor-count decomposition, twisted sum $M$, parity model, for $X$ up to $10^{10}$ |
| [src/abs_mass_limit.c](src/abs_mass_limit.c) | $\theta=0$ limits of the absolute mass by factor count (checks the finiteness proof) |
| [src/limit_means.c](src/limit_means.c) | Limiting means of the weight by factor count, as the roughness exponent goes to 0 |
| [src/counterfeit.c](src/counterfeit.c) | Classical and band parity counterfeits against fixed-residue Chowla, type-I and prime statistics |
| [results/](results/) | Outputs quoted in REVIEW.md |
