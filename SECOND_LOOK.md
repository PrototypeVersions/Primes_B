# A second look at Primes_A: every route, and the one new ingredient

Primes_B note · 13 December 2026 · follows [REVIEW.md](REVIEW.md)

**Short answer.** After rereading all of Primes_A, I still don't see a route to a full proof. One ingredient has appeared since most of those notes were written: the two-point Chowla theorem reported in September 2026. It removes the classical parity obstruction. Primes_A's own band construction survives it once the band grows with $X$, so what is missing is uniformity in the modulus. Section 2 gives the details with numbers.

## 1. Every route in Primes_A

The notes fall into two groups. Some are reductions that end in a missing estimate. The others are obstructions, meaning results about what a given kind of argument cannot do.

| Note(s) | Kind | What is missing, and why it stalls |
|---|---|---|
| PRIME_PAIRS, TWIN_LONG, SYMMETRIC_PAIRS, SPECTRAL, MOBIUS, PAIRED, GROUPED | Reduction: twin sum = main term + signed sum over $\mu(m/k)\mu((m-2)/a)$ | The proved cancellation region now covers about 19% of a reference integral. It lies where $k,a$ are near $\sqrt X$. The parity content sits in the opposite corner, where $k,a$ are small (Section 2), and Kloosterman methods cannot reach that corner. |
| COMPOSITE_BANDS, FIXED_GAP | Reduction: twins follow if a composite-pair ratio is $\ge 0.923$ | The 91.32% lower bound looks one point away, but it isn't. FIXED_GAP §4 shows the same inequalities allow every value up to 92.27% with **zero** twin primes. PARITY_TEST puts the model value at 91.80%. So the 92.3% target cannot be reached from these inputs by any rearrangement. |
| LARGE_FACTOR | Reduction: sieve upper bounds for primes $p$ with $p-2$ a product of 2–3 large primes | This is the same family of sieve inequalities, so the same parity test applies. I have not recomputed its constants. |
| REFLECTION | Reduction: twins $\Leftrightarrow$ a weighted, even-factor composite correlation | This is equivalent to a weighted two-point Chowla bound on rough integers ([REVIEW.md](REVIEW.md)). |
| PARITY_TEST, EXACT_SHIFT, GAP_OBSTRUCTION | Obstructions | Each shows that one class of information is consistent with having no twins. They are useful limits, but they are not routes. |
| EVEN_POWER, RESIDUES, HEIGHT | Beal | Not about twins. |

The pattern is consistent. Every reduction ends at a quantity that the reweighting $1-\lambda(m)\lambda(m-2)$ sets to zero while preserving the inputs. Its authors already say as much in FIXED_GAP §1: one percentage point "could contain the full difficulty".

## 2. The new ingredient: two-point Chowla in fixed residue classes

The OpenAI preprint of 24 September 2026 reports the ordinary two-point Chowla conjecture for every fixed pair of nonproportional affine forms, including fixed residue classes. I have not verified it, though later arXiv papers cite it as settling the problem.

**Where it applies.** Drop the roughness restriction in the divisor split. The signed remainder is

$$
\sum_{k,a}\log k\,\log a\sum_{kn-an'=2}\mu(n)\mu(n').
$$

For bounded $k,a$, each inner sum is a two-point correlation along fixed affine forms. The theorem makes each one $o(X)$, and a diagonal argument lets the cutoff $K$ grow slowly with $X$. This corner is exactly where the classical parity model hides its discrepancy, which is

$$
\mathcal A\Big(\sum_{k\le K}\tfrac{\mu(k)\log k}{k}\Big)^2 .
$$

The inner sum tends to $-1$: it is $-0.78$, $-0.86$, $-0.97$ and $-1.02$ at $K=10^1,10^2,10^3,10^4$. **So the new theorem rules out the classical parity model.** Primes_A's routes restrict to rough integers everywhere, which keeps $k$ and $a$ above the roughness cutoff, so they could not use this.

**Why that is not enough.** Take Primes_A's band sign, $\chi(n)=-1$ if some prime in $[Y,Y^2)$ divides $n$ and $+1$ otherwise. Reweight by $1-g(m)g(m-2)$ with $g=\lambda\chi$, now at the literal shift 2. Every twin pair still gets weight zero. Since $\chi$ ignores small primes, the averages in fixed residue classes barely move. [`src/counterfeit.c`](src/counterfeit.c) gives, at $X=10^9$ and band $[100,10^4)$:

| model | twin sum $/\mathcal A$ | fixed-class Chowla for $\lambda$ (max over $k,a\le10$) | Chowla for $g=\lambda\chi$ | Chowla for another multiplicative $f$ |
|---|---|---|---|---|
| truth | 0.9996 | 0.0011 | −0.0000 | +0.0239 |
| classical counterfeit | **0** | **1.0000** (violated) | +0.0006 | +0.0240 |
| band counterfeit | **0** | 0.0054 (kept) | **−1.0000** | +0.0238 |

Here $f$ is the Liouville function of the part of $n$ above 100. The type-I counts and primes-in-progression sums move by 0–3% under the band counterfeit at this size. I'd expect biases of that size, about $1/\log^2X$, to vanish in the limit, but these numbers cannot show it (full output in [`results/`](results/)).

The band counterfeit has no twins and agrees with fixed-class Chowla for $\lambda$ on small moduli. It is excluded by Chowla for $g=\lambda\chi$.

> **Correction (13 December, evening).** An earlier version said the theorem cannot reach $g=\lambda\chi$ because $g$ is not multiplicative. That is wrong for a **fixed** band. Then $\chi(m)$ depends only on $m$ modulo $Q_Y=\prod_{Y\le p<Y^2}p$. So $\sum\lambda(m)\chi(m)\lambda(m-2)\chi(m-2)$ splits into finitely many fixed-residue-class Chowla sums, which the theorem makes $o(X)$. The run above uses the fixed band $[100,10^4)$, so its last-but-one column is a violation of the theorem after all.

The counterfeit survives only if the band grows with $X$, as in PARITY_TEST, where $Y=\exp(\sqrt{\log X})$. Then $Q_Y$ grows faster than any power of $\log X$, and the number of residue classes grows with it. Whether the theorem still excludes it depends on how its error term depends on the modulus. **So the missing input is uniformity in the modulus**, not multiplicativity.

## 3. What would count as a way forward

A route needs two-point Chowla for $\lambda$ that is uniform in the residue class, for moduli that grow with $X$. Two benchmarks show what kind of uniformity has worked or is known to suffice:

* **Function fields.** Sawin and Shusterman proved the twin prime conjecture over $\mathbb F_q[T]$, for suitable $q$, essentially this way. Their key steps were a level of distribution close to 1 for the Möbius function in progressions, and Chowla with large uniformity in the shifts.
* **Integers, conditionally.** Murty and Vatwani (2017) showed that the Elliott–Halberstam conjecture, together with equidistribution of $\mu$ over shifted primes in arithmetic progressions, gives the Hardy–Littlewood asymptotic for twin primes.

The concrete next task is to read the September 2026 preprint and extract how its error term depends on the modulus $q$. That would determine:

* how fast the band may grow before the counterfeit escapes;
* how far that is from the moduli near $\sqrt X$ that the divisor split and the reflected sum need.

I expect a very large gap. A saving of a fixed power of $\log X$ can only absorb moduli of logarithmic size. Even so, this measures the gap exactly instead of describing it.

It is also checkable: before investing in a new idea, run it against `counterfeit.c`. If it holds for a band model whose band grows with $X$, it cannot prove twin primes.

## 4. Result of the uniformity check

I read the September 2026 preprint (OpenAI, *Ordinary two-point correlations of multiplicative functions*, 87 pp.). Its Theorem 1.1 bounds $\sum_{n\le X}\lambda(a_1n+b_1)\lambda(a_2n+b_2)$ by $C_{a_1,a_2,b_1,b_2}X/(\log X)^c$. The exponent $c$ is absolute, but the constant depends on the forms. The authors say explicitly that the implied constants need not be effective and that no uniformity is asserted for coefficients growing with $X$. Proposition 2.1 has the same form, with modulus $l$ and shift $h$ entering only through $\ll_{h,l}$ and through thresholds in $X$ that depend on them.

* **As a black box.** The theorem excludes band counterfeits only for bands that grow so slowly that a diagonal argument still applies. There is no explicit rate.
* **What an audit could give.** Tracing $h$ and $l$ through the proof might be possible. They enter through the prime number theorem modulo 5 with the primes dividing $lh$ removed, through the Braverman comparison (Lemma 3.1), and through the short-interval estimate in progressions (Lemma 4.4). Even so, the natural outcome is moduli up to a power of $\log X$, and the non-effective constants may block even that.
* **What would be needed.** Excluding a band $[Y,Y^2)$ needs Chowla in progressions with moduli of size $Y^{O(1)}$. PARITY_TEST's band has $Y=e^{\sqrt{\log X}}$. The twin-prime reductions need roughness $X^\theta$, which means moduli that are a power of $X$.

**Verdict.** The gap runs from powers of $\log X$ to powers of $X$, so it is exponential. Using this theorem does not lead to twin primes. A route would need a new method with Elliott–Halberstam-type uniformity for two-point Chowla, which is the Sawin–Shusterman ingredient over $\mathbb F_q[T]$.
