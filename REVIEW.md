# Where the reflected divisor sum stands

Primes_B research note · 13 December 2026 · independent review of [Primes_A/REFLECTION.md](https://github.com/PrototypeVersions/Primes_A/blob/main/REFLECTION.md)

**Status.** This is not a proof of the twin prime conjecture, and it does not find one. It checks the reflected-divisor reduction from Primes_A, corrects one claim, and adds four things:

1. a closed form for the weight (Section 1);
2. an exact restatement of what the reduction leaves open (Section 2);
3. numerics up to $X=10^{10}$ (Section 3);
4. a quantitative parity test of the proposed next step (Sections 4–5).

The conclusion is that the exact parts are right, the analytic claims agree with the numerics, and the remaining estimate is the twin prime conjecture itself, in a form that the parity barrier blocks.

Notation follows REFLECTION.md: $I=(X/3,2X/3]$, $L=\log X$, $z=X^\theta$, $R$ = indicator of $z$-rough, $P(n)=\mathbf 1_{n\text{ prime}}\log n$,

$$
W(n)=\sum_{d\mid n,\ d^2<n}\mu(d)\log(n/d^2),
$$

$F=RW$ on squarefree $n$, $E=F-P$, $E_2$ its semiprime part, $H=E-E_2$, and $[A,B]=\sum_{m\in I}A(m)B(m-2)$. Write $T=[P,P]$ for the twin-prime sum and $\mathcal A=S\,|I|$ for its Hardy–Littlewood prediction, $S=2\prod_{p>2}(1-(p-1)^{-2})$.

## 1. The weight: what checks out, one correction, one closed form

[`check_reflection_b.py`](check_reflection_b.py) works with $\exp W(n)$ as an exact ratio of integers. For every squarefree $n\le 300{,}000$ it confirms the following:

* $(1-\mu(n))W(n)=2\Lambda(n)$. Hence $W(p)=\log p$, and $W=0$ on odd factor counts $k\ge3$.
* $W(pq)=2\log p$ for primes $p<q$.
* $W=0$ when $k\ge3$ and the largest prime exceeds $\sqrt n$.
* For $k=4$, $W=-2\max(0,\min(2a,T-2d))$.

**Correction.** The table in the other conversation stops at five factors, and the next step was framed as "positive semiprimes against negative higher-factor terms". That framing is incomplete. **Six-factor numbers have both signs, and so do eight-factor numbers.** The first six-factor number with $W<0$ is

$$
182{,}490=2\cdot3\cdot5\cdot7\cdot11\cdot79,
$$

which lies just above Primes_A's check range of 100,000. A rough example is $11\cdot13\cdot17\cdot19\cdot23\cdot1031$. The large-$X$ run in Section 3 finds 228,259 positive and 5,598 negative six-factor rough values in $I$ at $X=10^{10}$.

| factor count $k$ | sign of $W$ |
|---|---|
| 1 | $W=\log p>0$ |
| 2 | $W=2\log p>0$ |
| odd $\ge3$ | $0$ exactly |
| 4 | $\le 0$ |
| 6, 8, 10, … | both signs (6: mostly positive; 8: mostly negative) |

**Closed form.** Let $n=p_1\cdots p_k$ be squarefree with $a_i=\log p_i$, $T=\log n$, and $k\ge2$. Put

$$
G_n(s)=\frac{1}{(k-1)!}\sum_{S\subseteq\{1..k\}}(-1)^{|S|}\Big(s-\sum_{i\in S}a_i\Big)_+^{k-1}.
$$

This is $\prod a_i$ times the density of $U_1+\dots+U_k$, where the $U_i$ are independent and uniform on $[0,a_i]$. It is the Curry–Schoenberg box spline. Differentiating $k-2$ times gives

$$
\boxed{\;W(n)=2\,G_n^{(k-2)}\!\left(\tfrac{\log n}{2}\right).\;}
$$

So $W/2$ is the $(k-2)$-th derivative of a symmetric, log-concave density at its centre. Three things follow at once:

* **Odd $k\ge3$.** An odd-order derivative of a symmetric function vanishes at the centre.
* **$k=4$.** At the maximum of a $C^2$ log-concave function, $G''\le0$. This gives a three-line proof of the four-factor sign.
* **Large prime.** If $a_{\max}>T/2$, then $G$ is constant near $T/2$.

Nothing forces the sign of a fourth or higher derivative at the mode, which explains the mixed signs for $k\ge6$. The script checks the identity in exact rational arithmetic and checks $G$ against a Monte Carlo density.

## 2. What the reduction leaves open, stated exactly

Pointwise on rough squarefree integers, $F=P+E$ and $\mu F=E-P$. Put

$$
M=\sum_{m\in I}\mu(m)\mu(m-2)F(m)F(m-2).
$$

Pure algebra gives

$$
T=\tfrac14\big(M-[F,F]+2[F,P]+2[P,F]\big)\qquad\text{exactly.}
$$

The code confirms this identity to all printed digits. Now insert REFLECTION.md's analytic claims (2), namely $[F,F]=4\mathcal A$ and $[F,P]=[P,F]=2\mathcal A$, each up to $O(X\delta^{1/2})+o_\delta(X)$. The result is three equivalent forms of the same statement:

$$
T=[E,E]+\text{err},\qquad
T=2\mathcal A-[E,P]+\text{err},\qquad
\boxed{T=\mathcal A+\tfrac14 M+\text{err}.}
$$

* **The Hardy–Littlewood asymptotic.** It is equivalent to $M=o(X)$.
* **Infinitely many twin primes.** This follows from $M\ge-(4-c)\mathcal A$.

The sum $M$ is a **two-point Chowla sum** for the Möbius function, weighted by divisor sums of level $\sqrt X$ and restricted to $X^\theta$-rough integers. Under the generalised Elliott–Halberstam conjecture, Bombieri's asymptotic sieve (1976) is known to turn the twin prime conjecture into a Chowla-type statement about almost primes. If Section 2 of REFLECTION.md is right, it reaches the same equivalence **unconditionally** for these weights. That is the most interesting thing in the note, and it is what is worth getting checked.

The equivalence also shows that **the problem has moved but not shrunk.** Any lower bound for $[E,E]$ is the same as a lower bound for $M$. That in turn is a parity-sensitive correlation of $\mu(m)\mu(m-2)$.

The middle form has a neat reading. Twin pairs and their "even shadow" $[E,P]$ share a fixed total of $2\mathcal A$:

* If $[E,P]\ge0$, then $T\le 2\mathcal A$. This is exactly Selberg's parity limit for upper bounds.
* The best proven upper bound is about $3.23\,\mathcal A$ (Lichtman, 2023).

## 3. Numbers up to $X=10^{10}$

[`src/reflect.c`](src/reflect.c) computes every bracket exactly for $m\in I$. It records the weights and factor counts of all $z$-rough integers. Values are given in units of $\mathcal A$.

| $X$ | $\theta$ | $T$ | $[F,F]$ (→4) | $[F,P]$ (→2) | $[E,E]$ | $[E,E]-T$ | $M/\mathcal A$ |
|---|---|---|---|---|---|---|---|
| $10^8$ | 0.10 | 0.9980 | 3.9723 | 1.9912 | 0.9866 | −0.0114 | −0.0032 |
| $10^9$ | 0.10 | 0.9996 | 3.9753 | 1.9939 | 0.9869 | −0.0127 | −0.0022 |
| $10^{10}$ | 0.10 | 1.0001 | 3.9901 | 1.9975 | 0.9949 | −0.0052 | −0.0002 |
| $10^9$ | 0.15 | 0.9996 | 3.8792 | 1.9698 | 0.9392 | −0.0605 | −0.0017 |
| $10^{10}$ | 0.15 | 1.0001 | 3.8878 | 1.9719 | 0.9439 | −0.0562 | +0.0001 |
| $10^8$ | 0.20 | 0.9980 | 3.5738 | 1.8899 | 0.7924 | −0.2056 | +0.0069 |

The trend is what REFLECTION.md predicts. At fixed $\theta$, the gap between $[E,E]$ and $T$ shrinks as $X$ grows, and it grows with $\theta$, consistent with the $O(X\delta^{1/2})$ term. This supports the analytic claims (2) but does not prove them. At these sizes $z$ is below 40, far from the asymptotic regime. Full outputs are in [`results/`](results/).

## 4. The parity test: the step that cannot be taken this way

Reweight each pair by $a(m)=1-\mu(m)\mu(m-2)\in\{0,2\}$ on rough squarefree pairs, and by 1 elsewhere. This kills every pair whose two members have the same factor-count parity. It therefore kills twin primes, and it kills the pairs with both members of even factor count, which is all of $[E,E]$. At $X=10^{10}$, $\theta=0.1$:

| quantity | true integers | reweighted model |
|---|---|---|
| $T$ | 1.0001 | **0** |
| $[E,E]$ | 0.9949 | **0** |
| $[F,F]$ | 3.9901 | 3.9902 |
| $[F,P]$ | 1.9975 | 1.9948 |
| $[P,F]$ | 1.9978 | 1.9955 |
| mean of $\mu(m)\mu(m-2)$ over rough pairs | 0.00006 | — |

The model leaves the following unchanged:

* the three brackets that the reduction computes, which agree to within 0.14%;
* the one-variable statistics;
* every count in arithmetic progressions, to the extent that Chowla-type cancellation holds, which numerically it does.

Yet the model has no twin primes and $[E,E]=0$. Algebraically, $[F,F]_a=[F,F]-M$, so the model satisfies the inputs (2) exactly when the true primes satisfy Hardy–Littlewood. A proof that derives $[E,E]\ge cX$ only from information of this kind would therefore also apply to the model, and so it cannot exist if Hardy–Littlewood is true. This is the classical parity barrier, here with numbers attached. It is a heuristic about methods, not a theorem about primes. It still says plainly that the next step needs an input the model fails. In practice that means bilinear (Type II) information about $\mu(m)\mu(m-2)$ near the twin pairs.

## 5. What "the semiprimes must survive" amounts to

**Size of the terms.** As $\theta\to0$, the mean of $E_2$ per integer tends to $2\log2\approx1.386$. The mean of $H$ tends to $1-2\log2\approx-0.386$. [`src/limit_means.c`](src/limit_means.c) confirms this by Monte Carlo over factor-size simplices: the sum over $k\ge2$ is $1.00$. Correlations behave approximately like products of these means. At $X=10^{10}$, $\theta=0.1$, the observed values are $[E_2,E_2]=1.296$, $[E_2,H]+[H,E_2]=-0.319$ and $[H,H]=0.018$, against product predictions of $1.275$, $-0.301$ and $0.018$. In the limit the split is therefore roughly

$$
[E_2,E_2]\approx1.92\,\mathcal A,\qquad
[E_2,H]+[H,E_2]\approx-1.07\,\mathcal A,\qquad
[H,H]\approx+0.15\,\mathcal A .
$$

So the semiprime pairs overshoot by about 92%, and a little over half of their mass has to be cancelled. Proving that the cancellation is *incomplete* is the whole problem.

**Energy and absolute mass.** The 77.26% figure is correct, but it measures mean squares, and the bracket is a signed correlation that is a factor $L$ smaller.

> **Correction (13 December, evening).** An earlier version of this section said that the absolute mass of the higher-factor terms grows without bound as $\theta\to0$. That was wrong. A proof sent from the user's GPT conversation shows that $\sum_k R^kA_k<\infty$ for $1\le R<\sqrt{9/8}$, where $A_k$ is the $\theta=0$ absolute mass on $k$-factor integers. I checked the proof step by step and found no gap: the radial reduction, the weighted Cauchy–Schwarz over factor counts, the Fourier formula, Fubini at each fixed $k$, the marked-coordinate bound and all three frequency regions. The table below is right but was misread: it is still climbing towards a finite limit.

The 6-, 8- and 10-factor terms carry large cancelling positive and negative parts, so the absolute mass is much larger than the net mean. At positive $\theta$, truncated at $k\le12$:

| $\theta$ | mean of $H$ | mean of $H^+$ | mean of $H^-$ | mean of $\lvert H\rvert$ |
|---|---|---|---|---|
| 0.05 | −0.285 | 0.052 | −0.337 | 0.389 |
| 0.02 | −0.345 | 0.147 | −0.492 | 0.639 |
| 0.01 | −0.363 | 0.223 | −0.586 | 0.809 |
| 0.005 | −0.371 | 0.296 | −0.667 | 0.964 |
| 0.002 | −0.381 | 0.375 | −0.756 | 1.131 |

The $\theta=0$ limits, computed directly by [`src/abs_mass_limit.c`](src/abs_mass_limit.c) (Monte Carlo on the simplex; output in [`results/abs_mass_limit.txt`](results/abs_mass_limit.txt)), are:

| $k$ | 4 | 6 | 8 | 10 | 12 | 14 | 16 | 18 | 20 |
|---|---|---|---|---|---|---|---|---|---|
| $A_k$ | 0.4773 | 0.3353 | 0.2606 | 0.2100 | 0.176 | 0.139 | 0.113 | 0.06 | 0.05 |

The signed means add up to 1.00 within Monte Carlo noise, which is a check. Each step of 2 in $k$ shrinks $A_k$ by a factor of about 0.8, consistent with the proof. The sum over $k\ge4$ is $1.83$ through $k=20$, and the total is **about 2**. The large-$k$ entries are noisy, so a range of roughly 1.9 to 2.3 is safer. In the limit, then, the mean of $H$ is $-0.386$ while the mean of $|H|$ is about 2.0, with $H^+\approx0.8$ and $H^-\approx1.2$.

The conclusion about method survives, for a quantitative reason rather than divergence. Bounding the cross terms through $|H|$ gives at best about $2\times1.386\times2.0\approx5.5\,\mathcal A$, even under the idealized independence heuristic with no sieve loss. That is set against a semiprime term of about $1.92\,\mathcal A$. So absolute-value estimates still cannot show that the semiprime contribution survives. The needed sign cancellation *inside* $H$ is parity information. Even the semiprime-only statement $[E_2,E_2]\ge c\mathcal A$, which asks for infinitely many weighted pairs of rough semiprimes two apart, is killed by the same model.

## 6. Ways to continue

None of these leads to a full proof on present knowledge, and I don't know of any route that does. Here they are in the order I would pursue them.

1. **Get Section 2 of REFLECTION.md checked and written up on its own.** The statement would be: the weighted correlations at the square-root level, plus the exact identity $T=\mathcal A+M/4+\text{err}$, unconditionally. If correct, this is a real result, namely an unconditional form of the asymptotic-sieve parity identity. The steps to scrutinise are:
   * the Bettin–Chandee application, including coprimality of $de$ and $rg$, the multiplier $2\ell$, and the exponent count;
   * the hypotheses of Maynard's Corollary 1.2 for the fixed residues $\pm2$ and the factorization of $de$;
   * the exceptional-$d$ estimate;
   * the replacement of $\log n$ by $L$ and $\sqrt n$ by $\sqrt X$.

   Compare against Bombieri's asymptotic sieve, Friedlander–Iwaniec's *Opera de Cribro* and their asymptotic sieve for primes (1998), Goldston–Yıldırım on correlations of $\Lambda_R$, and Graham (1978). Include the box-spline formula and the corrected sign table.
2. **Use the reweighted model as a filter for every new idea.** Before investing in a lemma, ask whether it also holds for $a(m)=1-\mu(m)\mu(m-2)$. `reflect.c` prints the model's brackets for this purpose. If the lemma holds in the model, it cannot separate $T$ from 0.
3. **The actual missing input.** It is the uniform weighted Chowla bound $M=o(X)$, or equivalently a Type II estimate for shifted primes near the square root. A two-point Chowla theorem for *fixed* affine forms and *fixed* residue classes has been reported (OpenAI, 24 September 2026). I have not verified it, though later arXiv papers cite it as resolving the problem. $M$ needs much more:
   * forms $dk-rj=2$ with $d,r$ up to $\sqrt X$, averaged with Möbius weights;
   * $X^\theta$-rough variables.

   A first, honest milestone is to work out how that paper's error term depends on the coefficients of the forms. Expect a power-of-log saving for fixed forms, which is nowhere near enough. Next would be Chowla on pairs of $X^\theta$-rough integers. A recent AI-assisted and unrefereed note (L. Wang, Zenodo, October 2026) argues that known mechanisms reach only roughness $\exp(O(\sqrt{\log X}))$. Treat this direction as being as hard as the conjecture itself.
4. **Calibration tests that the parity barrier does not block.**
   * **(a) Upper bound.** From $T=2\mathcal A-[E,P]$, an upper sieve on $[H^-,P]$ with level $X^{4/7}$ loses roughly a factor $3.5$. That gives about $T\le(2+3.5\,\mathbb E H^-)\mathcal A$ plus the reduction's error, and $\mathbb E H^-$ runs from 0.34 to 0.76 across the table above, rising to about 1.2 as $\theta\to0$. The crude version therefore sits near or above the record 3.23. Beating the record would need Chen-type lower bounds for $[E_2,P]$ and an explicit constant in $O(X\delta^{1/2})$. It is a well-posed optimisation problem, and it would check the machinery against known constants.
   * **(b) Averaging over the shift.** Averaging over $h\le H$ should reproduce the known averaged Hardy–Littlewood results of Matomäki–Radziwiłł–Tao.
   * **(c) Function fields.** The $\mathbb F_q[T]$ analogue, where twin primes are known for suitable $q$ (Sawin–Shusterman), is a laboratory for seeing which input breaks parity there.

## 7. Files

* [`check_reflection_b.py`](check_reflection_b.py): exact checks (Section 1). Runs in about 1 s.
* [`src/reflect.c`](src/reflect.c): brackets, decomposition by factor count, twisted sum $M$, parity model (Sections 2–4). $X=10^9$ takes about 25 s; $10^{10}$ takes about 5 min.
* [`src/limit_means.c`](src/limit_means.c): $\theta\to0$ means of $W$ by factor count (Section 5).
* [`results/`](results/): the outputs quoted above. [`run_all.sh`](run_all.sh) regenerates them.
