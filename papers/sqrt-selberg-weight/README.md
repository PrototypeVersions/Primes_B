# The square-root Selberg weight (draft paper)

`main.tex` (single file, amsart, no external .bib; uploads directly to Overleaf) and `main.pdf`, 9 pages.

**What it proves.** All statements have complete proofs; none depends on Primes_A's unverified analysis.

1. $W(n)=2\Lambda_{\sqrt n}(n)$ equals $2G_n^{(k-2)}(\tfrac12\log n)$, where $G_n$ is a box spline: the density of a sum of uniform random variables on $[0,\log p]$.
2. The full sign pattern of $W$:
   * odd factor counts give 0;
   * four factors give $\le0$, by log-concavity, with an explicit formula;
   * for every even $k\ge6$ both signs occur, via an exact two-scale evaluation $4(-1)^{j+1}\binom{k-3}{j-1}$.
3. Exact limiting means by factor count, through $\int_0^{\pi/2}\varphi^k/\sin^2\varphi\,d\varphi$. Their generating function satisfies $F(z)=z$ at positive integers. The composite means sum to 1, and so do the energies.
4. The absolute mass is finite (the proof from the GPT session, checked step by step).

**What is not new.** The reflection identity is classical (switching). The finite-difference form of smoothed Selberg weights is in Granville–Koukoulopoulos–Maynard (arXiv:1606.06781, eq. 1.7). The paper cites both. The box-spline reading, the sign theorem, the closed-form means and the absolute-mass bound did not turn up in a literature search, but a specialist should confirm that.

**Before submitting** (companion paper: `../reflected-divisor-correlations/`; Zenodo text: `../ZENODO.md`)
* Read every proof yourself, and confirm that the Acknowledgments/disclosure paragraph matches what you checked and the venue's AI policy.
* Check the bibliographic details: the published version of GKM, and the page numbers for Curry–Schoenberg and Prékopa.
* Suggested venues: arXiv (math.NT) first; then a journal for short self-contained notes, such as *Integers* or *Research in Number Theory*.

**Repository rename:** The LaTeX source now uses the current `Primes_A`, `Primes_B`, and `Primes_C` repository names wherever applicable. The checked-in `main.pdf` is a prior compiled snapshot and may retain former repository names; rebuild `main.tex` to obtain updated references.
