# Reflected divisor correlations (revised companion paper)

`main.tex` is a single amsart file that uploads directly to Overleaf; `main.pdf` is 8 pages. It is a revision of the draft produced in the GPT conversation.

**Changes from that draft**
* Author set to Blake A. Myers with ORCID. The status line now reads "Preprint; not yet refereed".
* Section 6 no longer re-derives the box-spline formula and the four-factor formula. It cites the companion paper (`../sqrt-selberg-weight/`) and states three consequences proved there: the four-factor sign, both signs for every even k ≥ 6, and the semiprime mean 2 log 2 compared with the total composite mean 1.
* New Remark 6: two-point Chowla for fixed forms and fixed residue classes, as announced by OpenAI in September 2026, covers only bounded moduli. The remark is clearly marked as not used in any proof.
* "Provenance" was rewritten as "Scope and review status" plus "Acknowledgments and disclosure". "Author attribution pending" was removed.
* The text was copy-edited throughout. The mathematics is unchanged.

**What was checked.** The hypotheses of Maynard's Corollary 1.2 (moduli up to x^{1/2+Δ}, the divisor window, 0 < Δ < 1/42, η < (1−42Δ)/4, a fixed residue) match the application with Δ = 2δ, η = δ. The shape of the Bettin–Chandee Theorem 1 bound matches the one used. The exponent arithmetic giving 39/40 + 29κ/20 and 15/16 + 3κ/2, hence κ < 1/58, is correct. The main-term constants 2A and 4A follow from Mertens' theorem and the Dickman integral.

**Still needs a specialist** (as the paper says): the separation-of-variables step before Bettin–Chandee, the exceptional-d sieve bound, the weak-convergence argument in Lemma 4, and the overall error bookkeeping in the successive limits.

**Repository rename:** The LaTeX source now uses the current `Primes_A`, `Primes_B`, and `Primes_C` repository names wherever applicable. The checked-in `main.pdf` is a prior compiled snapshot and may retain former repository names; rebuild `main.tex` to obtain updated references.
