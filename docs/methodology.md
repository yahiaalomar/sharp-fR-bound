# Methodology

## The problem
In metric f(R) gravity, F = 1 + f_R obeys a linear second-order equation in N = ln a whose source is the matter density. For a given expansion history E = H²/H₀² on 0 ≤ z ≤ z_c, K(z_c) is the least fractional decrease of F that is compatible with F > 0, f_RR ≥ 0, R' < 0 and non-negative densities. This is a linear programme. The theorem, its assumptions (A1)–(A6) and its proof are in Sec. 3 of the paper.

## Three kinds of statements
1. **Analytic.** Theorem 1, Proposition 1 and the lemmas, proved in the paper.
2. **Computer-assisted proofs.** 20 cases with exact decimal inputs. All quantities are intervals of integers in units of 2⁻⁴⁰⁰ with outward rounding. The differential equation is enclosed with Taylor models and Grönwall's inequality, and signs are proved on cells that cover the whole interval. A failed condition stops the program. Derivation, trusted components and controls: [certificate_K.md](certificate_K.md).
3. **Numerical results.** Everything else, among them K for the DESI chains, the early-time table, parameter B, growth, and min F and max m of the saved profiles.

A linear-programming value on a grid is a numerical result. The paper quotes proved values only where it says so.

## From DESI chains to K
1. `g1_extract.py` checks the SHA-256 sum of each published chain file and copies the columns that are needed. Nothing is thinned or reweighted.
2. `g2_posterior.py` computes K for every row, with free densities of dust, radiation and one massive neutrino. See [matter_content.md](matter_content.md).
3. `r08_desi.py` computes weighted quantiles and checks random rows with separate code.

The result is a derived functional of the sampled expansion histories. It is not a posterior of an f(R) model.

## Verification
Verification was internal: computer algebra, a second numerical method, containment tests against exact rational bounds, wrong inputs that must be rejected, and a full recomputation from a clean copy. No external person has checked the code. The use of AI-assisted tools is stated in the paper.

## Comments in the code
The code is identical to the verified version, except for two small corrections that change no calculation: `scripts/stage2_final/g3_summary.py` now keeps the saved entries of absent chains, and `scripts/final/run_all.py` now accepts `--raw raw/files` on Windows. Some comments mention documents that are not part of this repository:

| Mentioned | Use instead |
|---|---|
| `docs/theorem_K.md`, "theorem K" | Theorem 1 in Sec. 3 of the paper |
| `docs/PRE_REVIEW_VERIFICATION.md` | [certificate_K.md](certificate_K.md), section F |
| "Stage 2", `stage2` | earlier phase of the same project; the parts that the paper needs are included |
