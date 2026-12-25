# The computer-assisted proofs: derivation, implementation and scope

Code: `scripts/final/enclose.py` (arithmetic and solver), `r11_certificate.py` (part A), `r12_history_proof.py` (part B), `r13_matter_content.py fluid` (part C), `r14_controls.py` (controls). Outputs: `results/final/r11_*.json`, `r12_*.json`, `r13_fluid_*.json`.
Checked internally only. No person outside this project has read the code.

## 0. What is proved and what is not
| Object | Status |
|---|---|
| K(1) and K(2.33) for the four DESI mean histories | **Proved**: L ≤ K ≤ U, width below 1e-9 |
| The eight printed brackets | **Proved**: each contains [L, U] and is itself an outward rounding of it |
| E > 0, R > 0, R' < 0, H' < 0 on these intervals | **Proved** over whole cells |
| K(2.33) with one extra fluid w = −0.95 of free amplitude | **Proved**, width below 4e-9. Other w: numerical |
| F > 0, f_RR > 0, M² > 0, F' < 0, R' < 0 for eight complete histories, 0 < a ≤ 1 | **Proved** |
| F'(0) = 0 and the contact redshift of the minimisers | **Not proved.** Proved instead: \|F̂'\| < 4e-9 at the trial epochs (A.4) |
| K for chain rows, medians, intervals | Numerical |
| Max m of the K-minimisers, least max B, early-time table, growth, figures | Numerical |

A proof here is for **exact decimal inputs** (w₀, w_a, Ω_m, Ω_r = 9.1e-5, z_c). It says nothing about uncertainty of those inputs.

## A. Enclosure of K

### A.1 Arithmetic
An interval is a pair of Python integers in units of 2⁻⁴⁰⁰. Sums are exact. Products and quotients round the lower end down and the upper end up.
- `exp`: the argument is divided by 2ᵏ until it is below 2⁻⁷. The Taylor series is summed until a term is at most one unit; the omitted tail is below 2 units and 4 are added on each side. Then k interval squarings.
- `ln`: a guess ± 2²⁴ units, accepted only if `exp` of the two ends encloses the argument.
- Decimal inputs become enclosing intervals through exact fractions. Outputs are rounded outwards when printed.
- Every condition goes through `need(...)`, which raises an exception. Python's `-O` option cannot disable it.

### A.2 Differential equation
All functions solve E u'' + (E'/2 − E)u' + E'u = −S. On a step [0, H] in N, H ≤ 1/16:
1. E and S are Taylor polynomials of degree 38 at the left end. The last coefficient is evaluated on the whole step (Lagrange remainder), so the model encloses the function for every t. The same holds for E' and E'' obtained by differentiation, because n·E⁽ⁿ⁾(ξ)/n! is the Lagrange remainder of E'.
   The combinations G = E'/2 − E, R = 12E + 3E' and R' = 12E' + 3E'' add polynomials of degree 38, 37 and 36. Missing coefficients are exactly 0, so the shorter ones are padded with zeros and the sum keeps every term of the longest one (`padd`). Each summand encloses its function for every t in the step; interval addition therefore encloses the sum.
   All combined models come from one function (`Background.derived`). It stops the proof if a coefficient is missing, or if a model excludes a directly evaluated true value at t = 0, H/4, H/2 or H.
2. A trial polynomial p of degree 34 with arbitrary integer coefficients is chosen.
3. D = E p'' + (E'/2 − E)p' + E'p + S is bounded by \|D\| ≤ Δ on the whole step, and δ = Δ/min E.
4. For e = u − p: e'' = −(h−1)e' − 2h e − D/E. With ‖e‖ = max(\|e\|, \|e'\|) and λ ≥ max(1, \|h−1\| + 2\|h\|), Grönwall gives ‖e(H)‖ ≤ (‖e(0)‖ + Hδ)e^{λH}. The same number bounds ‖e(t)‖ for all t in the step.
5. The error radius is carried to the next step together with the rounding of the new initial data.

The final error radii are below 1e-33.

### A.3 Upper bound
Fix numbers b ≤ 0, ω_d ≥ 0, ω_r ≥ 0. The exact solution F̂ = Y + bV + ω_dD + ω_rP is enclosed. By bisection F̂' < 0 is verified on subcells that cover [N_c, 0] completely, ends included, and F̂(0) > 0. So F̂ is feasible and K ≤ U = 1 − F̂(0).

### A.4 Lower bound
For epochs N_j and weights μ_j ≥ 0, every F̂ obeys the identity

> 1 − F̂(0) = [1 − Y(0) + Σμ_jY'(N_j)] + b[Σμ_jV'(N_j) − V(0)] + ω_d[Σμ_jD'(N_j) − D(0)] + ω_r[Σμ_jP'(N_j) − P(0)] − Σμ_jF̂'(N_j).

If the bracket after b is ≤ 0 and those after ω_d and ω_r are ≥ 0 (all verified with intervals), each term after the first is ≥ 0 for a feasible F̂. Hence K ≥ L = 1 − Y(0) + Σμ_jY'(N_j).

**By-product.** For the minimiser 1 − F̂(0) = K ≤ U, so Σμ_j\|F̂'(N_j)\| ≤ U − L. This bounds F̂' at the chosen epochs; it does not show that F̂' vanishes there or anywhere else.

### A.5 Result
| History | K(1) in | K(2.33) in |
|---|---|---|
| DESI+CMB | [0.04646268895259, 0.04646268979255] | [0.06221151637527, 0.06221151713956] |
| +Pantheon+ | [0.01379862046651, 0.01379862134946] | [0.01676937650603, 0.01676937722853] |
| +Union3 | [0.02783721161410, 0.02783721247843] | [0.03598413031417, 0.03598413112726] |
| +DESY5 | [0.02098084380949, 0.02098084468289] | [0.02643008122910, 0.02643008206197] |

The trial numbers come from `configs/certificate_trials.json`. They were produced by floating-point code (`make_trials.py`). Any numbers that pass the checks give a valid bound.

## B. Complete histories on 0 < a ≤ 1
Construction: Sec. 7.3 of the manuscript. N₁ is the start of the transition (z ≈ 2.68), φ = F − 1.

| Domain | Argument |
|---|---|
| a → 0 up to N_s = N₁ − 6 (z ≈ 1484) | Radiation, dust and a constant, so φ = Cg with C < 0. Let ρ = g'/g; ρ' = −(ρ² + (h−1)ρ + 2h) and ρ → 4 as a → 0. **Upper barrier:** (ρ−4)' = −(ρ−4)(ρ+3+h) − (12+6h). With h ≥ −2, if ρ−4 were positive at some epoch it would grow at least like e^{−5N} backwards in time and could not tend to 0. **Lower barrier:** at ρ = 3.38, ρ' = −(8.0444 + 5.38h) > 0 for h ≤ −3/2, so ρ cannot fall below 3.38. h ≤ −3/2 holds where Ω_ra⁻⁴ ≥ 3X₀; this is verified at N_s and holds at all earlier times |
| N_s to N₁ | Both ends of [3.38, 4] are propagated with enclosed solutions (the map of ρ is monotone). ρ(N₁) is known to about 1e-12 |
| All of a → 0 to N₁ | F' = Cg' < 0 (Lemma 2 of the manuscript), R' = −9Ω_ma⁻³ < 0, and m ≤ (R/\|R'\|)·4\|φ₁\|/(1−\|φ₁\|) < 1 with a verified bound. R/\|R'\| = 1/3 + 4X₀a³/(3Ω_m) is largest at N₁ |
| Transition [N₁, N_c] and [N_c, 0], ends included | φ = φ₁(Y + ρ₁V) + P is enclosed. On every subcell: E > 0, R > 0, R' < 0, h < 0, F' < 0, F > 0 and RF' − R'F > 0. The last is equivalent to m < 1, that is M² > 0 |

φ₁ is one exact number, computed in integer arithmetic from the trial value `growing_mode_today` in `configs/certificate_trials.json` (r12, line 19). It is not rounded or varied afterwards. The saved numerical profiles agree with the enclosed solutions within 7e-10 (1338 rows each up to z ≈ 2.68).

| History | Group | f_R0 in | m below |
|---|---|---|---|
| DESI+CMB | fixed chain density | [-0.268698916904, -0.268698916903] | 0.24936 |
| +Pantheon+ | fixed chain density | [-0.155598987506, -0.155598987505] | 0.354959 |
| +Union3 | fixed chain density | [-0.209889859950, -0.209889859949] | 0.283798 |
| +DESY5 | fixed chain density | [-0.185441620466, -0.185441620465] | 0.311122 |
| DESI+CMB | adjusted density | [-0.064055469649, -0.064055469648] | 0.077865 |
| +Pantheon+ | adjusted density | [-0.019944423274, -0.019944423273] | 0.03919 |
| +Union3 | adjusted density | [-0.037522937367, -0.037522937366] | 0.058898 |
| +DESY5 | adjusted density | [-0.028691336749, -0.028691336748] | 0.050283 |

**Fixed chain density** and **adjusted density** are separate groups. Both are mathematical existence examples. Neither is a fit, observationally validated, or a fully viable cosmology. Not covered: data, linear growth, lensing, screening, a > 1.

## C. One extra fluid, w = −0.95
Same method with a fourth function for the source 3(1+w)a^{−3(1+w)} = 0.15a^{−0.15} and a fourth sign condition. Results in [matter_content.md](matter_content.md).

## D. Trusted components
1. The mathematics above and in the manuscript.
2. Arbitrary-precision integers and `fractions.Fraction` in Python.
3. `enclose.py` (about 175 lines), `r11`, `r12` and the `fluid` part of `r13`.
4. The computer and operating system.

**Not trusted, not needed for validity:** `mpmath` (only a guess for `ln`), NumPy, SciPy, the trial numbers, r02.

## E. Controls (`r14_controls.py`, `tests/test_final.py`, `tests/test_enclosures.py`)
| Control | Outcome |
|---|---|
| Multiplication, division and exp against 200-digit values, 20,000 random draws each | no violation |
| Polynomial range and folded product, 3000 random points | no violation |
| ΛCDM: exact solution F = 1 | enclosed, radius 9e-39 |
| Dust only: growing mode a^s, s = (5+√73)/4 | enclosed |
| Dust density multiplied by 0.999 or 0.9999999 | rejected; the second also with `python -O` |
| Models of E, E', E'', G, R, R' against rational brackets of the true values: pure dust and the CPL histories, all steps | contained |
| Original truncating sum put back into r11, r12, r13 | stopped with `NotCertified`, no output |
| r02: another method (global Chebyshev polynomial, Green identity) | L within 3e-12, U within 3e-13 |

## F. Status of the first certificate (`r02_certificate.py`)
**Historical numerical evidence, not a proof.** `mpmath` 1.3.0's interval `exp` misses the true value in rare cases (relative 2e-45), some bounds used ordinary rounding, and saved endpoints were rounded to nearest. The script, its outputs and its description are kept. The paper uses it only for contact redshifts and for the comparison with the grid programme.
