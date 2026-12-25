# Matter content: the general source, massive neutrinos, additional fluids

Script: `scripts/final/r13_matter_content.py` (`symbolic`, `neutrino`, `chains`, `fluid`). Internal verification only.

## 1. The equation for any conserved mixture (analytical)
Minimally coupled matter enters the field equations only through total ρ and p. In units of 3H₀²/κ², with s = 3(ρ+p) = −ρ':

> E F'' + (E'/2 − E) F' + E' F = −s, s = Σ_i Ω_i s_i(a).  (1)

Converse: define R + f by the 00 equation, L = RF − 6E(F+F') + 6ρ (units H₀²). Then (1) and ρ' = −s give L' = FR'. With R' < 0, L is a function of R with derivative F. No property of dust or radiation is used. Computer algebra confirms this, and it fails for a deliberately wrong source.

## 2. Extension of Theorem 1 (Proposition 1 of the manuscript)
**Assumptions.** (A1), (A3)–(A6), and instead of (A2):
- n species, minimally coupled and separately conserved;
- 3(ρ_i+p_i) = Ω_i s_i(a) with **known** continuous s_i and unknown constant amplitudes Ω_i ≥ 0;
- the s_i are linearly independent on every subinterval of positive length.

K_n is the minimum of 1 − F̂(0) over F̂'(N_c) ≤ 0, ω_i ≥ 0, F̂' ≤ 0, F̂(0) ≥ 0, with ω_i = Ω_i/F(z_c).

**Proof.**
- **(i) bound, (ii) dependence on E only, (iv) existence ⇔ K_n < 1.** Equation (1) is linear and homogeneous in (F, Ω_i). The arguments of Theorem 1 apply word for word. The sign of s_i is not used.
- **(iii) attained and sharp.** F̂ = Y + bV + Σω_iD_i. If bV + Σω_iD_i = 0, then b = 0 from the derivative at N_c, and Σω_is_i = 0 on I, so ω_i = 0. The map is injective, 0 ≤ F̂ ≤ 1 bounds the parameters, the constraints are closed, and a minimum exists. For K_n < 1 section 1 gives the f(R).
- **(v)** K_n = 0 ⇔ F̂ ≡ 1 feasible ⇔ E' = −Σω_is_i ⇔ E = Σω_iσ_i + const, σ_i' = −s_i.
- **(vi) monotone in z_c.** If the minimiser for z₂ had F̂(z₁) = 0, then F̂ ≡ 0 later, so Σω_is_i = 0 on that subinterval, all ω_i = 0, and F̂ ≡ 0 by uniqueness. This contradicts F̂(z₂) = 1. The rest is as before.
- **K_n ≤ K** if dust and radiation are among the species: set the other amplitudes to zero. ∎

## 3. Massive neutrinos
**Treatment in the chains** (their configuration files, all runs used): CAMB 1.5.4, one massive eigenstate, Σm_ν = 0.06 eV, N_eff = 3.044, the other two massless.

**Shape.** With y = m_νa/T_ν0 and ε = √(q²+y²):

> ρ_ν ∝ a⁻⁴∫q²ε/(e^q+1)dq,  s_ν ∝ a⁻⁴∫q²(3ε + q²/ε)/(e^q+1)dq.

- **Conserved.** ρ' = −3(ρ+p) holds for every q separately (computer algebra).
- **Known.** The shape depends only on m_ν/T_ν0. That ratio is fixed in the chains.
- **Independent of a⁻³ and a⁻⁴ on every subinterval.** g = a⁴s_ν is real-analytic for a > 0. If g = α + βa on a subinterval, the equality holds for all a > 0. The slope of g tends to 0 as a → 0, so β = 0; but g grows without limit, so it is not constant. ∎

So Proposition 1 applies exactly. **No approximation as dust or as radiation is made.** The radiation species is photons plus massless neutrinos, both ∝ a⁻⁴. Physically the massive amplitude is tied to that of the photons. It is left free, which can only lower K: the bound stays valid but may be slightly weaker than the best possible one.

**Does the engine use exactly this?** (numerical)
| Check | Result |
|---|---|
| Energy density and pressure against a separate quadrature | 4e-13 relative |
| ρ' = −3(ρ+p) by finite differences | 1e-7 |
| Basis functions against a separate integration with these sources | 3e-9 |
| ω_ν h² against CAMB's non-relativistic formula | 6.4486e-4 against 6.4483e-4 |
| 60 random f(R) models with dust, radiation and this neutrino | actual decrease always above K_3 |
| 200 random rows of each of the five chains, K recomputed | equal to the stored values within 4e-9 |

The stored chain values therefore already are K_3 of Proposition 1. They were not recomputed as a whole for this correction.

**Size of the effect** (numerical)
| Change | Effect on K |
|---|---|
| Neutrino column added at fixed E (1000 rows) | lowers K by at most 9.8e-6; zero in most rows |
| Neutrino counted as dust in E and in the source | at most 9.8e-6 |
| Mean histories with neutrino (h² = 0.46) against the dust + radiation histories of the certified table | +0.009% to +0.036% |

The mean histories of the certified table contain dust and radiation only. Theorem 1 applies to them without extension.

## 4. Additional fluids

### 4.1 Counterexample without (A2) (analytical)
Let E' ≤ 0 on I. Take f = −2Λ and one fluid ρ_X = E − const. It is conserved and has 3(ρ_X+p_X) = −E' ≥ 0. Equation (1) holds with F ≡ 1. The decrease of F is zero although K > 0.
- All assumptions except (A2) hold. **This shows that (A2) is needed.**
- **It is not a counterexample to Theorem 1**, because (A2) is violated. It is not one to Proposition 1 either: if the shape −E' is in the list of known species, K_n = 0 is the correct value.
- Strict f_RR > 0 does not restore a bound. F = 1 − ε(N − N_c) needs s = −E' + O(ε). Where −E' > 0 this stays positive for small ε.
- E' < 0 on 0 ≤ z ≤ 2.33 is proved for the four mean histories.

### 4.2 When a generalized bound exists
- **Finite list of prescribed shapes:** Proposition 1. K_n > 0 exactly when −E' is not a non-negative combination of the shapes.
- **Unknown w(a) with ρ+p ≥ 0:** no positive bound if E' ≤ 0 (4.1).
- **Continuous families of w, couplings, curvature:** not analysed. No claim is made.

### 4.3 Fluid with w = −0.95 and free amplitude, K(2.33): **proved**
| History | Enclosure | Without the fluid |
|---|---|---|
| DESI+CMB | [0.011535134633, 0.011535137849] | 0.0622 |
| +Pantheon+ | [0.004944872325, 0.004944874591] | 0.0168 |
| +Union3 | [0.008158653230, 0.008158655803] | 0.0360 |
| +DESY5 | [0.006677003019, 0.006677005268] | 0.0264 |

For DESI+CMB this confirms the earlier value 0.012 and turns it from a numerical into a proved one.

### 4.4 Other constant w (**numerical, not proved**)
| w | DESI+CMB | +Pantheon+ | +Union3 | +DESY5 |
|---|---|---|---|---|
| −1.2 | 0.0622 | 0.0168 | 0.0360 | 0.0264 |
| −1.05 | 0.0622 | 0.0168 | 0.0360 | 0.0264 |
| −0.95 | 0.0115 | 0.0049 | 0.0082 | 0.0067 |
| −0.9 | 0.0122 | 0.0051 | 0.0085 | 0.0070 |
| −0.8 | 0.0136 | 0.0055 | 0.0093 | 0.0075 |
| −0.5 | 0.0226 | 0.0066 | 0.0116 | 0.0093 |
| −1/3 | 0.0325 | 0.0072 | 0.0146 | 0.0102 |
| 1.0 | 0.0622 | 0.0168 | 0.0360 | 0.0264 |

The main theorem stays with dust and radiation. The paper uses Proposition 1 for the neutrino and prints only the proved w = −0.95 row.
