# Known limitations

**Scope of the result**
- K is a necessary amount of evolution. K < 1 does not make a model viable, and a large K does not exclude one.
- The theorem needs a known, smooth E(z), spatial flatness, minimally coupled matter with known redshift dependence and R' < 0. An unspecified fluid removes the bound.
- The application uses the CPL parametrisation. Another form that fits the same distances can give a different K.
- Data, linear growth, lensing and screening are not part of the proofs. Growth was estimated only in the quasi-static approximation.
- The complete histories are mathematical existence examples. They are not fits to data and not viable cosmologies.

**Status of the proofs**
- The computer-assisted proofs hold for exact decimal inputs and say nothing about the uncertainty of these inputs.
- They rest on the code in `enclose.py`, `r11`, `r12` and `r13` and on integer arithmetic in Python. No established interval library has been used to confirm them.
- No external person has reviewed the code or the proofs.

**Numerical results**
- K for the chains, medians, contact redshifts and all results not called proved are numerical.
- The chain results assume one neutrino eigenstate of 0.06 eV, two massless ones, a Fermi–Dirac distribution and N_eff = 3.044.
- CAMB was not run directly. The cosmic age computed here differs from the value in the chains by a constant offset of about 2×10⁻⁵, which is not explained.

**Reproduction**
- Tested only on Windows 11 with Python 3.13.5.
- The chain results need the DESI chains, which are external and not included.
