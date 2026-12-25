# Data sources and licences

## DESI DR2 cosmology chains (not included)
| | |
|---|---|
| Product | Cosmology chains of the DESI DR2 BAO analysis, model `base_w_wa`, files `chain.1.txt` to `chain.4.txt` |
| Official source | <https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params> |
| Papers to cite | DESI DR2 results II, Phys. Rev. D 112, 083515 (2025); DESI DR2 results I, Phys. Rev. D 112, 083514 (2025) |
| Licence | CC BY 4.0, according to <https://data.desi.lbl.gov/doc/acknowledgments/> |
| Checked | 25 December 2026 |

The licence statement covers the DESI data available through that website. The README in the chain folder has no licence statement of its own. For this reason no DESI file is copied here. The chains include likelihoods of other experiments (Planck, ACT, Pantheon+, Union3, DESY5), which the paper cites.

**Used by this work:** five data combinations. **Changes made:** columns selected, format converted, K computed for every row. This repository contains only summary statistics and checks computed by the author, and the SHA-256 sums published by DESI (`data/desi_dr2/SHA256_raw_chains.txt`).

## Mean parameters
The values of w₀, w_a and Ω_m in `configs/final.json` are the published means in Table V of DESI DR2 results II.

## Required acknowledgement
DESI asks that any use of its data includes this text:

> This research used data obtained with the Dark Energy Spectroscopic Instrument (DESI). DESI construction and operations is managed by the Lawrence Berkeley National Laboratory. This material is based upon work supported by the U.S. Department of Energy, Office of Science, Office of High-Energy Physics, under Contract No. DE–AC02–05CH11231, and by the National Energy Research Scientific Computing Center, a DOE Office of Science User Facility under the same contract. Additional support for DESI was provided by the U.S. National Science Foundation (NSF), Division of Astronomical Sciences under Contract No. AST-0950945 to the NSF's National Optical-Infrared Astronomy Research Laboratory; the Science and Technology Facilities Council of the United Kingdom; the Gordon and Betty Moore Foundation; the Heising-Simons Foundation; the French Alternative Energies and Atomic Energy Commission (CEA); the National Council of Humanities, Science and Technology of Mexico (CONAHCYT); the Ministry of Science and Innovation of Spain (MICINN), and by the DESI Member Institutions: www.desi.lbl.gov/collaborating-institutions. The DESI collaboration is honored to be permitted to conduct scientific research on I'oligam Du'ag (Kitt Peak), a mountain with particular significance to the Tohono O'odham Nation. Any opinions, findings, and conclusions or recommendations expressed in this material are those of the author(s) and do not necessarily reflect the views of the U.S. National Science Foundation, the U.S. Department of Energy, or any of the listed funding agencies.

DESI and its supporting institutions did not fund this work and do not endorse it.
