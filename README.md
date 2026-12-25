# How much must f_R change?
**A sharp finite-interval bound for metric f(R) gravity**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25622137.svg)](https://doi.org/10.5281/zenodo.25622137)

Code, computer-assisted proofs and numerical results for the paper

> Yahia Al-Omar, *How much must f_R change? A sharp finite-interval bound for metric f(R) gravity from the expansion history, applied to DESI DR2* (2026). Preprint: [paper/manuscript.pdf](paper/manuscript.pdf)

Contents: [Overview](#overview) · [Quick start](#quick-start) · [Reproducing the results](#reproducing-the-results) · [Repository contents](#repository-contents) · [Proved and numerical results](#proved-and-numerical-results) · [Data](#data-sources) · [Licences](#licences) · [Citation](#citation) · [Limitations](#limitations)

## Overview
**Question.** In metric f(R) gravity, an expansion history that differs from that of matter, radiation and a cosmological constant forces F = 1 + f_R to change with time. How small can this change be, if the expansion is known only up to a redshift z_c?

**Result.** For conserved dust and radiation with unknown densities, and with F > 0, f_RR ≥ 0 and R′ < 0, the least fractional decrease of F between z_c and today is a number K(z_c).
- K is the value of a linear programme. It needs no value of the matter density and no assumption about redshifts above z_c.
- The bound is sharp: an actual f(R) on the interval attains it.

**Application.** For the four mean expansion histories of DESI DR2 (CPL form), F must decrease by at least 1.67% to 6.22% between z = 2.33 and today, depending on the history. These four lower bounds are proved by computer. K is also evaluated numerically for every sample of the public DESI chains.

**Interpretation.** K is a property of an expansion history. It is not an f(R) posterior, not a detection of modified gravity and not an observational exclusion of f(R).

This repository reproduces the proofs, tables, figures and numbers of the paper. The results for the DESI chains also need public files from DESI, see [below](#reproducing-the-results).

## Requirements
- **Python 3.11, 3.12 or 3.13.** Tested only with Python 3.13.5 on Windows 11. The pinned scipy 1.16.0 needs at least 3.11.
- **Packages** (exact versions in [requirements.txt](requirements.txt)): numpy 2.2.6, scipy 1.16.0, sympy 1.13.3, mpmath 1.3.0, matplotlib 3.10.3, pytest 9.2.0.
- **Windows:** if you want to download the DESI chains, use a short folder such as `C:\fr`, because the DESI file names are long ([details](docs/reproduction.md#windows-use-a-short-folder)).
- LaTeX is needed only to rebuild the manuscript.

## Quick start
```
git clone https://github.com/yahiaalomar/sharp-fR-bound.git
cd sharp-fR-bound
python -m pip install -r requirements.txt
python -m pytest -q tests
python scripts/final/run_all.py --check
```
| Command | Time | Expected end of the output |
|---|---|---|
| tests | about 1 minute | `145 passed` |
| `run_all.py --check` | a few minutes | `ALL STEPS SUCCEEDED` |

`run_all.py --check` works in a temporary folder and compares its results with the saved ones. It changes no file.
- **It does:** repeat all 20 computer-assisted proofs and the other calculations that need no chain samples.
- **It does not:** compute K for every chain row, compute the effective sample sizes, or check the raw DESI files.
- **Without the DESI chains** it says so at the start and uses saved summaries for the chain results.

## Reproducing the results
### Workflow A: without the DESI chains
The quick start is all you need.

| Part of the paper | What happens |
|---|---|
| The 20 proofs; Tables 2, 3, 5, 7; Figures 1, 3, 4 | recomputed and compared |
| Table 6 | recomputed; the density shifts use the saved chain mean and error of the matter density |
| Table 4, Figure 2 and the numbers quoted for the chains | only rebuilt from saved summaries. **This does not verify them independently** |

Without `--check` the command writes new results, figures and tables into `results/final/`, `paper/figures/` and `paper/generated/`.

### Workflow B: with the original DESI chains
```
python scripts/download_desi_chains.py raw/files
python scripts/stage2_final/g1_extract.py raw/files
python scripts/stage2_final/g2_posterior.py
python scripts/final/run_all.py --check
```
1. Downloads 20 files (about 0.4 GB) from the official DESI server and checks their SHA-256 sums.
2. Converts the columns that are needed, without thinning or reweighting.
3. Computes K for each of the 423,733 rows at two redshifts. This took 8 minutes on a 16-thread computer and can take much longer on a smaller one.
4. Repeats the statistics, the checks on random rows and the results for random chain samples, and compares them with the saved ones. It reads the K values of step 3.

Further commands:

| Purpose | Command |
|---|---|
| Effective sample sizes | `python scripts/stage2_final/g3_summary.py` |
| K for all rows a second time, compared with step 3 | `python scripts/final/run_all.py --check --recompute` |
| Check of all 60 raw files (15 data combinations, about 1.2 GB) | `python scripts/download_desi_chains.py raw/files --all`, then `g1_extract.py` as above, then `python scripts/final/run_all.py --check --raw raw/files` |

The chains themselves are a product of the DESI Collaboration. Their sampling is not repeated here. More detail on all steps: [docs/reproduction.md](docs/reproduction.md).

## Repository contents
| Path | Content |
|---|---|
| [`scripts/final/`](scripts/final) | the calculations of the paper; `run_all.py` is the main command, `r11`, `r12` and `r13` contain the proofs |
| [`scripts/stage2_final/`](scripts/stage2_final) | conversion of the DESI chains, K for every row, effective sample sizes |
| [`scripts/download_desi_chains.py`](scripts/download_desi_chains.py) | download of the chains from DESI |
| [`src/designer_fr/`](src/designer_fr) | numerical engine used by the scripts |
| [`configs/`](configs) | input parameters and trial numbers of the proofs |
| [`results/final/`](results/final) | saved results, one file per calculation; `logs/` holds checks that have no result file |
| [`results/stage2_final/`](results/stage2_final) | summary of K for the DESI chains |
| [`data/`](data) | checksums and instructions; no DESI data |
| [`tests/`](tests) | regression tests |
| [`docs/`](docs) | [reproduction](docs/reproduction.md), [methodology](docs/methodology.md), [derivation of the proofs](docs/certificate_K.md), [matter content](docs/matter_content.md), [data sources](docs/data_sources.md), [limitations](docs/limitations.md) |
| [`paper/`](paper) | manuscript, bibliography, `figures/`, and `generated/` with the tables and numbers of the text |

`MANIFEST.sha256` lists the checksum of every file.

## Proved and numerical results
| Result | Status | Files in `results/final/` |
|---|---|---|
| K(1) and K(2.33) for the four DESI mean histories, 8 cases | **proved** by computer (interval arithmetic) | `r11_*.json` |
| F > 0, f_RR > 0, M² > 0, F′ < 0, R′ < 0 and an upper bound on m, for 8 complete histories, 0 < a ≤ 1 | **proved** by computer | `r12_*.json` |
| K(2.33) with one extra fluid, w = −0.95, 4 cases | **proved** by computer | `r13_fluid_*.json`: fields `certified_*` |
| K for the DESI chains: medians and intervals | numerical | `r08_*.json` |
| Early-time table, parameter B, growth, matter-density shift, min F and max m of the saved profiles | numerical | `r04`–`r07`, `profile_*.csv` |
| First enclosures of K | numerical, **historical, not a proof** | `r02_*.json` |

The analytic theorem and its proof are in Sec. 3 of the paper.

One proof alone, for example K(2.33) for DESI+CMB+Union3: `python scripts/final/r11_certificate.py "+Union3" 2.33`. It overwrites its saved file. All 20 proofs with output to a separate folder: [docs/reproduction.md](docs/reproduction.md#2-the-20-proofs).

## Data sources
The DESI DR2 cosmology chains (`base_w_wa`) come from the DESI Collaboration: <https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params>. **The chain files are not included in this repository.** It contains only the published checksums and summary results computed by the author. Terms, papers to cite and the acknowledgement that DESI asks for: [docs/data_sources.md](docs/data_sources.md).

## Licences
No single licence covers the whole repository. The file [LICENSE](LICENSE) gives the exact scope of each.

| Material | Terms |
|---|---|
| Code and setup: `src/`, `scripts/`, `tests/`, `configs/`, `requirements.txt`, `.gitignore`, `.gitattributes` | MIT, [full text](LICENSE-MIT.txt) |
| The author's numerical results and derived data: `results/` | CC BY 4.0, [full text](LICENSE-CC-BY-4.0.txt) |
| Documentation and metadata: `docs/`, `data/`, this file, `CHANGELOG.md`, `CITATION.cff`, `.zenodo.json`, `MANIFEST.sha256` | CC BY 4.0, except the texts taken from DESI |
| Manuscript, bibliography, figures and tables: `paper/` | © 2026 Yahia Al-Omar, all rights reserved. Public as a preprint; no exclusive licence has been granted |
| DESI data | not included and not licensed here |

`CITATION.cff` and `.zenodo.json` name no overall licence, because these files cannot express separate scopes. The Zenodo record lists the three kinds of terms.

## Citation
Please cite the paper and this archive:

> Y. Al-Omar, *How much must f_R change? A sharp finite-interval bound for metric f(R) gravity from the expansion history, applied to DESI DR2*, preprint (2026). The paper has no DOI of its own yet.

> Y. Al-Omar, *How much must f_R change? Code and results for a sharp finite-interval bound for metric f(R) gravity*, version 1.0.0, Zenodo (2026). https://doi.org/10.5281/zenodo.25622137

If you use the chain results, also cite DESI DR2 results II, Phys. Rev. D 112, 083515 (2025), and include the [DESI acknowledgement](docs/data_sources.md#required-acknowledgement).

## Limitations
- Tested on one system only: Windows 11 with Python 3.13.5.
- The chain results cannot be verified without the DESI files (Workflow B).
- The proofs hold for exact input parameters and rest on the code of this repository. No external person has reviewed the code or the proofs.
- The bound needs the assumptions of the theorem. The complete histories in the paper are mathematical examples, not fits to data.

Full list: [docs/limitations.md](docs/limitations.md).

## Author
Yahia Al-Omar, Department of Physics, Faculty of Sciences, Damascus University, Damascus, Syria. ORCID [0009-0009-0045-4129](https://orcid.org/0009-0009-0045-4129), yahia.alomar@damascusuniversity.edu.sy

The author received no external grant, research funding or institutional financial support for this work. The author declares no conflict of interest. The use of AI-assisted tools is stated in the Acknowledgements and in Sec. 5 of the paper.
