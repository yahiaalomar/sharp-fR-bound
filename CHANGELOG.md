# Changelog

## 1.0.0 (2026-12-25)
First public version. All calculations, configurations and saved results are identical to those of the verified version of the private research repository (commit `008802399120f6eaddb8f9e922c9be51404fcbd1`).

Differences from that version:
- only the files that the paper needs; console logs whose numbers are all in the result files are left out;
- manuscript with author information, declarations and journal layout, moved to `paper/manuscript.tex`; two test files point to the new location;
- links in `docs/certificate_K.md` adapted; other documentation written for this repository;
- new helper `scripts/download_desi_chains.py`;
- `scripts/stage2_final/g3_summary.py` keeps the saved entries of chains that are not present; before, it dropped them. No formula and no saved value changed. New test: `tests/test_chain_summary.py`;
- `scripts/final/run_all.py`: the option `--raw raw/files` stopped on Windows, because the path became part of a log file name. One line changed; no calculation and no result is affected;
- `docs/reproduction.md`: Python 3.11 or newer, short folder on Windows, effective sample sizes, list of results that need the DESI chains;
- missing `https://` added behind the link to the DESI institutions in the paper;
- bibliography checked and updated to the journal records (`paper/references.bib`); one withdrawn preprint removed;
- Table 1 of the paper: the constraint of Brax et al. is now stated as in their Eq. (33);
- three kinds of terms with separate scopes, see `LICENSE`; `CITATION.cff` and `.zenodo.json` name no overall licence.
