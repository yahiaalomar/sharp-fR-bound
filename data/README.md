# Data

No DESI data are included. This folder holds:

| File | Content |
|---|---|
| `desi_dr2/SHA256_raw_chains.txt` | SHA-256 sums of the 60 raw chain files, as published by DESI |
| `desi_dr2/SHA256_compact_chains.txt` | SHA-256 sums of the 15 compact files used by the author. For information: a new conversion holds the same numbers but can have other sums, because compressed files depend on the software |

The compact files `desi_dr2/<combination>.npz` are created by `scripts/stage2_final/g1_extract.py`. How to get the chains: [docs/reproduction.md](../docs/reproduction.md), section 4. Source, licence and required acknowledgement: [docs/data_sources.md](../docs/data_sources.md).
