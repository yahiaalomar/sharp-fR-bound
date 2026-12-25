# Reproduction

Tested on Windows 11 with Python 3.13.5 and the versions in `requirements.txt`. Other platforms were not tested. Python 3.11 or newer is needed, because scipy 1.16.0 requires it. Run all commands from the repository root.

### Windows: use a short folder
The DESI folder names are long: a chain file has up to 172 characters below the repository. Windows normally allows 260 characters for the whole path. Put the repository in a short folder, for example:
```powershell
git clone https://github.com/yahiaalomar/sharp-fR-bound.git C:\fr
```
This matters only if you download the DESI chains (section 4).

### What needs the DESI chains
| Result of the paper | This repository alone | With the DESI chains |
|---|---|---|
| The 20 proofs; Tables 2, 3, 5, 7; Figures 1, 3, 4 | recomputed | |
| Table 6 | recomputed, with the saved chain mean and error of Ω_m h² | these two inputs |
| Table 4 and Figure 2 | redrawn from saved summaries | recomputed |
| Sec. 6.2: burn-in, priors, excluded rows, sample sizes, test rows | saved values only | recomputed |
| Sec. 7.2: 120 draws per combination | saved values only | recomputed |

## 1. Install and test
```
python -m pip install -r requirements.txt
python -m pytest -q tests
```
Expected: `145 passed`.

| Test file | Tests | Checks |
|---|---|---|
| `test_enclosures.py` | 36 | interval arithmetic and Taylor models contain the true values |
| `test_bound_rounding.py` | 37 | every bound printed in the paper is rounded in the safe direction |
| `test_console_output.py` | 35 | the proof scripts print exactly the values that they save |
| `test_chain_summary.py` | 2 | the chain summary keeps the entries of absent chains |
| `test_final.py` | 35 | consistency of results, tables, citations and references; false inputs are rejected |

`exact_reference.py` is a helper of the first one.

## 2. The 20 proofs
There are 8 enclosures of K (`r11`), 8 complete histories (`r12`) and 4 extra-fluid cases (`r13 ... fluid`). They need no DESI data. The commands write to a new folder `out`, so the saved results stay unchanged.

Bash:
```bash
mkdir out && cp results/final/r05_*.json results/final/profile_*.csv out/
export FR_FINAL_OUT="$PWD/out" PYTHONUTF8=1
for h in DESI+CMB +Pantheon+ +Union3 +DESY5; do
  for z in 1.0 2.33; do python -B scripts/final/r11_certificate.py $h $z; done
  for x in chain_density adjusted_density; do python -B scripts/final/r12_history_proof.py $h $x; done
  python -B scripts/final/r13_matter_content.py fluid $h
done
```
PowerShell:
```powershell
New-Item -ItemType Directory out | Out-Null
Copy-Item results/final/r05_*.json, results/final/profile_*.csv out
$env:FR_FINAL_OUT = (Resolve-Path out).Path; $env:PYTHONUTF8 = '1'
foreach ($h in 'DESI+CMB', '+Pantheon+', '+Union3', '+DESY5') {
  foreach ($z in '1.0', '2.33') { python -B scripts/final/r11_certificate.py $h $z }
  foreach ($x in 'chain_density', 'adjusted_density') { python -B scripts/final/r12_history_proof.py $h $x }
  python -B scripts/final/r13_matter_content.py fluid $h
}
```
Compare the certified values with the saved ones:
```
python -c "import json,glob,os;K=('lower','upper','printed_bracket','fR0_enclosure','Fprime_today_enclosure','max_m_upper','certified_lower','certified_upper');L=lambda f:json.load(open(f,encoding='utf-8'));P=[f for p in ('r11_*','r12_*','r13_fluid_*') for f in glob.glob('out/'+p)];print(len(P),'files,',sum(L(f).get(k)!=L('results/final/'+os.path.basename(f)).get(k) for f in P for k in K),'differences')"
```
Expected: `20 files, 0 differences`. Afterwards unset `FR_FINAL_OUT` and delete `out`.

## 3. The main command
```
python scripts/final/run_all.py --check
```
The command works in a temporary folder and compares the results and tables with the saved ones. What it recomputes depends on the DESI chains:

- **Recomputed without chain files:** the calculations that need no chain samples, including all 20 computer-assisted proofs. Their inputs from DESI are the published mean parameters. Only the density shifts, sound horizons and distances of the complete histories (Sec. 7) also use the chain means and errors of the matter density. These are read from `results/final/r07_growth.json` if the chains are absent.
- **Without processed chains, only rebuilt from saved summaries:** Table 4, Figure 2 and the numbers quoted for the chains (Sec. 6) and for random chain samples (Sec. 7). This does not verify them independently.
- **Recomputed only with processed chains (section 4):** the statistics of K, the checks on random rows and the random-sample results. The command reads the K values that `g2_posterior.py` has made. It does not itself compute K for every row; only the extra option `--recompute` repeats that calculation.
- **Further commands (section 4):** the effective sample sizes and the check of all 60 raw files.

Relative differences up to 1e-5 are allowed. Without `--check` it overwrites `results/final`, `paper/figures` and `paper/generated`. `--jobs N` sets the number of processes (default 4).

| Script in `scripts/final/` | Content |
|---|---|
| `r01_symbolic` | field equations and identities by computer algebra |
| `r02_certificate` | first enclosures of K; historical, not a proof |
| `r03_adversarial` | forward models, random models, dropped assumptions |
| `r04_early_time` | extrapolations to early times |
| `r05_complete_histories` | complete histories and their profiles |
| `r06_battye` | parameter B |
| `r07_growth` | quasi-static growth, sound horizon, density shift |
| `r08_desi` | statistics of K over the DESI chains |
| `r09_figures`, `r10_tables` | figures; tables and numbers of the paper |
| `r11_certificate`, `r12_history_proof`, `r13_matter_content fluid` | **the proofs** |
| `r13_matter_content` (other modes) | general matter source, neutrinos |
| `r14_controls` | wrong inputs must be rejected |
| `make_trials` | made the trial numbers in `configs/certificate_trials.json`; not part of the workflow |

## 4. With the DESI chains (optional)
The paper uses five combinations, 20 files. The commands download them from DESI, check the SHA-256 sums, convert the columns that are needed and compute K for every row (423,733 rows; 8 minutes on a 16-thread computer, longer on a smaller one).
```
python scripts/download_desi_chains.py raw/files
python scripts/stage2_final/g1_extract.py raw/files
python scripts/stage2_final/g2_posterior.py
python scripts/final/run_all.py --check
```
`run_all.py` then also runs the chain statistics, the independent check of random rows, the neutrino check and the 120 early-time draws. `run_all.py --raw raw/files` checks all 15 combinations; it needs `download_desi_chains.py raw/files --all` (60 files, about 1.2 GB), and `g1_extract.py` again.

### Effective sample sizes
The statement in Sec. 6.2 that the effective sample sizes exceed 5200 comes from a separate script:
```
python scripts/stage2_final/g3_summary.py
```
- It needs the output of `g2_posterior.py`. It estimates the autocorrelation time of K in each of the four chains, with the DESI weights written out as repeated steps, and adds the four effective sample sizes.
- It also computes medians and intervals of K. `r08_desi.py stats` computes these again by a second method, compares them, and copies the effective sample size from the saved summary. So `run_all.py` does **not** recompute the effective sample size; only this script does.
- Result: `results/stage2_final/g3_summary.json`, 30 entries for 15 combinations. With only the five combinations of the paper, 10 entries are recomputed and the other 20 keep their saved values. The file is written only if an entry changes.

## 5. Manuscript
```
cd paper
tectonic manuscript.tex
```
or `pdflatex`, `bibtex`, `pdflatex`, `pdflatex`. Only tectonic was tested. Every computed number in the text is `\val{key}` from `generated/numbers.tex`; an unknown key stops LaTeX.

## 6. File integrity
`MANIFEST.sha256` lists every file except itself:
```
sha256sum -c MANIFEST.sha256
```
Without `sha256sum`:
```
python -c "import hashlib;L=[l.rstrip('\n').split('  ',1) for l in open('MANIFEST.sha256',encoding='utf-8')];print(len(L),'files,',sum(hashlib.sha256(open(f,'rb').read()).hexdigest()!=h for h,f in L),'mismatches')"
```
