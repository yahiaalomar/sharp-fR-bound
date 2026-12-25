"""Download the public DESI DR2 chains that the paper uses and check their SHA-256 sums.
usage: python scripts/download_desi_chains.py DIR [--all] [--list]
DIR gets cobaya/base_w_wa/<combination>/chain.[1-4].txt, and the checksum list is copied to DIR/../sums.txt, where g1_extract.py expects it.
Default: the five combinations of the paper. --all: all 15. --list: only print the addresses. Licence and acknowledgement: docs/data_sources.md"""
import sys, pathlib, hashlib, shutil, urllib.request
ROOT = pathlib.Path(__file__).resolve().parents[1]; SUMS = ROOT/'data/desi_dr2/SHA256_raw_chains.txt'; URL = 'https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/'
CMB = 'planck2018-lowl-TT-clik_planck2018-lowl-EE-clik_planck-NPIPE-highl-CamSpec-TTTEEE_planck-act-dr6-lensing'
USED = {f'desi-bao-all_{s}{CMB}' for s in ('', 'pantheonplus_', 'union3_', 'desy5sn_', 'desy5sn-zmin0.1_')}
def main(argv):
    names = [a for a in argv if not a.startswith('--')]
    if len(names) != 1: sys.exit(__doc__)
    jobs = [l.split() for l in SUMS.read_text(encoding='utf-8').splitlines()]; jobs = [(h, f) for h, f in jobs if '--all' in argv or f.split('/')[2] in USED]
    if '--list' in argv: print('\n'.join(URL+f for _, f in jobs)); return
    base = pathlib.Path(names[0]).resolve(); base.mkdir(parents=True, exist_ok=True); shutil.copy(SUMS, base.parent/'sums.txt')
    for h, f in jobs:
        p = base/f; ok = lambda q: hashlib.sha256(q.read_bytes()).hexdigest() == h
        if p.exists() and ok(p): print('present', f); continue
        p.parent.mkdir(parents=True, exist_ok=True); part = p.with_suffix('.part')
        with urllib.request.urlopen(URL+f, timeout=60) as r, open(part, 'wb') as o: shutil.copyfileobj(r, o)
        if not ok(part): part.unlink(); sys.exit(f'CHECKSUM MISMATCH {f}')
        part.replace(p); print('ok     ', f, flush=True)
if __name__ == '__main__': main(sys.argv[1:])
