"""Raw DESI DR2 cobaya chains -> compact columns. usage: g1_extract.py RAW_DIR   (RAW_DIR contains cobaya/base_w_wa/<dataset>/)
Every raw file is checked against the SHA-256 list published by DESI before it is read. Nothing is thinned or reweighted."""
from _path import *; import numpy as np, hashlib
from concurrent.futures import ProcessPoolExecutor
CMB = 'planck2018-lowl-TT-clik_planck2018-lowl-EE-clik_planck-NPIPE-highl-CamSpec-TTTEEE'; L = '_planck-act-dr6-lensing'; PL = 'planck2018-lowl-TT-clik_planck2018-lowl-EE-clik_planck2018-highl-plik-TTTEEE'+L; HP = 'planck2018-lowl-TT-clik_planck2020-lollipop-lowlE_planck2020-hillipop-TTTEEE'+L
SETS = {'DESI+CMB': f'desi-bao-all_{CMB}{L}', 'DESI+CMB+Pantheon+': f'desi-bao-all_pantheonplus_{CMB}{L}', 'DESI+CMB+Union3': f'desi-bao-all_union3_{CMB}{L}', 'DESI+CMB+DESY5': f'desi-bao-all_desy5sn_{CMB}{L}',
        'DESI': 'desi-bao-all', 'DESI+Pantheon+': 'desi-bao-all_pantheonplus', 'DESI+Union3': 'desi-bao-all_union3', 'DESI+DESY5': 'desi-bao-all_desy5sn',
        'DESI+compressed CMB': 'desi-bao-all_CMB-compressed-theta-ombh2-ombch2', 'DESI+compressed CMB+DESY5': 'desi-bao-all_CMB-compressed-theta-ombh2-ombch2_desy5sn',
        'DESI+CMB(no lensing)': f'desi-bao-all_{CMB}', 'DESI+CMB(plik)': f'desi-bao-all_{PL}', 'DESI+CMB(plik)+DESY5': f'desi-bao-all_desy5sn_{PL}', 'DESI+CMB(HiLLiPoP)+DESY5': f'desi-bao-all_desy5sn_{HP}', 'DESI+CMB+DESY5(z>0.1)': f'desi-bao-all_desy5sn-zmin0.1_{CMB}{L}'}
COL = ['weight', 'w', 'wa', 'omegam', 'omegamh2', 'omegal', 'age', 'rdrag', 'chi2__BAO', 'chi2']
def read(f, want):
    raw = open(f, 'rb').read(); h = hashlib.sha256(raw).hexdigest()
    if h != want: return h, None
    head = raw[:raw.index(b'\n')].decode().lstrip('#').split(); ix = [head.index(c) for c in COL]
    return h, np.array([[l.split()[i] for i in ix] for l in raw.decode().splitlines()[1:]], float)
def one(a):
    k, d, raw, sums = a; out = []
    for i in (1, 2, 3, 4):
        r = f'cobaya/base_w_wa/{d}/chain.{i}.txt'; h, x = read(f'{raw}/{r}', sums[r])
        if sums[r] != h: return k, None, f'CHECKSUM MISMATCH {r}'
        out.append(np.c_[np.full(len(x), i), x])
    return k, np.vstack(out), None
if __name__ == '__main__':
    raw = sys.argv[1]; only = sys.argv[2:] or [k for k in SETS if not (ROOT/'data/desi_dr2'/(k.replace(' ', '_').replace('>', 'gt')+'.npz')).exists()]; sums = dict(reversed(l.split()) for l in open(f'{raw}/../sums.txt')); (ROOT/'data/desi_dr2').mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(4) as ex:
        for k, x, e in ex.map(one, [(k, SETS[k], raw, sums) for k in only if all(pathlib.Path(f'{raw}/cobaya/base_w_wa/{SETS[k]}/chain.{i}.txt').exists() for i in (1, 2, 3, 4))]):
            if e: print(k, e); continue
            np.savez_compressed(ROOT/'data/desi_dr2'/(k.replace(' ', '_').replace('>', 'gt')+'.npz'), chain=x[:, 0].astype(np.int8), **{c: x[:, i+1] for i, c in enumerate(COL)}); print(f'{k}: {len(x)} rows, total weight {x[:, 1].sum():.0f}, checksums OK')
