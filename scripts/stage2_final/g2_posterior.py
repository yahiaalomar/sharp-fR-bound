"""K(z_c) for EVERY row of a DESI chain (no thinning, no Gaussian approximation). usage: g2_posterior.py [dataset ...]
Exact K: free dust, radiation and massive-neutrino densities. Status per row and z_c: 0 ok, 1 R'>=0 somewhere on [0,z_c]
(theorem not applicable), 2 no admissible F exists. K is nan unless status 0."""
from _path import *; import numpy as np, time; from concurrent.futures import ProcessPoolExecutor
from designer_fr.kbound import *; ZC = (1., 2.33); D = ROOT/'data/desi_dr2'; P = OUT/'posterior'; P.mkdir(exist_ok=True)
def block(a):
    p, zc, n = a; N, y = basis(p, zc, n, nu=True); bad = (expansion(N, p, True)[2] >= 0).any(0); m = y.shape[-1]; K = np.full(m, np.nan); st = np.zeros(m, np.int8); x = np.zeros((m, 4)); st[bad] = 1
    for i in np.flatnonzero(~bad):
        k, v = lp(y[..., i])
        if np.isinf(k): st[i] = 2
        else: K[i] = k; x[i] = v
    return K, st, x
def pars(z, s=slice(None)): return dict(w0=z['w'][s], wa=z['wa'][s], Om=z['omegam'][s], h2=(z['omegamh2']/z['omegam'])[s])
def run(z, ex, zc, n=128, s=None, B=1500):
    p = pars(z, slice(None) if s is None else s); m = len(p['w0']); r = list(ex.map(block, [({k: v[i:i+B] for k, v in p.items()}, zc, n) for i in range(0, m, B)])); return [np.concatenate([q[j] for q in r]) for j in range(3)]
if __name__ == '__main__':
    names = sys.argv[1:] or [f.stem for f in sorted(D.glob('*.npz')) if not (P/f.name).exists()]
    with ProcessPoolExecutor(6) as ex:
        for k in names:
            t = time.time(); z = np.load(D/f'{k}.npz'); o = {}
            for zc in ZC: K, st, x = run(z, ex, zc); o[f'K{zc}'], o[f's{zc}'], o[f'wr{zc}'] = K.astype(np.float32), st, (x[:, 2] > 1e-9)
            np.savez_compressed(P/f'{k}.npz', weight=z['weight'].astype(np.int32), chain=z['chain'], **o); print(k, len(z['w']), f'{time.time()-t:.0f}s', flush=True)
