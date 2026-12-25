"""Weighted posterior summary of K. Credible intervals are equal-tailed; every row carries its DESI weight. 95% UL/HPD are not quoted.
Also: split by chain (convergence), effective number of samples, grid test on a subset, effect of the old fixed-Omega_r value.
The effective sample sizes N_eff quoted in the paper come from this script; r08_desi.py copies them from the saved summary.
Data sets without a file in results/stage2_final/posterior keep their saved entries. The file is written only if an entry changes."""
from _path import *; import numpy as np; P = OUT/'posterior'
ORDER = ['DESI+CMB', 'DESI+CMB+Pantheon+', 'DESI+CMB+Union3', 'DESI+CMB+DESY5', 'DESI', 'DESI+Pantheon+', 'DESI+Union3', 'DESI+DESY5', 'DESI+compressed_CMB', 'DESI+compressed_CMB+DESY5', 'DESI+CMB(no_lensing)', 'DESI+CMB(plik)', 'DESI+CMB(plik)+DESY5', 'DESI+CMB(HiLLiPoP)+DESY5', 'DESI+CMB+DESY5(zgt0.1)']
def wq(x, w, q): o = np.argsort(x); c = np.cumsum(w[o])-w[o]/2; return np.interp(np.array(q)*w.sum(), c, x[o])
Q = [.5, .16, .84, .025, .975]
def neff(x, w):
    """integrated autocorrelation time with weights expanded to unit steps"""
    s = np.repeat(x, w); s = s-s.mean(); n = len(s); f = np.fft.rfft(s, 2*n); r = np.fft.irfft(abs(f)**2)[:n]; r = r/r[0]; t = 2*np.cumsum(r)-1; m = np.argmax(np.arange(n) > 5*t); return n/t[m]
if __name__ == '__main__':
    J = {}
    print(f"{'dataset':28s} zc    median  68% interval        95% interval        P(K>0.005) P(K>0.01)  R'>=0   no F   | median by chain, max shift/sigma | N_eff")
    for k in ORDER:
        if not (P/f'{k}.npz').exists(): print(f'{k:28s} not available, saved entries kept'); continue
        r = np.load(P/f'{k}.npz'); w = r['weight'].astype(int)
        for zc in (1., 2.33):
            K, st = r[f'K{zc}'].astype(float), r[f's{zc}']; W = w.sum(); g = st == 0; q = wq(K[g], w[g], Q); m = [wq(K[g & (r['chain'] == c)], w[g & (r['chain'] == c)], [.5])[0] for c in (1, 2, 3, 4)]; sg = (q[2]-q[1])/2
            ne = sum(neff(np.where(g, K, q[0])[r['chain'] == c], w[r['chain'] == c]) for c in (1, 2, 3, 4)); p5, p10 = [w[g & (K > t)].sum()/w[g].sum() for t in (.005, .01)]
            J[f'{k}|{zc}'] = dict(median=q[0], lo68=q[1], hi68=q[2], lo95=q[3], hi95=q[4], P_gt_0005=p5, P_gt_001=p10, frac_R1=w[st == 1].sum()/W, frac_noF=w[st == 2].sum()/W, frac_wrad=float(w[g & r[f'wr{zc}']].sum()/w[g].sum()), rows=len(w), weight=int(W), neff=ne, chain_medians=m)
            print(f"{k:28s} {zc:4} {q[0]:.4f}  [{q[1]:.4f}, {q[2]:.4f}]  [{q[3]:.4f}, {q[4]:.4f}]  {p5:9.4f} {p10:9.4f}  {w[st==1].sum()/W:.1e} {w[st==2].sum()/W:.1e} | {' '.join(f'{x:.4f}' for x in m)}  {(max(m)-min(m))/sg:.2f} | {ne:.0f}")
    f = OUT/'g3_summary.json'; old = json.load(open(f)) if f.exists() else {}; new = {n: J.get(n, old.get(n)) for k in ORDER for n in (f'{k}|1.0', f'{k}|2.33') if n in J or n in old}
    if new != old:
        with open(f, 'w') as o: json.dump(new, o, indent=1)
    print(f"{len(J)} entries computed, {len(new)-len(J)} kept, file {'written' if new != old else 'unchanged'}")
