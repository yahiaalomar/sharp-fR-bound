"""Confrontation with arXiv:2601.06949: evolve its two best-fit models (Table 'Best fits') and test Theorem K on them.
f(R) in units m^2=kappa^2 rho_m0/3, c=2Lambda/m^2=6 Om_Lambda/Om_m; the inflationary R^2 term is negligible here."""
from _path import *; import numpy as np; from designer_fr.forward import evolve, HuSawicki; from designer_fr.background import Tabulated; from designer_fr.kbound import *
from scipy.integrate import solve_ivp; from scipy.interpolate import make_interp_spline
class Log:
    def __init__(s, al, g, OL, Om): s.al, s.g, s.c = al, g, 6*OL/Om; s.name = f'log model alpha={al} gamma={g}'
    def l(s, R): return 1+s.g*np.log(s.al*R/s.c)
    def f(s, R): return -s.c*(1-1/s.l(R))
    def f1(s, R): return -s.c*s.g/(R*s.l(R)**2)
    def f2(s, R): l = s.l(R); return s.c*s.g*(l+2*s.g)/(R**2*l**3)
class Exp:
    def __init__(s, e, OL, Om): s.e, s.c = e, 6*OL/Om; s.name = f'exp model beta=1 epsilon={e}'
    def f(s, R): return R*np.expm1(s.e*s.c/R)-(1+s.e)*s.c
    def f1(s, R): x = s.e*s.c/R; return (1-x)*np.exp(x)-1
    def f2(s, R): x = s.e*s.c/R; return x*x/R*np.exp(x)
def K_tab(N, E, Or, z):
    """engine LP on a tabulated E(N): same columns, scipy integration"""
    sp = make_interp_spline(N, np.log(E), k=5); d = sp.derivative(); G = np.linspace(-np.log(1+z), 0, 257)
    def rhs(x, y):
        h = d(x)/2; Ei = np.exp(sp(x)); o = []
        for i, s in enumerate((0, 0, -3*np.exp(-3*x)/Ei, -4*np.exp(-4*x)/Ei)): o += [y[2*i+1], -(h-1)*y[2*i+1]-2*h*y[2*i]+s]
        return o
    return lp(solve_ivp(rhs, (G[0], 0), [1, 0, 0, 1, 0, 0, 0, 0], t_eval=G, rtol=1e-10, atol=1e-12, method='DOP853').y.T.reshape(257, 4, 2))[0]
def run(M, zi, rt):
    r = evolve(M, zi=zi, r=2.9656e-4, rtol=rt); N, F = r['N'], 1+r['phi']; de = r['E']-r['Om']*np.exp(-3*N)-r['Or']*np.exp(-4*N); w = -1-np.gradient(np.log(de), N)/3; q = r['R']*r['fRR']/F
    print(f"{M.name}: Om_m0={r['Om']:.4f} w(0)={w[-2]:.3f} |f_R0|={-r['phi'][-1]:.4f} min F={F.min():.3f} f_RR>0:{bool((r['fRR']>0).all())} R'<0:{bool((r['R1']<0).all())} R f_RR/F today={q[-1]:.2f} (M^2>0 needs <1), max={q.max():.2f}")
    for z in (.5, 1., 2.33): i = np.argmin(abs(N+np.log(1+z))); K = K_tab(N, r['E'], r['Or'], z); drop = 1-F[-1]/np.interp(-np.log(1+z), N, F); print(f"   zc={z}: actual drop 1-F0/F(zc) = {drop:.5f}, K = {K:.5f}, satisfied {bool(drop >= K-1e-6)}, ratio {drop/K:.1f}")
if __name__ == '__main__':
    import sys
    if sys.argv[1] == 'log': run(Log(.80, 1.483, .625, .3213), 8, 1e-8)
    if sys.argv[1] == 'exp': run(Exp(1.02, .629, .3212), 8, 1e-8)
    if sys.argv[1] == 'hs': run(HuSawicki(1, -.05), 10, 1e-9)
