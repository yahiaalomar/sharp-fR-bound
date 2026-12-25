"""B = -f_R'/[eps_H(1+f_R)] = F'/(hF) of Battye, Bolliet & Pace (arXiv:1712.05976, Eq. 17). Four DIFFERENT quantities are kept apart:
(1) least possible max_[0,z_c] B over all admissible F on the interval; (2) the floor -2 ln(1-K)/ln[E(z_c)/E(0)] implied by K alone;
(3) B_0 of the K-minimiser; (4) B_0 of the solutions with f_R->0 for CPL at all z (from r04). Two independent methods for (1)."""
from _path import *; import numpy as np; from numpy.polynomial import chebyshev as ch; from scipy.optimize import linprog; from r03_adversarial import rk, cpl
def coll(p, zc, n=26, m=400):
    ac = 1/(1+zc); c, H = (1+ac)/2, (1-ac)/2; d1 = np.array([np.r_[ch.chebder(e), 0][:n+1] for e in np.eye(n+1)]).T; bg = cpl(*p)
    def ev(x): a = c+H*x; T = ch.chebvander(x, n); T1 = T@d1/H; T2 = T1@d1; return a, T, a[:, None]*T1, a[:, None]*T1+a[:, None]**2*(T@d1@d1/H**2)
    a, T, F1, F2 = ev(-np.cos(np.pi*(2*np.arange(n-1)+1)/(2*(n-1)))); E, E1, _ = bg(np.log(a)); h = (E1/2/E)[:, None]; A = np.c_[F2+(h-1)*F1+2*h*T, 3*a**-3/E, 4*a**-4/E]; A = np.vstack([A, np.r_[ev(np.array([-1.]))[1][0], 0, 0]])
    a, T, F1, _ = ev(-np.cos(np.linspace(0, np.pi, m))); E, E1, _ = bg(np.log(a)); return A, np.r_[np.zeros(n-1), 1.], T, F1, (E1/2/E)[:, None], n
def least_coll(S, it=18):
    A, b, T, F1, h, n = S; Z = np.zeros((len(T), 2)); lo, hi = 0., 1.
    for _ in range(it):
        x = (lo+hi)/2; U = np.vstack([np.c_[F1, Z], np.c_[x*h*T-F1, Z], np.c_[-T[-1:], Z[:1]]]); ok = linprog(np.zeros(n+3), A_ub=U, b_ub=np.zeros(len(U)), A_eq=A, b_eq=b, bounds=[(None, None)]*(n+1)+[(0, None)]*2, method='highs-ipm').status == 0; lo, hi = (lo, x) if ok else (x, hi)
    return hi
def least_shoot(Y, Y1, h, it=26):
    lo, hi = 0., 1.; h = h[:, None]
    for _ in range(it):
        x = (lo+hi)/2; G = x*h*Y-Y1; U = np.vstack([Y1[:, 1:], G[:, 1:], -Y[-1:, 1:]]); b = np.r_[-Y1[:, 0], -G[:, 0], Y[-1, 0]]; r = abs(U).max(1); ok = linprog(np.zeros(3), A_ub=U/r[:, None], b_ub=b/r, bounds=[(None, 0), (0, None), (0, None)], method='highs').status == 0; lo, hi = (lo, x) if ok else (x, hi)
    return hi
from designer_fr.kbound import lp
rows = []
for k, p in DESI.items():
    t = load('r04_table_'+k.strip('+').replace('+', '_')); full = next(r for r in t if r['case'] == 'CPL at all z')
    for zc in (1., 2.33):
        N, E, E1, E2, Y, Y1 = rk(-np.log(1+zc), cpl(*p)); h = E1/2/E; K, x = lp(np.stack([Y, Y1], 2)); F, F1 = Y[:, 0]+Y[:, 1:]@x, Y1[:, 0]+Y1[:, 1:]@x; B = F1/(h*F); tr = lambda v: float(((v[1:]+v[:-1])/2*np.diff(N)).sum())
        a, b = least_coll(coll(p, zc)), least_shoot(Y, Y1, h); floor = -2*np.log(1-K)/np.log(E[0]/E[-1]); i1, i2 = tr(-h*B), tr(-h)
        r = dict(history=k, zc=zc, K=float(K), least_max_B=float(b), least_max_B_collocation=float(a), floor_from_K=float(floor), max_B_of_K_minimiser=float(B.max()), B0_of_K_minimiser=float(B[-1]), int_epsB=i1, lnF_ratio=float(-np.log(F[-1])), int_eps=i2, half_lnE_ratio=float(np.log(E[0]/E[-1])/2), B0_CPL_all_z=full['B0'], F1_today_CPL_all_z=full['F1_today']); rows.append(r)
        assert abs(a-b) < 3e-4 and b >= floor and abs(i1-r['lnF_ratio']) < 1e-5 and abs(i2-r['half_lnE_ratio']) < 1e-4
        print(f"{k:11s} z_c={zc:4}: least max B {b:.4f} (collocation {a:.4f}) >= floor {floor:.4f}; K-minimiser: max B {B.max():.3f}, B_0 {abs(B[-1]):.0e}; identities ln F ratio {r['lnF_ratio']:.6f} = {i1:.6f}, int eps_H {i2:.5f} = {r['half_lnE_ratio']:.5f} | CPL at all z, f_R->0: B_0 = {full['B0']:.2f}")
save('r06_battye', rows)
