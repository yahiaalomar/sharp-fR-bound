"""Attempts to break Theorem K. (a) f(R) models evolved forward from their Lagrangian, history unknown in advance. (b) random smooth non-CPL histories
with random admissible F. (c) each assumption dropped in turn: does the inequality fail, i.e. is the assumption needed? (d) equality case, monotonicity,
K = infinity. (e) does adding M^2>0 change K?   usage: r03_adversarial.py models|random|drop|misc"""
from _path import *; import numpy as np; from scipy.optimize import linprog; from designer_fr.kbound import basis, lp, expansion
HO = dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10)
def rk(Nc, bg, n=400):
    """columns (1,0), (0,1), dust, radiation for an arbitrary history bg(N)->(E,E1,E2)"""
    G = np.linspace(Nc, 0, 2*n+1); E, E1, E2 = bg(G); h = E1/2/E; dt = G[2]-G[0]; S = np.zeros((2*n+1, 4)); S[:, 2] = -3*np.exp(-3*G)/E; S[:, 3] = -4*np.exp(-4*G)/E
    f = lambda i, y: np.array([y[1], -(h[i]-1)*y[1]-2*h[i]*y[0]+S[i]]); y = np.array([[1., 0, 0, 0], [0, 1., 0, 0]]); o = [y]
    for k in range(n): i = 2*k; a = f(i, y); b = f(i+1, y+dt/2*a); c = f(i+1, y+dt/2*b); d = f(i+2, y+dt*c); y = y+dt/6*(a+2*b+2*c+d); o.append(y)
    o = np.array(o); return G[::2], E[::2], E1[::2], E2[::2], o[:, 0], o[:, 1]
def solve(Y, Y1, sign=None, free=(), m_ratio=None, extra=None):
    """min 1-F(0). sign: required sign pattern of F' (default F'<=0); free: indices of (b, w_d, w_r) without sign limits; m_ratio = R'/R adds M^2>=0"""
    s = -np.ones(len(Y)) if sign is None else sign; A = [-s[:, None]*Y1[:, 1:], -Y[:, 1:]]; b = [s*Y1[:, 0], Y[:, 0]]
    if m_ratio is not None: A.append(m_ratio[:, None]*Y[:, 1:]-Y1[:, 1:]); b.append(Y1[:, 0]-m_ratio*Y[:, 0])
    A, b = np.vstack(A), np.concatenate(b); r = np.abs(A).max(1)+1e-300; bd = [(None, 0), (0, None), (0, None)]; [bd.__setitem__(i, (None, None)) for i in free]
    L = linprog(-Y[-1, 1:], A_ub=A/r[:, None], b_ub=b/r, bounds=bd, method='highs', options=HO); return (1-Y[-1, 0]+L.fun, L.x) if L.status == 0 else (np.inf if L.status == 2 else -np.inf, None)
def cpl(w0, wa, Om):
    def bg(N): a = np.exp(N); u = -3*(1+w0+wa*(1-a)); X = (1-Om-OR)*np.exp(-3*(1+w0+wa)*N-3*wa*(1-a)); m, r = Om*a**-3, OR*a**-4; return m+r+X, -3*m-4*r+u*X, 9*m+16*r+(u*u+3*wa*a)*X
    return bg
def models():
    from designer_fr.forward import evolve, HuSawicki; sys.path.insert(0, str(ROOT/'scripts/stage2_final')); from e5_odintsov import K_tab, Exp, Log; rows = []
    M = [(f'Hu-Sawicki n={n} fR0={f}', HuSawicki(n, f), OR/.31) for n in (1, 2, 4) for f in (-.01, -.05, -.1)]+[('Exponential, 2601.06949 best fit', Exp(1.02, .629, .3212), 2.9656e-4)]
    for k, m, r in M:
        q = evolve(m, zi=9, r=r, rtol=1e-8); F = 1+q['phi']; o = {}
        for z in (1., 2.33): d = 1-F[-1]/np.interp(-np.log(1+z), q['N'], F); o[f'drop_{z}'], o[f'K_{z}'] = float(d), float(K_tab(q['N'], q['E'], q['Or'], z)); assert d >= o[f'K_{z}'], k
        rows.append(dict(model=k, fR0=float(F[-1]-1), **o)); print(f"{k:34s} f_R0 {F[-1]-1:+.4f} | z=1: drop {o['drop_1.0']:.5f} >= K {o['K_1.0']:.5f} | z=2.33: drop {o['drop_2.33']:.5f} >= K {o['K_2.33']:.5f}")
    save('r03_models', rows)
def random():
    """Inverse construction, no optimiser: choose a random admissible F(N) and densities FIRST; (E*) is then a linear first-order equation for E,
    E'(F+F'/2) = E(F'-F'') - 3 w_d a^-3 - 4 w_r a^-4, E(0)=1. Every pair (F,E) is a genuine f(R) model; Theorem K is tested on it."""
    from scipy.integrate import solve_ivp; g = np.random.default_rng(CFG['random_seed']); res = []; tried = 0
    while len(res) < 400:
        tried += 1; zc = g.uniform(.5, 2.5); Nc = -np.log(1+zc); wd, wr = g.uniform(.2, .4), 10**g.uniform(-5, -2); A = 10**g.uniform(-3, -.3); k = g.uniform(0, 6, 3); ph = g.uniform(0, 6.28, 3); c = g.dirichlet(np.ones(3))
        # F' = -A sum c_i (1+cos(k_i N+ph_i)) e^{qN} <= 0
        q = g.uniform(0, 4); T = lambda N: k*N+ph; F1 = lambda N: -A*np.exp(q*N)*(c@(1+np.cos(T(N)))); F2 = lambda N: q*F1(N)+A*np.exp(q*N)*(c*k)@np.sin(T(N))
        f = lambda N, y: [F1(N), (y[1]*(F1(N)-F2(N))-3*wd*np.exp(-3*N)-4*wr*np.exp(-4*N))/(y[0]+F1(N)/2)]
        s = solve_ivp(f, (0, Nc), [1-A*g.uniform(0, .5), 1.], rtol=1e-9, atol=1e-11, dense_output=True)
        if not s.success: continue
        M = 160; G = np.linspace(Nc, 0, 2*M+1); F, E = s.sol(G); E1 = np.array([f(n, (a, b))[1] for n, a, b in zip(G, F, E)]); E2 = np.gradient(E1, G, edge_order=2)
        if F.min() <= 0 or E.min() <= 0 or (12*E1+3*E2).max() >= 0: continue
        h = E1/2/E; dt = G[2]-G[0]; S = np.zeros((2*M+1, 4)); S[:, 2] = -3*np.exp(-3*G)/E; S[:, 3] = -4*np.exp(-4*G)/E; y = np.array([[1., 0, 0, 0], [0, 1., 0, 0]]); o = [y]; r = lambda i, y: np.array([y[1], -(h[i]-1)*y[1]-2*h[i]*y[0]+S[i]])
        for j in range(M): i = 2*j; a = r(i, y); b = r(i+1, y+dt/2*a); d = r(i+1, y+dt/2*b); e = r(i+2, y+dt*d); y = y+dt/6*(a+2*b+2*d+e); o.append(y)
        o = np.array(o); K = solve(o[:, 0], o[:, 1])[0]; res.append((1-F[-1]/F[0]-K, K, 1-F[-1]/F[0]))
    r = np.array(res); q = r[:, 1]/r[:, 2]; print(f"{tried} random models built from F, {len(r)} admissible: smallest (drop - K) {r[:, 0].min():.1e}; K/drop median {np.median(q):.2f}, 95th percentile {np.quantile(q, .95):.3f}, largest {q.max():.4f}; drops {r[:, 2].min():.5f}-{r[:, 2].max():.3f}"); assert r[:, 0].min() > -1e-7
    save('r03_random', dict(tried=tried, used=len(r), min_drop_minus_K=r[:, 0].min(), median_ratio=float(np.median(q)), max_ratio=float(q.max())))
def drop():
    out = {}
    for k, p in DESI.items():
        N, E, E1, E2, Y, Y1 = rk(-np.log(3.33), cpl(*p)); K = solve(Y, Y1)[0]; o = dict(K=K, no_sign_on_Fprime=solve(Y, Y1, sign=np.zeros(len(N)))[0], negative_dust=solve(Y, Y1, free=(1,))[0], negative_radiation=solve(Y, Y1, free=(2,))[0])
        # general extra fluid with rho+p>=0: F=1 then needs -E' >= 0 only -> drop 0 allowed as soon as E'<0
        o['extra_fluid_rho_plus_p_ge_0'] = 0. if E1.max() < 0 else None; out[k] = {a: (None if b is None or not np.isfinite(b) else float(b)) for a, b in o.items()}; print(f"{k:11s} K(2.33)={K:.5f} | least drop without f_RR>=0: {o['no_sign_on_Fprime']:.4g} | dust density of any sign: {o['negative_dust']:.5f} | radiation density of any sign: {o['negative_radiation']:.5f} | arbitrary extra fluid with rho+p>=0: {o['extra_fluid_rho_plus_p_ge_0']}")
    # R' changes sign: F' must follow the sign of R'
    p = (-1.6, .6, .30); N, E, E1, E2, Y, Y1 = rk(-np.log(2.), cpl(*p)); R1 = 12*E1+3*E2; a, b = solve(Y, Y1)[0], solve(Y, Y1, sign=np.where(R1 < 0, -1., 1.))[0]; print(f"R' changes sign (w0,wa,Om)={p}: R'>0 for z<{np.exp(-N[R1 > 0].min())-1:.3f}; imposing F'<=0 everywhere gives {a:.5f}, while f_RR>=0 with the true sign of R' allows {b:.5f} -> assumption A4 is needed"); out['R1_sign_change'] = dict(p=p, with_Fprime_le_0=float(a), true_sign=float(b)); save('r03_drop', out)
def misc():
    o = {}; bg = lambda c: (lambda N: (.3*np.exp(-3*N)+.001*np.exp(-4*N)+c, -.9*np.exp(-3*N)-.004*np.exp(-4*N), 2.7*np.exp(-3*N)+.016*np.exp(-4*N)))
    for c in (.7, 0., -.1): K, x = solve(*rk(-np.log(3.33), bg(c))[4:]); print(f'dust+radiation+constant {c:+.1f}: K = {K:.1e}'); assert abs(K) < 1e-9
    for w in (-1.02, -.98, -.9): K = solve(*rk(-np.log(3.33), cpl(w, 0, .3))[4:])[0]; print(f'constant w={w}: K(2.33) = {K:.3e} > 0'); o[f'w{w}'] = float(K)
    for k, p in DESI.items():
        z = [.1, .25, .5, 1, 1.5, 2, 2.33, 3]; v = [solve(*rk(-np.log(1+x), cpl(*p))[4:])[0] for x in z]; assert all(np.diff(v) > -1e-9); o[f'K_of_zc {k}'] = dict(zip(map(str, z), map(float, v))); print(f'{k:11s} K at z_c={z}: {np.round(v, 5)} non-decreasing')
        for zc in (1., 2.33):
            N, E, E1, E2, Y, Y1 = rk(-np.log(1+zc), cpl(*p)); R, R1 = 12*E+3*E1, 12*E1+3*E2; K, x = solve(Y, Y1); KM = solve(Y, Y1, m_ratio=R1/R)[0]; F, F1 = Y[:, 0]+Y[:, 1:]@x, Y1[:, 0]+Y1[:, 1:]@x; m = (R*F1/(R1*F)).max(); o[f'm {k} {zc}'] = dict(K=float(K), K_with_M2=float(KM), max_m=float(m), min_F=float(F.min()), F1_today=float(F1[-1])); print(f'   z_c={zc}: largest m = R f_RR/F of the minimiser {m:.3f}; K with M^2>=0 imposed - K = {KM-K:.1e}; F\'(0) = {F1[-1]:.1e}'); assert abs(KM-K) < 1e-8
    g = np.random.default_rng(1); inf = n = 0; ex = None                                                 # can K be infinite (no admissible F at all)?
    for _ in range(600):
        q = (g.uniform(-3, 0), g.uniform(-3, 3), g.uniform(.05, .6)); r = rk(-np.log(3.33), cpl(*q), 60)
        if q[0]+q[1] > 0 or (12*r[2]+3*r[3]).max() >= 0: continue
        n += 1; K = solve(*r[4:])[0]
        if np.isinf(K) or K >= 1: inf += 1; ex = q
    print(f'CPL histories with R\'<0 drawn from a wide box: {n}; without any admissible F: {inf}; example {ex}'); o['infeasible_search'] = dict(tried=n, infeasible=inf, example=ex); st = lambda N: (np.exp(-6*N), -6*np.exp(-6*N), 36*np.exp(-6*N)); v = [solve(*rk(-np.log(1+z), st)[4:])[0] for z in (.5, 1., 2.33, 5.)]; print('stiff history E=a^-6: K at z_c=.5,1,2.33,5:', np.round(v, 4)); o['stiff'] = [None if np.isinf(x) else float(x) for x in v]; save('r03_misc', o)
if __name__ == '__main__': globals()[sys.argv[1]]()
