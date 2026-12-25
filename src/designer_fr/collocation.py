"""Independent solver: Chebyshev spectral elements for the f(N) equation (the proposal's ODE), not the f_R equation.
   f'' - (1+h+R''/R') f' + (R'/6E) f = -(R'/E) d .   R''/R' is obtained by spectral differentiation of ln|R'|.
   Different unknown (f), different ODE, different discretisation (global collocation instead of Runge-Kutta)."""
import numpy as np
def cheb(n):
    x = np.cos(np.pi*np.arange(n+1)/n); c = np.r_[2, np.ones(n-1), 2]*(-1)**np.arange(n+1)
    X = np.tile(x, (n+1, 1)).T; D = np.outer(c, 1/c)/(X-X.T+np.eye(n+1)); return D-np.diag(D.sum(1)), x
def solve_f(H, N0, data, N1=0.0, elements=6, n=24):
    """data: list of (phi, phi', source_on) at N0. Returns nodes N and arrays phi, phi' (one row per datum)."""
    D0, x = cheb(n); D0, x = D0[::-1, ::-1], x[::-1]; ed = np.linspace(N0, N1, elements+1); Ns, P, P1 = [], [], []
    q0 = H.all(N0); st = []
    for ph, p1, on in data: st.append((6*q0['E']*((1+q0['h'])*ph-p1)-6*q0['d']*on, q0['R1']*ph))
    f0, g0 = map(lambda v: np.array(v, float), zip(*st)); on = np.array([d[2] for d in data], float)
    for a, b in zip(ed[:-1], ed[1:]):
        N = (a+b)/2+(b-a)/2*x; D = D0*2/(b-a); q = H.all(N); E, h, R1, d = q['E'], q['h'], q['R1'], q['d']
        L = D@D-np.diag(1+h+D@np.log(-R1))@D+np.diag(R1/(6*E)); rhs = -(R1/E*d)[:, None]*on
        A = L.copy(); B = rhs.copy(); A[-1] = 0; A[-1, 0] = 1; B[-1] = f0; A[-2] = D[0]; B[-2] = g0
        sc = np.abs(A).max(1); f = np.linalg.solve(A/sc[:, None], B/sc[:, None]); g = D@f
        phi = (g/R1[:, None]).T; Ns.append(N); P.append(phi)
        P1.append(((1+h)*phi.T.T-(f/(6*E)[:, None]).T-(d/E)*on[:, None])); f0, g0 = f[-1], g[-1]
    return np.concatenate(Ns), np.hstack(P), np.hstack(P1)
