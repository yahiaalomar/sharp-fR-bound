"""Expansion histories over all redshifts and two independent solvers for phi = F-1 with phi -> 0 in the past.
E = Om a^-3 + Or a^-4 + X;  phi''+(h-1)phi'+2h phi = -(X' + 3 dOm a^-3)/E  where dOm = Om_label - Om_true only enters the 'complete' histories.
Kinds:  cpl       CPL at all z
        to_w      CPL below z_t; above it w relaxes to `target` (-1, or 'frozen' = its value at z_t) with a C^2 smoothstep of width D in N
        complete  E(z<z_c) is EXACTLY the CPL history, but the true matter density is (1-x)Om; above z_c the remainder
                  X_true = X + x Om a^-3 is matched with two derivatives at z_c and becomes a constant after D e-folds (LCDM-like early universe)"""
import math; import numpy as np; from scipy.integrate import solve_ivp; from _path import OR
sm = lambda t: (lambda t: t**3*(10-15*t+6*t*t))(np.clip(t, 0, 1)); dsm = lambda t: (lambda t: 30*t*t*(1-t)**2)(np.clip(t, 0, 1))
class History:
    def __init__(s, p, kind='cpl', zt=None, D=.3, target=-1., x=0.):
        s.w0, s.wa, s.Om = map(float, p); s.kind, s.zt, s.D, s.target, s.x = kind, zt, D, target, x; s.Om_true = s.Om*(1-x if kind == 'complete' else 1); s.Od = 1-s.Om-OR
        if zt: s.Nt = -np.log(1+zt)
        if kind == 'to_w':
            s.wh = s.w0+s.wa*(1-np.exp(s.Nt)) if target == 'frozen' else target; gx, gw = np.polynomial.legendre.leggauss(40); s.gx, s.gw = (gx+1)/2, gw/2; s.L1 = s._logX_window(s.Nt-D)
        if kind == 'complete': s.Dc, s.D1, s.D2 = s._low(s.Nt)
    def _lnX(s, N): return -3*(1+s.w0+s.wa)*N-3*s.wa*(1-np.exp(N))
    def _w(s, N):
        a = np.exp(N); w, w1 = s.w0+s.wa*(1-a), -s.wa*a
        if s.kind == 'to_w': t = (s.Nt-N)/s.D; q, q1 = sm(t), -dsm(t)/s.D; w, w1 = w+q*(s.wh-w), w1*(1-q)+q1*(s.wh-w)
        return w, w1
    def _logX_window(s, N): N = np.atleast_1d(N); L = s.Nt-N; return s._lnX(s.Nt)+3*L*((1+s._w(N[:, None]+L[:, None]*s.gx)[0])@s.gw)   # exact quadrature inside the window
    def _low(s, N):
        """remainder X_true = X_cpl + x Om a^-3 below z_c, with two N-derivatives"""
        a = np.exp(N); u = -3*(1+s.w0+s.wa*(1-a)); X = s.Od*np.exp(s._lnX(N)); q = s.x*s.Om*a**-3; return X+q, u*X-3*q, (u*u+3*s.wa*a)*X+9*q
    def X(s, N):
        """dark-energy-like remainder and its first two N-derivatives"""
        N = np.atleast_1d(np.asarray(N, float))
        if s.kind == 'complete':
            o = np.array(s._low(N)); t = np.clip((s.Nt-N)/s.D, 0, 1); D, D1, D2, Dc = s.D, s.D1, s.D2, s.Dc; hi = N < s.Nt
            v = (Dc-D*(D1*(t-t**3+t**4/2)-D*D2*(t**2/2-2*t**3/3+t**4/4)), D1*(1-3*t**2+2*t**3)-D*D2*(t-2*t**2+t**3), np.where(t < 1, -(D1*(-6*t+6*t*t)-D*D2*(1-4*t+3*t*t))/D, 0.)); return np.where(hi, v, o)
        w, w1 = s._w(N); L = s._lnX(N)
        if s.kind == 'to_w':
            m = (N < s.Nt) & (N >= s.Nt-s.D); L = np.where(N < s.Nt-s.D, s.L1+3*(1+s.wh)*(s.Nt-s.D-N), L)
            if m.any(): L[m] = s._logX_window(N[m])
        X = s.Od*np.exp(L); u = -3*(1+w); return X, u*X, (u*u-3*w1)*X
    def bg(s, N):
        N = np.atleast_1d(np.asarray(N, float)); X, X1, X2 = s.X(N); m, r = s.Om_true*np.exp(-3*N), OR*np.exp(-4*N); return m+r+X, -3*m-4*r+X1, 9*m+16*r+X2, X, X1
    def bg1(s, N):
        """same as bg for one N, scalar arithmetic (speed)"""
        if s.kind == 'cpl' or (s.kind == 'to_w' and N >= s.Nt):
            a = math.exp(N); u = -3*(1+s.w0+s.wa*(1-a)); X = s.Od*math.exp(-3*(1+s.w0+s.wa)*N-3*s.wa*(1-a)); X1, X2 = u*X, (u*u+3*s.wa*a)*X
        elif s.kind == 'complete' and N >= s.Nt: X, X1, X2 = map(float, s._low(N))
        elif s.kind == 'complete' and N <= s.Nt-s.D: X, X1, X2 = float(s.Dc-s.D*(s.D1/2-s.D*s.D2/12)), 0., 0.
        elif s.kind == 'to_w' and N < s.Nt-s.D: u = -3*(1+s.wh); X = s.Od*math.exp(float(s.L1[0])+3*(1+s.wh)*(s.Nt-s.D-N)); X1, X2 = u*X, u*u*X
        else: X, X1, X2 = [float(v[0]) for v in s.X(N)]
        m, r = s.Om_true*math.exp(-3*N), OR*math.exp(-4*N); return m+r+X, -3*m-4*r+X1, 9*m+16*r+X2, X, X1
    def early_w(s): return dict(cpl=s.w0+s.wa, to_w=getattr(s, 'wh', None), complete=-1.)[s.kind]
def _finish(H, N, P, G, s_from, strict=0.):
    """P, G: arrays (phi, phi') of the zero-growing-mode solution and of the growing mode. Picks the largest C with F' <= 0 for all N >= s_from;
    `strict` lowers C slightly so that F' < 0 strictly (needed when the optimum is exactly GR early on, C=0)."""
    E, E1, E2, X, X1 = H.bg(N); h = E1/2/E; ok = N >= s_from; r = -P[1]/G[1]; i = np.flatnonzero(ok)[np.argmin(r[ok])]; C = r[i]; C -= strict*max(abs(C), 1e-2/abs(G[0][-1])) if strict else 0.; phi, F1 = P[0]+C*G[0], P[1]+C*G[1]; F = 1+phi; R, R1 = 12*E+3*E1, 12*E1+3*E2
    fRR = F1/R1; m = R*fRR/F; return dict(N=N, phi=phi, X=X, E=E, E1=E1, E2=E2, h=h, R=R, R1=R1, F=F, F1=F1, fRR=fRR, m=m, B=F1/(h*F), C=float(C*G[0][-1]), touch_z=float(np.expm1(-N[i])), ok=ok)
def solve_rk4(H, zi=3e4, M=6000, z_stab=None, strict=0.):
    """Solver 1: second-order equation, fixed-step RK4 on a uniform N grid that starts from phi=phi'=0 for the driven part (its error decays as a^-1)"""
    G = np.linspace(-np.log(1+zi), 0, 2*M+1); E, E1, E2, X, X1 = H.bg(G); h = E1/2/E; S = -X1/E; dt = G[2]-G[0]; S = np.stack([S, 0*S], 1); y = np.array([[0., 1e-20], [0., 4e-20]]); o = [y]
    f = lambda i, y: np.array([y[1], -(h[i]-1)*y[1]-2*h[i]*y[0]+S[i]])
    for j in range(M): i = 2*j; a = f(i, y); b = f(i+1, y+dt/2*a); c = f(i+1, y+dt/2*b); d = f(i+2, y+dt*c); y = y+dt/6*(a+2*b+2*c+d); o.append(y)
    o = np.array(o); return _finish(H, G[::2], o[:, :, 0].T, o[:, :, 1].T, max(G[0]+1., -np.inf if z_stab is None else -np.log(1+z_stab)), strict)
def solve_lsoda(H, zi=3e4, n=3000, z_stab=None, strict=0., rtol=1e-10):
    """Solver 2: first-order system in (phi, g=f/H0^2) from the 00 equation and df = f_R dR, adaptive LSODA. Shares only H.bg with solver 1."""
    Ni = -np.log(1+zi); brk = [Ni, 0.]+([H.Nt, H.Nt-H.D] if H.zt else []); brk = sorted(b for b in set(brk) if b >= Ni); w = H.early_w(); E, E1, E2, X, X1 = H.bg1(Ni); X0 = X if w == -1 else 0.
    # the constant part of X is a cosmological constant: subtract it (g -> g+6 X0), which avoids cancellations
    def rhs(N, y): E, E1, E2, X, X1 = H.bg1(N); R, R1 = 12*E+3*E1, 12*E1+3*E2; return [-y[0]+(y[0]*R-y[1])/(6*E)-(X-X0)/E, y[0]*R1, -y[2]+(y[2]*R-y[3])/(6*E), y[2]*R1]
    p0 = 0. if X0 or w == -1 else -(X/E)/(2-3*w); p1 = (1-3*w)*p0; R = 12*E+3*E1; g0 = p0*R-6*E*(p0+p1)-6*(X-X0); q = 1e-20; y = [p0, g0, q, q*R-6*E*5*q]; Ns, Ys = [], []; tol = [1e-16, 1e-14, 1e-40, 1e-40] if w == -1 else 1e-40      # driven part starts from exactly 0 at the transition when w=-1 before it
    for a, b in zip(brk[:-1], brk[1:]):
        T = np.linspace(a, b, max(200, int(n*(b-a)/-Ni))); s = solve_ivp(rhs, (a, b), y, method='LSODA', t_eval=T, rtol=rtol, atol=tol); assert s.success; k = 0 if not Ns else 1; Ns.append(T[k:]); Ys.append(s.y[:, k:]); y = s.y[:, -1]
    N = np.concatenate(Ns); y = np.concatenate(Ys, 1); E, E1, E2, X, X1 = H.bg(N); R = 12*E+3*E1; d = lambda p, g, X: -p+(p*R-g)/(6*E)-X/E; dX = np.where(abs(X-X0) < 1e-13*abs(X0), 0., X-X0); P = np.array([y[0], d(y[0], y[1], dX)]); G = np.array([y[2], d(y[2], y[3], 0.)])
    return _finish(H, N, P, G, max(Ni+1., -np.inf if z_stab is None else -np.log(1+z_stab)), strict)
def summary(q):
    k = q['ok']; at = lambda z, v: float(np.interp(-np.log(1+z), q['N'], v)); return dict(abs_fR0=float(-q['phi'][-1]), drop_from_2p33=float(1-q['F'][-1]/at(2.33, q['F'])), fR_2p33=at(2.33, q['F'])-1, F1_today=float(q['F1'][-1]), B0=float(q['B'][-1]), max_B=float(q['B'][k].max()), max_m=float(q['m'][k].max()), m_today=float(q['m'][-1]), M2_positive=bool(q['m'][k].max() < 1), min_F=float(q['F'][k].min()), max_F1=float(q['F1'][k].max()), max_R1=float(q['R1'][k].max()), binding_z=q['touch_z'])
