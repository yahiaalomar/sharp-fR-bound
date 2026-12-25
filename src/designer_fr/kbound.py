"""K(z_c): the least fractional drop of F=1+f_R between z_c and today allowed by E(z<z_c) (theorem K, docs/theorem_K.md).

Fhat = F/F(z_c) solves  Fhat''+(h-1)Fhat'+2h Fhat = -sum_i w_i s_i(N)/E,  Fhat(z_c)=1,
with s_dust=3a^-3, s_rad=4a^-4 and densities w_i = Omega_i/F(z_c) >= 0 that are UNKNOWN (F(z_c) is unknown).
K = min 1-Fhat(0) over (b, w_dust, w_rad), b=Fhat'(z_c)<=0, subject to Fhat'<=0 on [z_c,0] and Fhat(0)>=0.
No value of Omega_m or Omega_r enters. `fix_wr` reproduces the earlier Stage 2 approximation w_rad=Omega_r."""
import numpy as np
from scipy.optimize import linprog
HO = dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10)

# ---------- expansion histories used by the DESI chains: CPL + dust + photons + massless nu + one massive nu
T0, NNU, MNU = 2.7255, 3.044, 0.06
OGH2 = 2.47282e-5*(T0/2.7255)**4                                  # photons
ONU1H2 = 7/8*(4/11)**(4/3)*OGH2*NNU/3                             # ONE massless species with N_eff=nnu/3
_x, _w = np.polynomial.laguerre.laggauss(48); _g = _w*_x**2/(1+np.exp(-_x))
_I0 = np.sum(_g*_x); TNU = (4/11)**(1/3)*(NNU/3)**.25*T0*8.617333e-5             # eV
def nu_factor(a, m=MNU):
    """(rho, rho+p) of a massive species relative to the same species without mass (rho -> 1, rho+p -> 4/3 for m=0)."""
    y = np.asarray(m*a/TNU)[..., None]; e = np.sqrt(_x**2+y**2); return (_g*e).sum(-1)/_I0, (_g*(e+_x**2/(3*e))).sum(-1)/_I0

def expansion(N, p, need_R1=False):
    """p: dict of arrays (w0, wa, Om, h2, optional `simple` Or). Returns E, h (and R'/H0^2) with shape (len(N), nsample).
    Om includes the massive neutrino, as `omegam` does in the chains."""
    N = np.atleast_1d(N)[:, None]; a = np.exp(N); w0, wa, Om = p['w0'], p['wa'], p['Om']
    if 'Or' in p: Or, nr, np_, On = p['Or'], 0., 0., 0.; Oc = Om
    else:
        Or = (OGH2+2*ONU1H2)/p['h2']; r, s = nu_factor(a[:, 0]); r0 = nu_factor(np.array([1.]))[0][0]
        On = ONU1H2/p['h2']; nr, np_ = On*r[:, None]*a**-4, On*s[:, None]*a**-4; Oc = Om-On*r0
    Od = 1-Om-Or; w = w0+wa*(1-a); d = Od*np.exp(-3*(1+w0+wa)*N-3*wa*(1-a))
    m, r = Oc*a**-3, Or*a**-4; E = m+r+nr+d; q = 3*m+4*r+3*np_+3*(1+w)*d; h = -q/(2*E)       # q = 3(rho+p)
    if not need_R1: return E, h
    e = 1e-4; q2 = [expansion(N[:, 0]+t*e, p) for t in (-2, -1, 1, 2)]; R = [6*E_*(2+h_) for E_, h_ in q2]
    return E, h, (R[0]-8*R[1]+8*R[2]-R[3])/(12*e)

def basis(p, zc, n=128, sub=1, nu=False):
    """Fixed-step RK4 for all samples at once: columns (1,0), (0,1), dust, radiation (, one massive nu if nu=True); returns N (n+1), y (n+1, 4 or 5, 2, ns)."""
    M = n*sub; G = np.linspace(-np.log(1+zc), 0, 2*M+1); E, h = expansion(G, p); a = np.exp(G)[:, None]; ns = E.shape[1]; dt = G[2]-G[0]
    c = 5 if nu else 4; S = np.zeros((2*M+1, c, ns)); S[:, 2] = -3*a**-3/E; S[:, 3] = -4*a**-4/E
    if nu: S[:, 4] = -3*nu_factor(a[:, 0])[1][:, None]*a**-4/E
    f = lambda i, y: np.stack([y[:, 1], -(h[i]-1)*y[:, 1]-2*h[i]*y[:, 0]+S[i]], 1)
    y = np.zeros((c, 2, ns)); y[0, 0] = 1; y[1, 1] = 1; out = [y]
    for k in range(M):
        i = 2*k; k1 = f(i, y); k2 = f(i+1, y+dt/2*k1); k3 = f(i+1, y+dt/2*k2); k4 = f(i+2, y+dt*k3); y = y+dt/6*(k1+2*k2+2*k3+k4)
        if (k+1) % sub == 0: out.append(y)
    return G[::2*sub], np.array(out)

def lp(y, fix_wr=None, dual=False):
    """y: (n+1, 4 or 5, 2) for one sample. Returns K, x=(b,w_dust,w_rad(,w_nu)); K=inf if no admissible F exists."""
    c = -y[-1, 1:, 0]; sc = np.abs(c)                 # 1-F(0) = 1-y0(0)+c.x
    A = np.vstack([y[1:, 1:, 1], c]); b = np.r_[-y[1:, 0, 1], y[-1, 0, 0]]; r = np.abs(A/sc).max(1); wr = (0, None) if fix_wr is None else (fix_wr*sc[2],)*2
    L = linprog(c/sc, A_ub=A/sc/r[:, None], b_ub=b/r, bounds=[(None, 0), (0, None), wr, (0, None)][:len(c)], method='highs', options=HO)
    if L.status == 2: return (np.inf, None, None) if dual else (np.inf, None)
    if L.status: raise RuntimeError(L.message)
    K = 1-y[-1, 0, 0]+L.fun; x = L.x/sc
    return (K, x, -L.ineqlin.marginals[:-1]/r[:-1]) if dual else (K, x)

def K_of(w0, wa, Om, h2=None, Or=None, zc=1., n=128, fix_wr=None):
    p = dict(w0=np.array([w0]), wa=np.array([wa]), Om=np.array([Om])); p['h2' if Or is None else 'Or'] = np.array([h2 if Or is None else Or])
    return lp(basis(p, zc, n)[1][..., 0], fix_wr)[0]
