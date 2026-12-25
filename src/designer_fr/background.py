"""Expansion histories. Every history gives E, h, R, R1=dR/dN (units H0^2), source S and d = rho_DE/(3 H0^2/kappa^2)."""
import numpy as np
from scipy.interpolate import CubicSpline, make_interp_spline
OR0 = 9.1e-5

class History:
    Om, Or = 0.31, OR0
    def d_w_w1(s, N): raise NotImplementedError          # d, w, dw/dN
    def all(s, N):
        a = np.exp(N); m, r = s.Om*a**-3, s.Or*a**-4; d, w, w1 = s.d_w_w1(N)
        E = m+r+d; h = (-3*m-4*r-3*(1+w)*d)/(2*E)
        return dict(E=E, h=h, R=3*(m+(1-3*w)*d), R1=3*(-3*m-3*(1+w)*(1-3*w)*d-3*w1*d), S=3*(1+w)*d/E, d=d, w=w)

class CPL(History):
    def __init__(s, w0, wa, Om=0.31, Or=OR0): s.w0, s.wa, s.Om, s.Or = w0, wa, Om, Or; s.Od = 1-Om-Or
    def d_w_w1(s, N):
        a = np.exp(N)
        return s.Od*np.exp(-3*(1+s.w0+s.wa)*N-3*s.wa*(1-a)), s.w0+s.wa*(1-a), -s.wa*a

class Completed(History):
    """w(z<zc) = base (untouched); w(z>zc) blends smoothly (C2) into w_high(N) over dN = width above zc."""
    def __init__(s, base, zc, w_high, width=0.25, Nmin=np.log(1e-7), n=6000):
        s.base, s.Om, s.Or, s.Nc = base, base.Om, base.Or, -np.log(1+zc)
        G = s.Nc-(np.linspace(0, 1, n)**2)[::-1]*(s.Nc-Nmin); dc, wc, w1c = base.d_w_w1(s.Nc)
        x = np.clip((s.Nc-G)/width, 0, 1); b = x**3*(10-15*x+6*x*x)
        W = (1-b)*(wc+w1c*(G-s.Nc)*(1-x)) + b*w_high(G)
        s.W = CubicSpline(G, W); A = s.W.antiderivative(); s.ln = lambda N: np.log(dc)+3*(s.Nc-N+A(s.Nc)-A(N))   # d ln d/dN = -3(1+w)
    def d_w_w1(s, N):
        N = np.asarray(N, float); lo = N >= s.Nc; M = np.minimum(N, s.Nc)
        d0, w0, w10 = s.base.d_w_w1(N)
        return np.where(lo, d0, np.exp(np.minimum(s.ln(M),700))), np.where(lo, w0, s.W(M)), np.where(lo, w10, s.W(M, 1))

class Tabulated(History):
    """Built ONLY from samples of E(N) plus Omega_m, Omega_r (what a designer reconstruction is given)."""
    def __init__(s, N, E, Om, Or): s.sp = make_interp_spline(N, np.log(E), k=5); s.Om, s.Or = Om, Or
    def all(s, N):
        a = np.exp(N); E = np.exp(s.sp(N)); h = s.sp(N, 1)/2; h1 = s.sp(N, 2)/2
        m, r = s.Om*a**-3, s.Or*a**-4
        return dict(E=E, h=h, R=6*E*(2+h), R1=12*E*h*(2+h)+6*E*h1, S=-2*h-(3*m+4*r)/E, d=E-m-r, w=None)
    def d_w_w1(s, N): raise TypeError

class FixedH(History):
    """Same H(z) as `base`, but a different physical Omega_m (hence different rho_DE and source)."""
    def __init__(s, base, Om): s.base, s.Om, s.Or = base, Om, base.Or
    def all(s, N):
        q = dict(s.base.all(N)); a = np.exp(N); m, r = s.Om*a**-3, s.Or*a**-4
        q['S'] = -2*q['h']-(3*m+4*r)/q['E']; q['d'] = q['E']-m-r; return q
