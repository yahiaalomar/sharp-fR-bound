"""Forward evolution of a GIVEN f(R): Hu-Sawicki and Starobinsky (2007) dark-energy models. Units m^2 = kappa^2 rho_m0/3.
   u = H^2/m^2 - a^-3 - r a^-4 , R = 3a^-3 + v ;  u' = v/3 - 4u ;  3 F H^2 + 3 H^2 f_RR R' = k^2 rho + (f_R R - f)/2 ."""
import numpy as np
from scipy.integrate import solve_ivp
class HuSawicki:
    def __init__(s, n, fR0, Om_ref=0.31):
        s.n = n; s.c = 6*(1-Om_ref)/Om_ref; R0 = 3+2*s.c              # f -> -c at R>>m^2 ; c=c1/c2
        s.c2 = 1/(-fR0/(n*s.c)*R0**(n+1)); s.name = f'HS n={n}'       # high-curvature relation fR=-n (c/c2) R^-(n+1); exact f used below
    def f(s, R): return -s.c*(s.c2*R**s.n)/(s.c2*R**s.n+1)
    def f1(s, R): return -s.c*s.n*s.c2*R**(s.n-1)/(s.c2*R**s.n+1)**2
    def f2(s, R): x = s.c2*R**s.n; return -s.c*s.n*s.c2*R**(s.n-2)*((s.n-1)*(1+x)-2*s.n*x)/(1+x)**3
class Starobinsky:
    def __init__(s, n, lam, Om_ref=0.31): s.n, s.lam = n, lam; s.Rs = 6*(1-Om_ref)/Om_ref/lam; s.name = f'Star n={n} lam={lam}'
    def f(s, R): return s.lam*s.Rs*((1+(R/s.Rs)**2)**-s.n-1)
    def f1(s, R): x = R/s.Rs; return -2*s.n*s.lam*x*(1+x*x)**(-s.n-1)
    def f2(s, R): x = R/s.Rs; return -2*s.n*s.lam/s.Rs*(1+x*x)**(-s.n-2)*(1-(2*s.n+1)*x*x)
def evolve(M, zi=20., r=9.1e-5/0.31, rtol=1e-10, method='Radau', n=4000):
    Ni = -np.log(1+zi)
    def num(N, u, v):
        a = np.exp(N); R = 3*a**-3+v; H2 = u+a**-3+r*a**-4; return (-3*u+(M.f1(R)*R-M.f(R))/2-3*M.f1(R)*H2)/(3*H2*M.f2(R)), R
    def rhs(N, y): return [y[1]/3-4*y[0], num(N, *y)[0]+9*np.exp(-3*N)]
    # slow-manifold start: solve for (u,v) with R' slaved, iterating on a small Chebyshev patch around Ni
    from .collocation import cheb
    D, x = cheb(16); w = .15; P = Ni+w*x; D = D/w; a = np.exp(P); u = np.full_like(P, -M.f(3*a**-3)/6); v = 12*u
    for _ in range(60):
        v = 12*u+3*(D@u); R = 3*a**-3+v; R1 = -9*a**-3+D@v; H2 = u+a**-3+r*a**-4
        u = ((M.f1(R)*R-M.f(R))/2-3*M.f1(R)*H2-3*H2*M.f2(R)*R1)/3
    v = 12*u+3*(D@u); y0 = [np.polyval(np.polyfit(x, u, 12), 0), np.polyval(np.polyfit(x, v, 12), 0)]
    N = np.linspace(Ni, 0, n); s = solve_ivp(rhs, (Ni, 0), y0, t_eval=N, rtol=rtol, atol=1e-12, method=method)
    if not s.success: raise RuntimeError(s.message)
    u, v = s.y; a = np.exp(N); R1, R = num(N, u, v); H2 = u+a**-3+r*a**-4; H0 = H2[-1]
    return dict(N=N, E=H2/H0, R=R/H0, R1=R1/H0, Om=1/H0, Or=r/H0, phi=M.f1(R), fRR=M.f2(R)*H0, phi1=M.f2(R)*R1, f=M.f(R)/H0, nfev=s.nfev)
