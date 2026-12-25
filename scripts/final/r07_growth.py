"""Quasi-static linear growth and distances for the complete histories. ILLUSTRATION ONLY: sub-horizon approximation, no Boltzmann code, no likelihood.
D''+(2+h)D' = (3/2)(Om_true a^-3/E) mu D, mu = (1/F)(1+4q)/(1+3q), q = k^2 f_RR/(a^2 F), compared with mu=1 on the SAME background and matter density."""
from _path import *; import numpy as np, math; from history import *
rows = []; C = 2997.92458
def growth(H, q, k, mu_on):
    N = np.linspace(-np.log(51.), 0, 4001); E, E1 = H.bg(N)[:2]; h = E1/2/E; F, f2 = np.interp(N, q['N'], q['F']), np.interp(N, q['N'], q['fRR']); x = (k*C)**2*np.exp(-2*N)*f2/F; W = 1.5*H.Om_true*np.exp(-3*N)/E*((1+4*x)/(1+3*x)/F if mu_on else 1.); y = np.array([1., 1.]); dt = N[2]-N[0]; f = lambda i, y: np.array([y[1], -(2+h[i])*y[1]+W[i]*y[0]])
    for j in range(2000): i = 2*j; a = f(i, y); b = f(i+1, y+dt/2*a); c = f(i+1, y+dt/2*b); d = f(i+2, y+dt*c); y = y+dt/6*(a+2*b+2*c+d)
    return y[0]
def dist(bgE, h2, ob=.0223):
    S = np.linspace(-16, 0, 60001); E = bgE(S); cs = 1/np.sqrt(3*(1+31500*ob*(2.7255/2.7)**-4*np.exp(S))); g = np.exp(-S)/np.sqrt(E); i = np.searchsorted(S, -math.log(1091.)); I = lambda v, a, b: ((v[a+1:b]+v[a:b-1])/2*np.diff(S[a:b])).sum(); return I(cs*g, 0, i+1), I(g, i, len(S))
for k, p in DESI.items():
    z = np.load(ROOT/'data/desi_dr2'/f'{CHAIN[k]}.npz') if (ROOT/'data/desi_dr2'/f'{CHAIN[k]}.npz').exists() else None
    if z is not None: w = z['weight']; om = z['omegamh2']; mean = float(np.average(om, weights=w)); sd = float(np.sqrt(np.average((om-mean)**2, weights=w))); Om = z['omegam']; mO = float(np.average(Om, weights=w)); sO = float(np.sqrt(np.average((Om-mO)**2, weights=w)))
    else: r = {r['history']: r for r in load('r07_growth')}[k]; mean, sd, mO, sO = r['omega_m_mean'], r['omega_m_sd'], r['Om_mean'], r['Om_sd']
    base = dist(lambda N: History(p).bg(N)[0], mean/p[2])
    for name, H in (('chain density', History(p, 'complete', zt=2.33, D=.1, x=0.)), ('adjusted density', History(p, 'complete', zt=2.33, D=.1, x=CFG['complete_history']['matter_deficit'][k])), ('CPL at all z', History(p))):
        q = solve_lsoda(H, n=6000); g = [growth(H, q, kk, True)/growth(H, q, kk, False) for kk in (.01, .1)]; d = dist(lambda N: H.bg(N)[0], mean/p[2]); r = dict(history=k, case=name, abs_fR0=float(1-q['F'][-1]), growth_ratio_k0p01=float(g[0]), growth_ratio_k0p1=float(g[1]), rs_change=d[0]/base[0]-1, DM_change=d[1]/base[1]-1, theta_change=d[0]/base[0]*base[1]/d[1]-1, omega_m_mean=mean, omega_m_sd=sd, Om_mean=mO, Om_sd=sO, shift_in_omega_m_sigma=H.x*mean/sd, shift_in_Om_sigma=H.x*mO/sO); rows.append(r)
        print(f"{k:11s} {name:17s} |f_R0| {r['abs_fR0']:.4f}  growth/GR k=0.01: {g[0]:.3f}, k=0.1: {g[1]:.3f} h/Mpc | r_s {100*r['rs_change']:+.2f}%  D_M(1090) {100*r['DM_change']:+.2f}%  theta* {100*r['theta_change']:+.3f}% | matter density shift: {r['shift_in_omega_m_sigma']:.1f} sigma of omega_m h^2 (marginal, fixed h), {r['shift_in_Om_sigma']:.1f} sigma of Omega_m")
save('r07_growth', rows)
