"""Early-time analysis. usage: r04_early_time.py thresholds | table <history> | posterior <history>
thresholds: least |f_R0| for constant w with stability imposed back to z_i, dust only and dust+radiation (tests the -1.1287 and -1 thresholds).
posterior: the two main cases for 120 weighted random draws of the DESI chain (burn-in excluded), to show that the numbers are not special to the mean.
table: |f_R0|, B0, m for the DESI means under different assumptions ABOVE the DESI redshifts; every number from two independent solvers."""
from _path import *; import numpy as np; import history as hy; from history import *
def thresholds():
    out = []; print("constant w, Om=0.31: least |f_R0| with f_R->0, f_RR>=0 for all z<z_i   ('x' = F<0 somewhere, i.e. not admissible)"); print(f"{'w':>8s} | dust only, z_i = 1e2 1e3 1e4 | dust+radiation, z_i = 1e4 1e5 1e6 1e7")
    for w in (-1.3, -1.2, -1.14, -1.1287, -1.1, -1.05, -1.01, -1.001, -1., -.999, -.95, -.9):
        r = dict(w=w)
        for tag, orad, zs in (('dust', 0., (1e2, 1e3, 1e4)), ('rad', OR, (1e4, 1e5, 1e6, 1e7))):
            hy.OR = orad; v = []
            for zi in zs:
                H = History((w, 0, .31)); H.Od = 1-.31-orad; 
                if w == -1: v.append((0., True)); continue
                s = start(H, zi*np.e, w, orad); k = s['ok']; v.append((float(1-s['F'][-1]), bool(s['F'][k].min() > 0)))
            r[tag] = v
        hy.OR = OR; out.append(r); print(f"{w:8.4f} | "+'  '.join(f"{a:8.4f}{'' if b else 'x'}" for a, b in r['dust'])+' | '+'  '.join(f"{a:8.4f}{'' if b else 'x'}" for a, b in r['rad']))
    save('r04_thresholds', out)
def start(H, zi, w, orad):
    """solver 1 with analytic initial data on the particular solution of the era in which it starts"""
    G = np.linspace(-np.log(1+zi), 0, 12001); E, E1, E2, X, X1 = H.bg(G); h = E1/2/E; S = -X1/E; dt = G[2]-G[0]; s0 = 4. if orad else (5+np.sqrt(73))/4; x = X[0]/E[0]; e = (1-3*w) if orad else -3*w; c = -1/(2-3*w) if orad else 2*(1+w)/(6*w*w+5*w-2); y = np.array([[c*x, 1e-20], [c*x*e, s0*1e-20]]); o = [y]; S = np.stack([S, 0*S], 1); f = lambda i, y: np.array([y[1], -(h[i]-1)*y[1]-2*h[i]*y[0]+S[i]])
    for j in range(6000): i = 2*j; k1 = f(i, y); k2 = f(i+1, y+dt/2*k1); k3 = f(i+1, y+dt/2*k2); k4 = f(i+2, y+dt*k3); y = y+dt/6*(k1+2*k2+2*k3+k4); o.append(y)
    o = np.array(o); return hy._finish(H, G[::2], o[:, :, 0].T, o[:, :, 1].T, G[0]+1.)
CASES = [('CPL at all z', dict()), ('w frozen above z=2.33', dict(kind='to_w', zt=2.33, target='frozen')), ('w -> -1 above z=10', dict(kind='to_w', zt=10.)), ('w -> -1 above z=5', dict(kind='to_w', zt=5.)), ('w -> -1 above z=2.33', dict(kind='to_w', zt=2.33)),
         ('LCDM-like above z=2.33, chain matter density', dict(kind='complete', zt=2.33, D=.1)), ('LCDM-like above z=2.33, adjusted matter density', dict(kind='complete', zt=2.33, D=.1, x=None))]
def table(k):
    rows = []
    for name, a in CASES:
        a = dict(a); a['x'] = CFG['complete_history']['matter_deficit'][k] if a.get('x', 0) is None else 0.; H = History(DESI[k], **a); A, Bq = summary(solve_rk4(H)), summary(solve_lsoda(H)); d = abs(A['abs_fR0']-Bq['abs_fR0']); assert d < 2e-3, (k, name, A, Bq)
        rows.append(dict(history=k, case=name, matter_deficit=a['x'], w_early=H.early_w(), **Bq, abs_fR0_solver1=A['abs_fR0'], B0_solver1=A['B0'])); print(f"{k:11s} {name:48s} |f_R0| {Bq['abs_fR0']:.4f} (other solver {A['abs_fR0']:.4f})  B0 {Bq['B0']:.3f}  max m {Bq['max_m']:.3f} M^2>0:{Bq['M2_positive']}  F'(0) {Bq['F1_today']:+.3f}  min F {Bq['min_F']:.3f}  max R' {Bq['max_R1']:.1f}", flush=True)
    for zi in (300., 1e6): q = summary(solve_lsoda(History(DESI[k]), zi=zi)); rows.append(dict(history=k, case=f'CPL at all z, started at z={zi:g}', matter_deficit=0., **q)); print(f"{k:11s} start at z={zi:g}: |f_R0| {q['abs_fR0']:.4f}")
    save('r04_table_'+k.strip('+').replace('+', '_'), rows)
def posterior(k, n=120):
    z = np.load(ROOT/'data/desi_dr2'/f'{CHAIN[k]}.npz'); late = np.concatenate([(c := np.cumsum(z['weight'][z['chain'] == i])) > .3*c[-1] for i in (1, 2, 3, 4)]); w = z['weight']*late; g = np.random.default_rng(CFG['random_seed']); ix = g.choice(len(w), n, p=w/w.sum()); out = {}; skipped = 0
    for name, a in (CASES[0], CASES[4]):
        v = []; bad = 0
        for i in ix:
            q = summary(solve_rk4(History((z['w'][i], z['wa'][i], z['omegam'][i]), **a), M=1500))
            if q['max_R1'] >= 0: skipped += 1; continue                                                       # A4 fails: outside the domain of the theorem
            v.append(q['abs_fR0']); bad += q['min_F'] <= 0
        u = np.quantile(v, [.5, .16, .84, .025, .975]); out[name] = dict(median=u[0], lo68=u[1], hi68=u[2], lo95=u[3], hi95=u[4], draws=len(v), F_not_positive=int(bad)); print(f"{k:11s} {name:22s} {len(v)} draws: |f_R0| median {u[0]:.3f} 68% [{u[1]:.3f}, {u[2]:.3f}] 95% [{u[3]:.3f}, {u[4]:.3f}]; F<=0 somewhere in {bad}")
    out['skipped_Rprime'] = skipped; save('r04_posterior_'+k.strip('+').replace('+', '_'), out)
if __name__ == '__main__': thresholds() if sys.argv[1] == 'thresholds' else dict(table=table, posterior=posterior)[sys.argv[1]](sys.argv[2])
