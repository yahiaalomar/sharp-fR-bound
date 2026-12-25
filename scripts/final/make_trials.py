"""Writes configs/certificate_trials.json: the fixed trial numbers of the proofs in r11, r12 and r13. Run once; NOT part of run_all.py. Nothing here needs to be rigorous or even
accurate: r11-r13 accept a trial number only if every condition of the proof is verified with it. Sources: r02 and r05 results, and a floating-point linear programme for the fluid."""
import math; from _path import *; import numpy as np; from fractions import Fraction; from scipy.optimize import linprog, fsolve; from scipy.interpolate import CubicHermiteSpline as CH; from r03_adversarial import cpl
import decimal; fix = lambda x: format(decimal.Decimal(float(x)), '.30f'); T = dict(note='trial numbers only; produced by scripts/final/make_trials.py', K={}, histories={}, fluid={})
for k in DESI:
    t = k.strip('+').replace('+', '_')
    for z in ('1.0', '2.33'): J = load(f'r02_{t}_{z}'); T['K'][f'{k}|{z}'] = dict(b=fix(J['b']), w_dust=fix(J['w_dust']), w_rad=fix(J['w_rad']), epochs_s=[fix(math.log(1+float(z))-math.log1p(c)) for c in J['contact_z'] if c > 1e-6])
    for n, e in load(f'r05_{t}')['examples'].items(): T['histories'][f'{k}|{n}'] = dict(growing_mode_today=fix(e['growing_mode_today']))
def fluid(p, w, zc=2.33, n=1500):
    Nc = -math.log(1+zc); G = np.linspace(Nc, 0, 2*n+1); E, E1, E2 = cpl(*p)(G); h = E1/2/E; dt = G[2]-G[0]; S = np.zeros((2*n+1, 5)); S[:, 2] = -3*np.exp(-3*G)/E; S[:, 3] = -4*np.exp(-4*G)/E; S[:, 4] = -3*(1+w)*np.exp(-3*(1+w)*G)/E
    f = lambda i, y: np.array([y[1], -(h[i]-1)*y[1]-2*h[i]*y[0]+S[i]]); y = np.zeros((2, 5)); y[0, 0] = y[1, 1] = 1; o = [y]
    for k in range(n): i = 2*k; a = f(i, y); b = f(i+1, y+dt/2*a); c = f(i+1, y+dt/2*b); d = f(i+2, y+dt*c); y = y+dt/6*(a+2*b+2*c+d); o.append(y)
    o = np.array(o); g = G[::2]; d2 = np.array([f(2*i, o[i])[1] for i in range(n+1)]); D = CH(g, o[:, 1], d2); X = list(g[::25]); c = -o[-1, 0, 1:]; sc = abs(c); DEL = 2e-9; opt = dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10); fine = np.linspace(Nc, 0, 40001); Df = D(fine)
    for _ in range(40):
        A = D(np.array(X)); L = linprog(c/sc, A_ub=A[:, 1:]/sc, b_ub=-A[:, 0]-DEL, bounds=[(None, 0)]+[(0, None)]*3, method='highs', options=opt); x = np.where(abs(L.x) < 1e-13, 0, L.x)/sc; F1 = Df[:, 0]+Df[:, 1:]@x; j = np.flatnonzero((F1 >= np.r_[-9, F1[:-1]]) & (F1 >= np.r_[F1[1:], -9])); X += list(fine[j])
        if F1.max() <= -DEL/2: break
    # dual trial: unknown weights (today, N1) and epoch N1 from the three conditions for dust, radiation and fluid, with a margin so that they hold strictly
    N1 = fine[1:-1][np.argmax(np.where((fine[1:-1] > Nc+.1) & (fine[1:-1] < -.1), F1[1:-1], -9))]; R = lambda u: u[0]*D(0.)[2:]+u[1]*D(u[2])[2:]-o[-1, 0, 2:]-1e-10; u, info, ok, msg = fsolve(R, [.18, .8, N1], xtol=1e-14, full_output=True); assert abs(R(u)).max() < 1e-12, (msg, R(u))
    return dict(w=str(w), b=fix(min(x[0], 0)), w_dust=fix(x[1]), w_rad=fix(x[2]), w_fluid=fix(x[3]), epochs_s=[fix(u[2]-Nc)], mu=[fix(u[1])], mu_today=fix(u[0]))
if __name__ == '__main__':
    for k, p in DESI.items(): T['fluid'][f'{k}|-0.95'] = fluid(p, -.95)
    (ROOT/'configs/certificate_trials.json').write_text(json.dumps(T, indent=1), encoding='utf-8', newline='\n'); print(json.dumps(T['fluid'], indent=0))
