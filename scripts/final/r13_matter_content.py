"""Matter content beyond dust and radiation. Derivations: docs/matter_content.md.
symbolic      : the source is the total 3(rho+p) of any conserved mixture; counterexample F=1; conservation and shape of a massive neutrino
neutrino      : (numerical) the neutrino of the K engine is the one of the proof; random forward models with a neutrino; K at the mean histories with and without it
chains        : (numerical) effect of the neutrino on K for random rows of the five chains (needs the compact chains)
fluid <hist>  : CERTIFIED enclosure of the extended bound with one extra fluid w=-0.95 of free amplitude, z_c=2.33; numerical values for other w"""
import sys, time; from _path import *; import numpy as np; mode = sys.argv[1]; t0 = time.time()
def lp(Y, Y1, fpr=True, bfree=False):
    """min 1-F(0) over b<=0, amplitudes>=0 with F'<=0 on the grid (floating point)"""
    from scipy.optimize import linprog; from r03_adversarial import HO
    A = [-Y[:, 1:]]+([Y1[:, 1:]] if fpr else []); b = [Y[:, 0]]+([-Y1[:, 0]] if fpr else []); A, b = np.vstack(A), np.concatenate(b); r = abs(A).max(1)+1e-300; c = abs(Y[-1, 1:])+1e-300; L = linprog(-Y[-1, 1:]/c, A_ub=A/r[:, None]/c, b_ub=b/r, bounds=[(None, None if bfree else 0)]+[(0, None)]*(Y.shape[1]-2), method='highs', options=HO); return (1-Y[-1, 0]+L.fun, L.x/c) if L.status == 0 else ({2: 'infeasible', 3: 'unbounded below'}.get(L.status, L.message), None)
def rk(G, E, E1, src):
    """solutions with data (1,0),(0,1) and one per source shape; G has 2n+1 nodes"""
    h = E1/2/E; dt = G[2]-G[0]; S = np.zeros((len(G), 2+len(src))); y = np.zeros((2, 2+len(src))); y[0, 0] = y[1, 1] = 1; o = [y]
    for k, s in enumerate(src): S[:, 2+k] = -s/E
    f = lambda i, y: np.array([y[1], -(h[i]-1)*y[1]-2*h[i]*y[0]+S[i]])
    for k in range(len(G)//2): i = 2*k; a = f(i, y); b = f(i+1, y+dt/2*a); c = f(i+1, y+dt/2*b); d = f(i+2, y+dt*c); y = y+dt/6*(a+2*b+2*c+d); o.append(y)
    o = np.array(o); return o[:, 0], o[:, 1]
dust, rad = (lambda N: 3*np.exp(-3*N)), (lambda N: 4*np.exp(-4*N))
if mode == 'symbolic':
    import sympy as sp; N = sp.symbols('N', real=True); F, E, r = [sp.Function(k)(N) for k in ('F', 'E', 'r')]; s = -r.diff(N); R = 12*E+3*E.diff(N); Lg = R*F-6*E*(F+F.diff(N))+6*r; eq = E*F.diff(N, 2)+(E.diff(N)/2-E)*F.diff(N)+E.diff(N)*F+s; F2 = sp.solve(eq, F.diff(N, 2))[0]; bad = 0
    def show(name, ok): global bad; bad += not ok; print('PASS ' if ok else 'FAIL ', name)
    show("d(R+f)/dN = F dR/dN for ANY conserved mixture, s = -rho' = 3(rho+p)", sp.simplify(Lg.diff(N).subs(F.diff(N, 2), F2)-F*R.diff(N)) == 0)
    show("control: with s = 2(rho+p) it fails", sp.simplify((Lg.diff(N)-F*R.diff(N)).subs(F.diff(N, 2), sp.solve(eq+r.diff(N)/3, F.diff(N, 2))[0])) != 0)
    show("F = 1 solves the equation iff s = -E'", sp.simplify(eq.subs(F, 1).doit()-(E.diff(N)-r.diff(N))) == 0)
    q, y0 = sp.symbols('q y0', positive=True); a = sp.exp(N); e = sp.sqrt(q**2+y0**2*a**2); rho = a**-4*e; p = a**-4*q**2/(3*e)
    show("neutrino: every momentum shell obeys rho' = -3(rho+p)", sp.simplify(rho.diff(N)+3*(rho+p)) == 0)
    show("neutrino: m -> 0 gives 3(rho+p) = 4 rho (radiation)", sp.simplify((3*(rho+p)-4*rho).subs(y0, 0)) == 0)
    show("neutrino: 3(rho+p)/(3 rho) -> 1 for m a/T -> infinity (dust)", sp.limit(((rho+p)/rho).subs(N, 0), y0, sp.oo) == 1)
    y = sp.symbols('y', nonnegative=True); g = 3*sp.sqrt(q**2+y**2)+q**2/sp.sqrt(q**2+y**2); show("neutrino: a^4 s(a) has zero slope at a=0 but grows without limit, so it is not alpha + beta a", sp.limit(g.diff(y), y, 0) == 0 and sp.limit(g, y, sp.oo) == sp.oo)
    w = sp.symbols('w'); rx = sp.exp(-3*(1+w)*N); show("fluid with constant w: 3(rho+p) = 3(1+w) a^(-3(1+w)) = -rho'", sp.simplify(3*(1+w)*rx+rx.diff(N)) == 0); print('ALL PASS' if not bad else f'{bad} FAILURES'); sys.exit(bad)
if mode in ('neutrino', 'chains'):
    from designer_fr.kbound import basis as ebasis, lp as elp, expansion, nu_factor, OGH2, ONU1H2, MNU, TNU, NNU
    def three(w0, wa, Om, h2, zc):
        """K (i) as used: dust, radiation, massive neutrino; (ii) same E, neutrino left out of the matter content; (iii) E and matter without any massive neutrino (its density counted as dust)"""
        p = {k: np.array([v]) for k, v in dict(w0=w0, wa=wa, Om=Om, h2=h2).items()}; y = ebasis(p, zc, 128, nu=True)[1][..., 0]; q = dict(p); q.pop('h2'); q['Or'] = np.array([(OGH2+2*ONU1H2)/h2]); z = ebasis(q, zc, 128)[1][..., 0]; A, B, C = elp(y), elp(y[:, :4]), elp(z); return A[0], B[0], C[0], float(A[1][3])
if mode == 'neutrino':
    G = np.linspace(-np.log(3.33), 0, 4001); a = np.exp(G); r, s = nu_factor(a); rho = r*a**-4; x, wt = np.polynomial.laguerre.laggauss(90); f = wt*x**2/(1+np.exp(-x)); y = MNU*a/TNU; e = np.sqrt(x**2+y[:, None]**2); I0 = 7*np.pi**4/120; own_r, own_s = (f*e).sum(1)/I0, (f*(e+x**2/(3*e))).sum(1)/I0; M = np.stack([a**-3, a**-4, s*a**-4], 1); M = M/np.linalg.norm(M, axis=0)
    o = dict(m_over_T=MNU/TNU, omega_nu_h2_engine=float(ONU1H2*nu_factor(np.array([1.]))[0][0]), omega_nu_h2_CAMB_formula=.06/94.07*(NNU/3)**.75, conservation_error=float(abs(np.gradient(rho, G, edge_order=2)/(-3*s*a**-4)-1)[2:-2].max()), max_difference_to_own_quadrature=float(max(abs(own_r/r-1).max(), abs(own_s/s-1).max())), one_plus_w=dict(z0=float(s[-1]/r[-1]), z2p33=float(s[0]/r[0])), smallest_singular_value_of_normalised_shapes=float(np.linalg.svd(M, compute_uv=False)[-1]))
    # the engine integrates exactly the sources of the proof: compare its basis with a separate integration using 3a^-3, 4a^-4, 3(rho+p) from the own quadrature
    p = {k: np.array([v]) for k, v in dict(w0=-.667, wa=-1.09, Om=.3275, h2=.44).items()}; _, yb = ebasis(p, 2.33, 128, nu=True); g = np.linspace(-np.log(3.33), 0, 257); E, h = expansion(g, p); aa = np.exp(g); ee = np.sqrt(x**2+(MNU*aa/TNU)[:, None]**2); Y, Y1 = rk(g, E[:, 0], 2*h[:, 0]*E[:, 0], [dust(g), rad(g), 3*(f*(ee+x**2/(3*ee))).sum(1)/I0*aa**-4]); o['engine_basis_vs_separate_integration'] = float(max(abs(Y-yb[:, :, 0, 0]).max(), abs(Y1-yb[:, :, 1, 0]).max()))
    # forward models with a real neutrino component: F and densities first, then E from the (linear) equation, then K with the neutrino column
    from scipy.integrate import solve_ivp; rg = np.random.default_rng(CFG['random_seed']); res = []; tried = 0; sn = lambda N: 3*float(nu_factor(np.array([np.exp(N)]))[1][0])*np.exp(-4*N)
    while len(res) < 60:
        tried += 1; zc = rg.uniform(.5, 2.5); wd, wr, wn = rg.uniform(.15, .4), 10**rg.uniform(-5, -2.3), 10**rg.uniform(-6, -3); A = 10**rg.uniform(-3, -.4); k, ph, c, q = rg.uniform(0, 6, 3), rg.uniform(0, 6.28, 3), rg.dirichlet(np.ones(3)), rg.uniform(0, 4); F1 = lambda N: -A*np.exp(q*N)*(c@(1+np.cos(k*N+ph))); F2 = lambda N: q*F1(N)+A*np.exp(q*N)*(c*k)@np.sin(k*N+ph)
        ff = lambda N, y: [F1(N), (y[1]*(F1(N)-F2(N))-wd*dust(N)-wr*rad(N)-wn*sn(N))/(y[0]+F1(N)/2)]; sol = solve_ivp(ff, (0, -np.log(1+zc)), [1-A*rg.uniform(0, .5), 1.], rtol=1e-9, atol=1e-11, dense_output=True)
        if not sol.success: continue
        g = np.linspace(-np.log(1+zc), 0, 257); F, E = sol.sol(g); E1 = np.array([ff(n, (u, v))[1] for n, u, v in zip(g, F, E, strict=True)]); E2 = np.gradient(E1, g, edge_order=2)
        if F.min() <= 0 or E.min() <= 0 or (12*E1+3*E2).max() >= 0: continue
        K = lp(*rk(g, E, E1, [dust(g), rad(g), np.array([sn(n) for n in g])]))[0]; res.append((1-F[-1]/F[0], K))
    res = np.array(res); o['forward_models'] = dict(tried=tried, used=len(res), min_drop_minus_K=float((res[:, 0]-res[:, 1]).min()), max_ratio=float((res[:, 1]/res[:, 0]).max())); assert (res[:, 0] >= res[:, 1]).all(); o['mean_histories'] = {}
    for k, q in DESI.items():
        for zc in (1., 2.33): v = three(*q, .46, zc); C = float(load(f"r02_{k.strip('+').replace('+', '_')}_{zc}")['lower']); o['mean_histories'][f'{k}|{zc}'] = dict(h2=.46, K_with_neutrino=v[0], K_same_E_without_neutrino_column=v[1], K_neutrino_as_dust=v[2], K_dust_radiation_mean_history=C, relative_difference_to_that=v[0]/C-1, neutrino_amplitude_of_the_minimiser=v[3])
    assert o['conservation_error'] < 1e-5 and o['max_difference_to_own_quadrature'] < 1e-9 and o['engine_basis_vs_separate_integration'] < 1e-6; save('r13_neutrino', o); print(json.dumps(o, indent=1))
if mode == 'chains':
    o = {}; g = np.random.default_rng(CFG['random_seed'])
    for k, f in {**CHAIN, '+DESY5(z>0.1)': 'DESI+CMB+DESY5(zgt0.1)'}.items():
        c, r = np.load(ROOT/f'data/desi_dr2/{f}.npz'), np.load(ROOT/f'results/stage2_final/posterior/{f}.npz'); ix = np.sort(g.choice(np.flatnonzero((r['s1.0'] == 0) & (r['s2.33'] == 0)), 200, replace=False)); w, wa, om, omh2 = [c[n] for n in ('w', 'wa', 'omegam', 'omegamh2')]
        for zc in (1., 2.33): v = np.array([three(w[i], wa[i], om[i], omh2[i]/om[i], zc) for i in ix]); st = r[f'K{zc}'][ix]; o[f'{k}|{zc}'] = dict(rows=len(ix), max_abs_K_minus_stored=float(abs(v[:, 0]-st).max()), max_lowering_by_the_neutrino_column=float((v[:, 1]-v[:, 0]).max()), rows_with_neutrino_amplitude=int((v[:, 3] > 1e-12).sum()), max_abs_change_if_neutrino_counted_as_dust=float(abs(v[:, 2]-v[:, 0]).max()), median_K=float(np.median(v[:, 0]))); print(k, zc, o[f'{k}|{zc}'], flush=True)
    assert all(q['max_abs_K_minus_stored'] < 1e-6 and q['max_lowering_by_the_neutrino_column'] > -1e-9 for q in o.values()); save('r13_neutrino_chains', o)
if mode == 'fluid':
    from enclose import *; from r03_adversarial import cpl as fcpl; h = sys.argv[2]; tr = json.load(open(ROOT/'configs/certificate_trials.json', encoding='utf-8'))['fluid'][f'{h}|-0.95']; p = json.load(open(ROOT/'configs/final.json', encoding='utf-8'), parse_float=str)['desi_dr2_means'][h]
    X, a3, a4, L, Om, Or = cpl(p, '3.33'); O, Z = (ONE, ONE), (0, 0); A0 = exp(mul(rat('0.15'), L))                               # a^-0.15 at z_c, 0.15 = 3(1+w)
    def shape(s, n):
        e = [mul(rat('0.15'), mul(A0, exp(neg(mul(rat('0.15'), s)))))]
        for k in range(1, n+1): e.append(sdiv(mul(neg(rat('0.15')), e[-1]), k))
        return e
    q = Steps(Background(a3, a4, Om, Or, X, (shape,)), L, [[O, Z], [Z, O], [Z, Z], [Z, Z], [Z, Z]], lambda T: [None, None, [smul(3, v) for v in T[0]], [smul(4, v) for v in T[1]], T[3]]); W = [O]+[num(tr[k]) for k in ('b', 'w_dust', 'w_rad', 'w_fluid')]; need(W[1][1] <= 0 and min(v[0] for v in W[2:]) >= 0 and q.maxR1 < 0, 'signs'); worst = -(1 << 9999)
    for s0, H, c, e, E in q.combo(W): d = der(c); v, _ = below(lambda lo, hi: rng(d, lo, hi)[1]+e, H); need(v is not None, "F'<0"); worst = max(worst, v)
    end = [q.at(L, i) for i in range(5)]; F0 = add(*[mul(w, v[0]) for w, v in zip(W, end, strict=True)]); need(F0[0] > 0, 'F(0)>0'); U = ONE-F0[0]; ep = [num(s) for s in tr['epochs_s']]; need(all(0 <= n[0] and n[1] <= L[0] for n in ep), 'epochs'); v = [[q.at(s, i)[1] for i in range(5)] for s in [L]+ep]; mu = [num(tr['mu_today'])]+[num(m) for m in tr['mu']]; need(min(m[0] for m in mu) >= 0, 'weights'); S = lambda i: add(*[mul(m, w[i]) for m, w in zip(mu, v, strict=True)])
    need(sub(S(1), end[1][0])[1] <= 0 and all(sub(S(i), end[i][0])[0] >= 0 for i in (2, 3, 4)), 'dual conditions'); Lb = add(sub(O, end[0][0]), S(0))[0]; need(Lb <= U, 'L<=U'); G = np.linspace(-np.log(3.33), 0, 1601); E, E1, _ = fcpl(*DESI[h])(G); fl = lambda w: 3*(1+w)*np.exp(-3*(1+w)*G); K = lambda *src: lp(*rk(G, E, E1, [dust(G), rad(G), *src]))[0]; a = np.exp(G); w0, wa = DESI[h][:2]; own = 3*(1+w0+wa*(1-a))*np.exp(-3*(1+w0+wa)*G-3*wa*(1-a)); wcpl = w0+wa*(1-a)
    o = dict(history=h, zc=2.33, w=-.95, certified_lower=dec(Lb, 12, False), certified_upper=dec(U, 12, True), trial_parameters={k: float(tr[k]) for k in ('b', 'w_dust', 'w_rad', 'w_fluid')}, max_Fprime_upper=flup(worst), max_h_upper=flup(q.maxh), counterexample_certified=bool(q.maxh < 0), numerical_not_certified=dict(K_by_w={str(w): K(fl(w)) for w in (-1.2, -1.05, -.95, -.9, -.8, -.5, -1/3, 1.)}, K_without_fluid=K(), K_with_the_history_own_CPL_fluid=K(own), largest_true_dust_density_with_F_equal_1=float(((-E1-4*OR*np.exp(-4*G))/(3*np.exp(-3*G))).min()), w_CPL_below_minus_1_above_z=float(np.expm1(-G[wcpl < -1].max())), fRR_condition_dropped_b_free=lp(*rk(G, E, E1, [dust(G), rad(G)]), fpr=False, bfree=True)[0]))
    save(f"r13_fluid_{h.strip('+').replace('+', '_')}", o); print(json.dumps(o, indent=1))
