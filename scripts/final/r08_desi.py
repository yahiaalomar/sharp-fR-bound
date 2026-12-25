"""DESI DR2 chain audit. usage: r08_desi.py raw RAW_DIR | stats | independent | recompute [nproc]
raw         : SHA-256 of the 60 raw files against DESI's list, compact columns identical to the raw columns, start of every chain (burn-in), prior edges
stats       : quantiles by a second method (weights expanded), burn-in removed (first 30% of every chain), R'>=0 rows, z<0.1 supernovae, prior edge
independent : K for random rows by separate code (own RK4 integration + scipy HiGHS LP) against the stored value
recompute   : K for EVERY row of the five main chains again from the compact chains; compared with the stored arrays"""
from _path import *; import numpy as np, hashlib, time, re; sys.path.append(str(ROOT/'scripts/stage2_final'));      # appended: its _path.py must not shadow ours
D = ROOT/'data/desi_dr2'; P = ROOT/'results/stage2_final/posterior'; ZC = (1., 2.33)
MAIN = {**CHAIN, '+DESY5(z>0.1)': 'DESI+CMB+DESY5(zgt0.1)'}; mode = sys.argv[1]
COL = ['weight', 'w', 'wa', 'omegam', 'omegamh2', 'omegal', 'age', 'rdrag', 'chi2__BAO', 'chi2']
def raw_one(a):
    f, want = a; b = open(f, 'rb').read(); ok = hashlib.sha256(b).hexdigest() == want; head = b[:b.index(b'\n')].decode().lstrip('#').split(); ix = [head.index(c) for c in COL+['minuslogpost']]; return ok, np.array([[l.split()[i] for i in ix] for l in b.decode().splitlines()[1:]], float)
def load_set(k): c, r = np.load(D/f'{MAIN[k]}.npz'), np.load(P/f'{MAIN[k]}.npz'); return c, r
def quant(x, w, q=(.5, .16, .84, .025, .975)): return [float(v) for v in np.quantile(np.repeat(x, w), q)]
def block(a):
    """same engine calls as stage2_final/g2_posterior.py"""
    from designer_fr.kbound import basis, expansion, lp
    p, zc = a; N, y = basis(p, zc, 128, nu=True); bad = (expansion(N, p, True)[2] >= 0).any(0); K = np.full(y.shape[-1], np.nan); st = np.zeros(len(K), np.int8); st[bad] = 1
    for i in np.flatnonzero(~bad):
        k, _ = lp(y[..., i])
        if np.isinf(k): st[i] = 2
        else: K[i] = k
    return K, st
def run(z, ex, zc, B=1500):
    p = dict(w0=z['w'], wa=z['wa'], Om=z['omegam'], h2=z['omegamh2']/z['omegam']); r = list(ex.map(block, [({k: v[i:i+B] for k, v in p.items()}, zc) for i in range(0, len(z['w']), B)])); return [np.concatenate([q[j] for q in r]) for j in (0, 1)]
def nu_int(y, power):
    """int q^2 sqrt(q^2+y^2)/(e^q+1) and the p-integral, own Gauss-Laguerre quadrature (not the table used by the engine)"""
    q, v = np.polynomial.laguerre.laggauss(60); g = v*q**2/(1+np.exp(-q)); e = np.sqrt(q**2+np.asarray(y)[..., None]**2); return (g*(e if power == 0 else q**2/(3*e))).sum(-1)
def indep(a):
    """K with separate code: own neutrino integral, numerical derivatives of E, own RK4, scipy HiGHS"""
    from scipy.optimize import linprog
    (w0, wa, Om, h2), zc, n = a; og = 2.4728e-5*(2.7255/2.7255)**4/h2; o1 = 7/8*(4/11)**(4/3)*(3.044/3)*og; kT = 8.617333e-5*2.7255*(4/11)**(1/3)*(3.044/3)**.25; m0 = .06/kT; I0 = 7*np.pi**4/120
    G = np.linspace(-np.log(1+zc), 0, 2*n+1); A = np.exp(G); r = nu_int(m0*A, 0)/I0; pr = nu_int(m0*A, 1)/I0; r0 = float(nu_int(np.array([m0]), 0)[0]/I0); on = o1*r0; ob = Om-on; Or = og+2*o1
    X = (1-Om-Or)*np.exp(-3*(1+w0+wa)*G-3*wa*(1-A)); nu = o1*r*A**-4; nu1 = -3*(nu+o1*pr*A**-4); E = ob*A**-3+Or*A**-4+nu+X; E1 = -3*ob*A**-3-4*Or*A**-4+nu1-3*(1+w0+wa*(1-A))*X; h = E1/2/E; dt = G[2]-G[0]
    S = np.zeros((2*n+1, 5)); S[:, 2] = -3*A**-3/E; S[:, 3] = -4*A**-4/E; S[:, 4] = nu1/o1/E; f = lambda i, y: np.array([y[1], -(h[i]-1)*y[1]-2*h[i]*y[0]+S[i]]); y = np.array([[1., 0, 0, 0, 0], [0, 1., 0, 0, 0]]); o = [y]
    for k in range(n): i = 2*k; a1 = f(i, y); b = f(i+1, y+dt/2*a1); c = f(i+1, y+dt/2*b); d = f(i+2, y+dt*c); y = y+dt/6*(a1+2*b+2*c+d); o.append(y)
    o = np.array(o); U = np.vstack([o[:, 1, 1:], -o[-1:, 0, 1:]]); b = np.r_[-o[:, 1, 0], o[-1, 0, 0]]; s = abs(U).max(1)+1e-300; L = linprog(-o[-1, 0, 1:], A_ub=U/s[:, None], b_ub=b/s, bounds=[(None, 0)]+[(0, None)]*3, method='highs', options=dict(primal_feasibility_tolerance=1e-10, dual_feasibility_tolerance=1e-10)); return 1-o[-1, 0, 0]+L.fun
if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor as PP
    if mode == 'raw':
        import importlib; g1 = importlib.import_module('g1_extract'); SETS = g1.SETS; raw = pathlib.Path(sys.argv[2]); sums = dict(reversed(l.split()) for l in (D/'SHA256_raw_chains.txt').read_text().splitlines()); jobs = [(k, i, raw/f'cobaya/base_w_wa/{d}/chain.{i}.txt', sums[f'cobaya/base_w_wa/{d}/chain.{i}.txt']) for k, d in SETS.items() for i in (1, 2, 3, 4)]; out = {}
        with PP(4) as ex:
            for (k, i, f, s), (ok, x) in zip(jobs, ex.map(raw_one, [j[2:] for j in jobs])):
                c = np.load(D/(k.replace(' ', '_').replace('>', 'gt')+'.npz')); m = c['chain'] == i; same = all(np.array_equal(c[n][m], x[:, j]) for j, n in enumerate(COL)); lp = x[:, -1]; med, sd = np.median(lp), np.std(lp)
                o = out.setdefault(k, dict(files=0, checksum_ok=0, identical=0, rows=0, weight=0, first_row_logpost_offset=[])); o['files'] += 1; o['checksum_ok'] += ok; o['identical'] += same; o['rows'] += len(x); o['weight'] += float(x[:, 0].sum()); o['first_row_logpost_offset'].append(float((lp[0]-med)/sd))
        for k, o in out.items(): print(f"{k:26s} checksums {o['checksum_ok']}/4  compact columns identical {o['identical']}/4  rows {o['rows']}  weight {o['weight']:.0f}  first row -logpost offset (sd) {' '.join(f'{v:+.1f}' for v in o['first_row_logpost_offset'])}")
        assert sum(o['checksum_ok'] for o in out.values()) == 60 == sum(o['identical'] for o in out.values()); save('r08_raw', out)
        (D/'SHA256_compact_chains.txt').write_text(''.join(f'{hashlib.sha256(f.read_bytes()).hexdigest()} {f.name}\n' for f in sorted(D.glob('*.npz'))), encoding='utf-8', newline='\n')
    if mode == 'stats':
        J = json.load(open(ROOT/'results/stage2_final/g3_summary.json')); out = {}
        for k in MAIN:
            c, r = load_set(k); w, ch = r['weight'].astype(int), r['chain']; assert np.array_equal(w, c['weight'].astype(int)); late = np.zeros(len(w), bool)
            for i in (1, 2, 3, 4): m = np.flatnonzero(ch == i); cw = np.cumsum(w[m]); late[m[cw > .3*cw[-1]]] = 1
            for zc in ZC:
                K, st = r[f'K{zc}'].astype(float), r[f's{zc}']; g = st == 0; q = quant(K[g], w[g]); j = J[f'{MAIN[k]}|{zc}']; qb = quant(K[g & late], w[g & late]); K0 = np.where(st == 1, 0, K); q0 = quant(K0[st != 2], w[st != 2]); sg = (q[2]-q[1])/2
                o = dict(median=q[0], lo68=q[1], hi68=q[2], lo95=q[3], hi95=q[4], stored_difference=max(abs(a-j[n]) for a, n in zip(q, ('median', 'lo68', 'hi68', 'lo95', 'hi95'))), burnin30_median=qb[0], burnin30_max_shift_sigma=max(abs(a-b) for a, b in zip(q, qb))/sg, frac_Rprime_nonneg=float(w[st == 1].sum()/w.sum()), frac_no_F=float(w[st == 2].sum()/w.sum()), Rprime_set_to_zero_median=q0[0], Rprime_set_to_zero_lo95=q0[3], prior_edge_wa=float(w[c['wa'] < -2.9].sum()/w.sum()), neff=j['neff'], rows=len(w)); out[f'{k}|{zc}'] = o
                print(f"{k:14s} {zc:4}: {q[0]:.4f} [{q[1]:.4f},{q[2]:.4f}] [{q[3]:.4f},{q[4]:.4f}] vs stored {o['stored_difference']:.0e} | drop 30%: {qb[0]:.4f}, max shift {o['burnin30_max_shift_sigma']:.3f} sigma | R'>=0 {o['frac_Rprime_nonneg']:.1e} (K:=0 -> lo95 {q0[3]:.4f}) no-F {o['frac_no_F']:.0e} | wa<-2.9 {o['prior_edge_wa']:.4f} | N_eff {j['neff']:.0f}")
        save('r08_stats', out)
    if mode == 'recompute':
        np_ = int(sys.argv[2]) if len(sys.argv) > 2 else 3; out = {}
        with PP(np_) as ex:
            for k in MAIN:
                c, r = load_set(k); t = time.time()
                for zc in ZC: K, st = run(c, ex, zc); K = K.astype(np.float32); same = bool(np.array_equal(st, r[f's{zc}'])); d = float(np.nanmax(abs(K-r[f'K{zc}']))); out[f'{k}|{zc}'] = dict(rows=len(K), status_identical=same, max_abs_difference=d); print(k, zc, len(K), 'status identical', same, 'max |dK|', d, f'{time.time()-t:.0f}s', flush=True); assert same and d < 1e-7
        save('r08_recompute', out)
    if mode == 'independent':
        g = np.random.default_rng(CFG['random_seed']); out = {}
        with PP(3) as ex:
            for k in MAIN:
                c, r = load_set(k); i = np.sort(g.choice(np.flatnonzero((r['s1.0'] == 0) & (r['s2.33'] == 0)), 60, replace=False))
                for zc in ZC: K = np.array(list(ex.map(indep, [((c['w'][j], c['wa'][j], c['omegam'][j], c['omegamh2'][j]/c['omegam'][j]), zc, 256) for j in i], chunksize=5))); d = K-r[f'K{zc}'][i]; out[f'{k}|{zc}'] = dict(rows=60, max_abs_difference=float(abs(d).max()), min=float(d.min()), max=float(d.max())); print(f'{k:14s} {zc}: 60 random rows, independent K - stored K in [{d.min():+.1e}, {d.max():+.1e}]', flush=True)
        save('r08_independent', out)
