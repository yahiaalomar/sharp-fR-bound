"""CERTIFICATE: rigorous enclosure L <= K(z_c) <= U for one of the eight mean histories. usage: r11_certificate.py <history> <zc>.  Derivation: docs/certificate_K.md
Trial numbers (b, w_d, w_r, epochs) are fixed decimals from configs/certificate_trials.json. They need not be optimal or accurate: any numbers that pass the checks prove a bound.
Upper side: the exact solution for the trial parameters is enclosed, F'<0 is certified on every subcell and F(0)>0, so it is feasible and U = 1-F(0).
Lower side: weights mu_j>=0 at epochs N_j. For every feasible F:  1-F(0) >= 1-F(0)+sum mu_j F'(N_j) = [1-Y(0)+sum mu Y'] + b[sum mu V'-V(0)] + w_d[sum mu D'-D(0)]
+ w_r[sum mu P'-P(0)], so L = 1-Y(0)+sum mu_j Y'(N_j) if the bracket after b is <=0 and the other two are >=0.
By-product: for the minimiser (objective K<=U) the same identity gives mu_j |F'(N_j)| <= U-L. This bounds F' at the trial epochs; it does NOT prove F'=0 there."""
import sys, time, math; from _path import *; from enclose import *
h, zc = sys.argv[1], sys.argv[2]; t0 = time.time(); p = json.load(open(ROOT/'configs/final.json', encoding='utf-8'), parse_float=str)['desi_dr2_means'][h]; tr = json.load(open(ROOT/'configs/certificate_trials.json', encoding='utf-8'))['K'][f'{h}|{zc}']
zc1 = {'1.0': '2', '2.33': '3.33'}[zc]; X, a3, a4, L, Om, Or = cpl(p, zc1); O, Z = (ONE, ONE), (0, 0)
q = Steps(Background(a3, a4, Om, Or, X), L, [[O, Z], [Z, O], [Z, Z], [Z, Z]], lambda T: [None, None, [smul(3, v) for v in T[0]], [smul(4, v) for v in T[1]]])
W = [O, num(tr['b']), num(tr['w_dust']), num(tr['w_rad'])]; need(W[1][1] <= 0 <= min(W[2][0], W[3][0]), 'signs of the parameters'); need(q.maxR1 < 0, "R'<0"); worst, cells = -(1 << 9999), 0
for s0, H, c, e, E in q.combo(W): d = der(c); w, k = below(lambda lo, hi: rng(d, lo, hi)[1]+e, H); need(w is not None, "F'<0 on every subcell"); worst = max(worst, w); cells += k
end = [q.at(L, i) for i in range(4)]; F0 = add(*[mul(w, v[0]) for w, v in zip(W, end, strict=True)]); need(F0[0] > 0, 'F(0)>0'); U = ONE-F0[0]
eps = ONE//10**30; nodes = [L]+[num(s) for s in tr['epochs_s']]; need(all(0 <= n[0] and n[1] <= L[0] for n in nodes[1:]), 'epochs inside the interval')
v = [[q.at(s, i)[1] for i in range(4)] for s in nodes]; V0, D0, P0 = [end[i][0] for i in (1, 2, 3)]; fr = lambda x: Fraction(mid(x), ONE); m = Fraction(eps, ONE)       # trial weights: active constraints solved with a margin of 1e-30
if len(nodes) == 1: mu = [(fr(D0)+m)/fr(v[0][2])]
else: A = [[fr(w[1]) for w in v], [fr(w[2]) for w in v]]; b = [fr(V0)-m, fr(D0)+m]; det = A[0][0]*A[1][1]-A[0][1]*A[1][0]; mu = [(b[0]*A[1][1]-A[0][1]*b[1])/det, (A[0][0]*b[1]-A[1][0]*b[0])/det]
mu = [num(x) for x in mu]; need(min(x[0] for x in mu) >= 0, 'weights >= 0'); S = lambda i: add(*[mul(x, w[i]) for x, w in zip(mu, v, strict=True)]); need(sub(S(1), V0)[1] <= 0 and sub(S(2), D0)[0] >= 0 and sub(S(3), P0)[0] >= 0, 'dual conditions'); Lb = add(sub(O, end[0][0]), S(0))[0]; need(Lb <= U, 'L <= U')
zz = lambda n: 0. if n is L else math.expm1(flo(L[0]-n[0]))
o = dict(history=h, zc=float(zc), lower=dec(Lb, 14, False), upper=dec(U, 14, True), printed_bracket=[dec(Lb, 8, False), dec(U, 8, True)], width=flo(U-Lb), certified=dict(K_enclosure=True, E_positive=True, R_positive=q.minR > 0, Rprime_negative=True, Hprime_negative=q.maxh < 0, strictly_feasible_point=True, contact_redshift=False, Fprime_today_is_zero=False),
    bound_on_abs_Fprime_of_the_minimiser=[dict(z=round(zz(n), 6), abs_Fprime_below=float(dec(-((-(U-Lb) << P)//x[0]), 12, True))) for n, x in zip(nodes, mu, strict=True)], trial_max_Fprime_upper=flup(worst), max_dRdN_upper=flup(q.maxR1), min_E_lower=fldn(q.minE), min_R_lower=fldn(q.minR), max_h_upper=flup(q.maxh), subcells=cells, solution_error=max(flup(e) for *_, pol, _ in q.st for _, e in pol), mu=[flo(x[0]) for x in mu], seconds=round(time.time()-t0, 1))
save(f"r11_{h.strip('+').replace('+', '_')}_{zc}", o)
# console: values of the saved record, printed as they are in the JSON file (no format specifier: a second rounding could break a bound)
print(f"{o['history']} z_c={o['zc']}: PROVED {o['lower']} <= K <= {o['upper']}; printed bracket {o['printed_bracket']}; every minimiser has |F'| <= " + ', '.join(f"{n['abs_Fprime_below']} at z={n['z']}" for n in o['bound_on_abs_Fprime_of_the_minimiser']) + f"; R'/H0^2 < {o['max_dRdN_upper']}; H'/H < {o['max_h_upper']} | descriptive: {o['subcells']} subcells")
