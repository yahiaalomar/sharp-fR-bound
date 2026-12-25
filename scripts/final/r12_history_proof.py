"""CERTIFICATE for one complete history on the whole past domain 0 < a <= 1. usage: r12_history_proof.py <history> chain_density|adjusted_density.  Derivation: docs/certificate_K.md, part B
Segments: a->0 .. N_s (analytic), N_s .. N1 (radiation+dust+constant; phi = C g), N1 .. N_c (transition of width 0.1), N_c .. 0 (exact CPL history).
(1) While h is in [-2,-3/2] the ratio rho=g'/g of the growing mode stays in [3.38, 4]: with rho' = -(rho^2+(h-1)rho+2h), rho'>0 at 3.38, and (rho-4)' <= -5(rho-4) above 4,
which would make rho-4 blow up towards a -> 0, against rho -> 4. (2) N_s = N1-6: rho(N1) is enclosed by propagating both ends. (3) On [N1,0] phi = phi1 (Y+rho V)+P.
(4) F'<0, R'<0, R>0, E>0, h<0, F>0 and R F'-R'F>0 (<=> m<1 <=> M^2>0) hold on every closed subcell, end points and transition included.
(5) Before N1: phi'=rho phi<0 (Lemma on the growing mode), R'=-9 Om a^-3<0, and m <= (R/|R'|) 4|phi1|/(1-|phi1|) < 1.
phi1 = phi(N1) is a fixed trial number taken from the saved example; the certified object is the exact solution with that number. MATHEMATICAL EXISTENCE EXAMPLES, not fits."""
import sys, time, csv, math; from _path import *; from enclose import *
h, name = sys.argv[1:3]; tag = h.strip('+').replace('+', '_'); t0 = time.time(); O, Z = (ONE, ONE), (0, 0); cfg = json.load(open(ROOT/'configs/final.json', encoding='utf-8'), parse_float=str); p = cfg['desi_dr2_means'][h]; x = '0' if name == 'chain_density' else cfg['complete_history']['matter_deficit'][h]
s = load(f'r05_{tag}')['examples'][name]; T = json.load(open(ROOT/'configs/certificate_trials.json', encoding='utf-8'))['histories'][f'{h}|{name}']; Dl = rat('0.1')
X, a3, a4, L, Om, Or = cpl(p, '3.33', x); Omt = mul(sub(O, rat(x)), Om); c = X(Z, 2); Xc, D1, D2 = c[0], c[1], smul(2, c[2])
X0 = sub(Xc, mul(Dl, sub(sdiv(D1, 2), sdiv(mul(Dl, D2), 12)))); k3 = mul(rat('100'), sub(D1, sdiv(mul(Dl, D2), 3))); k4 = mul(rat('1000'), add(neg(sdiv(D1, 2)), sdiv(mul(Dl, D2), 4)))
def Xt(s, n): s2 = mul(s, s); s3 = mul(s2, s); s4 = mul(s2, s2); v = [add(X0, mul(k3, s3), mul(k4, s4)), add(smul(3, mul(k3, s2)), smul(4, mul(k4, s3))), add(smul(3, mul(k3, s)), smul(6, mul(k4, s2))), add(k3, smul(4, mul(k4, s))), k4]; return (v+[Z]*(n+1))[:n+1]
X0f = lambda s, n: [X0]+[Z]*n; e = lambda q: exp(rat(q)); T3, T4 = mul(a3, e('0.3')), mul(a4, e('0.4')); S3, S4 = mul(T3, e('18')), mul(T4, e('24')); need(X0[0] > 0 and sub(mul(Or, S4), smul(3, X0))[0] >= 0, 'r >= 3 X0 at N_s, hence -2 <= h <= -3/2 at all earlier times')
need(add(rat('8.0444'), smul(-3, div(rat('5.38'), rat('2'))))[1] < 0, "rho' > 0 at rho = 3.38 for h <= -3/2")                    # 3.38^2-3.38 = 8.0444
six = (6*ONE, 6*ONE); ear = Steps(Background(S3, S4, Omt, Or, X0f), six, [[O, Z], [Z, O]], lambda T: [None, None]); y, v = ear.at(six, 0), ear.at(six, 1); rs = []
for r0 in ('3.38', '4'): den = add(y[0], mul(rat(r0), v[0])); need(den[0] > 0, 'denominator'); rs.append(div(add(y[1], mul(rat(r0), v[1])), den))
rho = hull(*rs); src = lambda T: [None, None, der(T[2])]; tr = Steps(Background(T3, T4, Omt, Or, Xt), Dl, [[O, Z], [Z, O], [Z, Z]], src); lo = Steps(Background(a3, a4, Omt, Or, X), L, [list(tr.at(Dl, i)) for i in range(3)], src)
end = [lo.at(L, i)[0] for i in range(3)]; g0 = add(end[0], mul(rho, end[1])); phi1 = num(T['phi_at_N1']) if 'phi_at_N1' in T else num(Fraction(T['growing_mode_today'])*ONE/mid(g0)); W = [phi1, mul(phi1, rho), O]; need(phi1[1] < 0 < rho[0], 'C < 0')
F1max, n1, n2, mm, prof = -(1 << 9999), 0, 0, 0, []
for q, off in ((tr, 0), (lo, 1)):
    need(q.maxR1 < 0 < q.minR and q.minE > 0 and q.maxh < 0, 'background signs')
    for s0, H, c, er, E in q.combo(W):
        d = der(c); *_, R, R1 = q.bg.derived(s0, H, E); a, k = below(lambda l, u: rng(d, l, u)[1]+er, H); need(a is not None, "F'<0"); F1max = max(F1max, a); n1 += k; box = (-er, er)
        f = lambda l, u: (add(rng(c, l, u), box, O), add(rng(d, l, u), box), rng(R, l, u), rng(R1, l, u))
        def m2(l, u): F, G, r, r1 = f(l, u); return sub(mul(r1, F), mul(r, G))[1]
        a, k = below(m2, H); need(a is not None, 'M^2>0'); n2 += k
        for i in range(16): F, G, r, r1 = f(H*i//16, -((-H*(i+1))//16)); need(F[0] > 0, 'F>0'); mm = max(mm, div(mul(r, neg(G)), mul(neg(r1), F))[1])
        prof.append((off, flo(s0), flo(H), [flo(mid(v)) for v in c]))
phi0 = add(*[mul(w, v) for w, v in zip(W, end, strict=True)]); F1_0 = add(*[mul(w, lo.at(L, i)[1]) for i, w in enumerate(W)]); need(add(O, phi0)[0] > 0 and F1_0[1] < 0, 'today'); f1 = mag(phi1); mear = mul(add(sdiv(O, 3), div(smul(4, mul(X0, div(O, T3))), smul(3, Omt))), div((4*f1, 4*f1), (ONE-f1, ONE-f1)))[1]; need(mear < ONE, 'm<1 before the transition')
rows = list(csv.DictReader(open(OUT/f'profile_{tag}_{name}.csv'))); Lf, dev, ns = flo(L[0]), 0., 0                                          # comparison with the saved numerical profile
for r in rows:
    N = -math.log1p(float(r['z'])); off = 1 if N >= -Lf-1e-12 else 0; s_ = N+Lf+(0 if off else .1)
    if s_ < -1e-9: continue
    b = [q for q in prof if q[0] == off and q[1]-1e-9 <= s_ <= q[1]+q[2]+1e-9][0]; dev = max(dev, abs(sum(k*(s_-b[1])**i for i, k in enumerate(b[3]))-float(r['f_R']))); ns += 1
need(dev < 1e-8, 'saved profile'); o = dict(history=h, example=name, density_group='fixed chain density' if x == '0' else 'adjusted density', matter_deficit=float(x), certified={k: 'every epoch 0 < a <= 1' for k in ('F>0', 'f_RR>0', 'M^2>0', "F'<0", "R'<0")}, not_certified=['agreement with any data', 'linear growth and lensing', 'screening and local tests', 'a > 1', 'optimality of the amplitude'],
    fR0_enclosure=[dec(phi0[0], 12, False), dec(phi0[1], 12, True)], Fprime_today_enclosure=[dec(F1_0[0], 12, False), dec(F1_0[1], 12, True)], max_Fprime_upper_after_transition_start=flup(F1max), max_dRdN_upper_after_transition_start=max(flup(tr.maxR1), flup(lo.maxR1)), max_m_upper=float(dec(max(mm, mear), 6, True)), max_m_upper_before_transition=flup(mear), growing_mode_ratio_at_N1=[dec(rho[0], 14, False), dec(rho[1], 14, True)], phi_at_N1=flo(phi1[0]), z_N1=math.exp(Lf+.1)-1, z_N_s=math.exp(Lf+6.1)-1, subcells=[n1, n2], saved_abs_fR0=s['abs_fR0'], compared_rows=ns, max_abs_fR_minus_saved_profile=dev, seconds=round(time.time()-t0, 1))
save(f'r12_{tag}_{name}', o)
# console: values of the saved record, printed as they are in the JSON file (no format specifier: a second rounding could break a bound)
print(f"{o['history']} {o['example']}: PROVED for 0<a<=1: F>0, f_RR>0, M^2>0, F'<0, R'<0 | f_R0 in {o['fR0_enclosure']} | m < {o['max_m_upper']} | F' < {o['max_Fprime_upper_after_transition_start']} for z < {o['z_N1']} | descriptive: largest difference to the saved profile {o['max_abs_fR_minus_saved_profile']}")
