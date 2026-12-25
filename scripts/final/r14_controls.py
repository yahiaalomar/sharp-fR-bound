"""Controls of the proofs in r11-r13. (a) containment of random operations, mpmath iv and enclose.py, against 200-digit arithmetic; (b) exact solution F=1 of a LCDM history;
(c) false inputs must be rejected, by both certificates; (d) r02 with doubled precision: size of its non-outward rounding steps. usage: r14_controls.py own | r02 <0..3>"""
import sys, os, math, random, tempfile, pathlib, subprocess, json; from fractions import Fraction; ROOT = pathlib.Path(__file__).resolve().parents[2]
def own():
    import mpmath as mp; from mpmath import iv; from enclose import P, ONE, mul, div, exp, Steps, Background, cpl, rat, add, smul, der, rng, below; mp.mp.dps = 200; iv.dps = 40; g = random.Random(7); n = 20000; mine, lib, worst = {}, {}, 0; f = lambda v: int(mp.floor(mp.mpf(v)*ONE))
    for _ in range(n):
        x, y, w, k = g.uniform(-3, 3), g.uniform(.1, 4), g.choice((0, 0, 1e-3, .5)), g.randint(-6, 15); X, Y = mp.mpf(x), mp.mpf(y); V, W = iv.mpf([x, x+w]), iv.mpf([y, y+w]); A, B = (f(x), f(x+w)), (f(y), f(y+w)); X_, Y_ = mp.mpf(A[0])/ONE, mp.mpf(B[0])/ONE
        for m, o, t in (('mul', mul(A, B), X_*Y_), ('div', div(A, B), X_/Y_), ('exp', exp(A), mp.exp(X_))): mine[m] = mine.get(m, 0)+(not mp.mpf(o[0])/ONE <= t <= mp.mpf(o[1])/ONE)
        for m, o, t in (('mul', V*W, X*Y), ('div', V/W, X/Y), ('exp', iv.exp(V), mp.exp(X)), ('log', iv.log(W), mp.log(Y)), ('pow', W**k, Y**k)):
            u = not mp.mpf(o.a) <= t <= mp.mpf(o.b); lib[m] = lib.get(m, 0)+u
            if u: worst = max(worst, min(abs(mp.mpf(o.a)-t), abs(mp.mpf(o.b)-t))/abs(t))
    print(f'(a) containment violations in {n} random draws per operation: enclose.py {mine}; mpmath iv {lib}, largest relative miss {mp.nstr(worst, 3)}'); assert not any(mine.values())
    for x in (-0.7092562690615587, -0.5263784577814903, -2.6116911991451106):                          # fixed inputs, found by a random search over 45000 draws (9 misses)
        o = iv.exp(iv.mpf(x)); t = mp.exp(mp.mpf(x)); q = Fraction(x)*ONE; m = exp((q.numerator//q.denominator, -(-q.numerator//q.denominator))); ref = sum(Fraction(x)**k/math.factorial(k) for k in range(200)); L_, U_ = [Fraction(*mp.libmp.to_rational(v._mpi_[0])) for v in (o.a, o.b)]
        print(f'(a) mpmath iv.exp({x}) at 40 digits: true value inside = {bool(L_ <= ref <= U_)} (exact rational Taylor sum), relative miss {float(max(ref-U_, L_-ref, 0)/ref):.1e}; enclose.py inside = {Fraction(m[0], ONE) <= ref <= Fraction(m[1], ONE)}')
    X, a3, a4, L, Om, Or = cpl(('-1', '0', '0.31'), '3.33'); O, Z = (ONE, ONE), (0, 0); q = Steps(Background(a3, a4, Om, Or, X), L, [[O, Z], [Z, O], [Z, Z], [Z, Z]], lambda T: [None, None, [smul(3, v) for v in T[0]], [smul(4, v) for v in T[1]]]); e = [q.at(L, i) for i in range(4)]; F = [add(e[0][j], mul(Om, e[2][j]), mul(Or, e[3][j])) for j in (0, 1)]
    print(f'(b) LCDM history, exact solution F=1, F\'=0: enclosure of F(0)-1 = [{float((F[0][0]-ONE)/ONE):.1e}, {float((F[0][1]-ONE)/ONE):.1e}], F\'(0) = [{float(F[1][0]/ONE):.1e}, {float(F[1][1]/ONE):.1e}]'); assert F[0][0] <= ONE <= F[0][1] and F[1][0] <= 0 <= F[1][1]
    from enclose import exp, sdiv, ev, pmul, NotCertified, need, num                     # second exact solution: E = a^-3, growing mode a^s, s = (5+sqrt73)/4
    X, a3, a4, L, _, _ = cpl(('-1', '0', '0.31'), '3.33'); q = Steps(Background(a3, a4, O, Z, lambda s, n: [Z]*(n+1)), L, [[O, Z], [Z, O]], lambda T: [None, None]); s_ = (5+mp.sqrt(73))/4; v = [q.at(L, i)[0] for i in (0, 1)]; t = mp.mpf('3.33')**s_; lo, hi = [mp.mpf(v[0][j])/ONE+s_*mp.mpf(v[1][j])/ONE for j in (0, 1)]; print(f'(b) dust only: growing mode a^s enclosed = {bool(lo <= t <= hi)}, relative width {mp.nstr((hi-lo)/t, 2)}'); assert lo <= t <= hi
    miss = 0                                                                            # polynomial range and folded product at random points
    for _ in range(300):
        c = [(f(u), f(u)) for u in (g.uniform(-2, 2) for _ in range(12))]; e = [(f(u), f(u)) for u in (g.uniform(-2, 2) for _ in range(9))]; l, u = sorted((f(g.uniform(0, .9)), f(g.uniform(0, .9)))); B = rng(c, l, u); H = f(.9); M = pmul(c, e, 8, H)
        for _ in range(5): t = g.randint(l, u); V = ev(c, (t, t)); miss += not (B[0] <= V[1] and V[0] <= B[1]); w = mul(V, ev(e, (t, t))); m = ev(M, (t, t)); miss += not (m[0] <= w[1] and w[0] <= m[1])
    print(f'(a) polynomial range and folded product, 3000 random points: {miss} violations'); assert not miss
    try: need(False, 'x'); ok = False
    except NotCertified: ok = True
    print(f'(c) a failed condition raises an exception even with python -O: {ok}'); assert ok
    # (c) a dust density 0.1% below the optimum, and exactly at the edge of feasibility plus 1e-7, must fail F'<0
    J = json.load(open(ROOT/'results/final/r02_Union3_2.33.json')); p = ('-0.667', '-1.09', '0.3275'); X, a3, a4, L, Om, Or = cpl(p, '3.33'); q = Steps(Background(a3, a4, Om, Or, X), L, [[O, Z], [Z, O], [Z, Z]], lambda T: [None, None, [smul(3, v) for v in T[0]]])
    for k in (1, .999, 1-1e-7):
        W = [O, rat(f"{J['b']:.25f}"), rat(f"{J['w_dust']*k:.25f}")]; ok = all(below(lambda lo, hi: rng(der(c), lo, hi)[1]+er, H, 30)[0] is not None for s0, H, c, er, E in q.combo(W)); print(f'(c) dust density x {k}: F\'<0 certified = {ok}'); assert ok == (k == 1)
def run(edit, tag):
    s = (ROOT/'scripts/final/r02_certificate.py').read_text(encoding='utf-8')
    for a, b in edit: assert s.count(a) == 1, a; s = s.replace(a, b)
    d = pathlib.Path(tempfile.mkdtemp()); s = s.replace('from _path import *', f'sys.path.insert(0, {str(ROOT/"scripts/final")!r}); from _path import *'); (d/'t.py').write_text(s, encoding='utf-8'); r = subprocess.run([sys.executable, str(d/'t.py'), '+Union3', '2.33'], env=dict(os.environ, FR_FINAL_OUT=str(d), PYTHONDONTWRITEBYTECODE='1', PYTHONUTF8='1'), capture_output=True, text=True); f = list(d.glob('r02*.json')); o = json.load(open(f[0])) if f else None
    print(f'{tag}: ' + (f"lower {o['lower']} upper {o['upper']} width {o['width']:.3e} solution error {o['solution_error']:.1e}" if o else ('REJECTED, ' if 'AssertionError' in r.stderr else f'NO RESULT, exit code {r.returncode}, ') + (r.stderr.strip().splitlines() or ['no message'])[-1][:160])); return o
def r02():
    jobs = [([], '(d) r02 unchanged'), ([('mp.mp.dps = 45; iv.dps = 40', 'mp.mp.dps = 90; iv.dps = 80')], '(d) r02 with 80/90 digits'), ([('m*(3*d*d*iv.mpf(q[1]))', "m*(3*d*d*iv.mpf(q[1])*iv.mpf('1.001'))")], '(c) r02, dust source wrong by 0.1% in the residual'), ([('th = [one]+th;', 'th = [one, -abs(th[0])-one]+th[1:];')], '(c) r02, dual function with u(1)<0')]
    i = int(sys.argv[2]); o = run(*jobs[i]); assert (o is None) == (i > 1), 'a wrong certificate was accepted or a correct one failed'
globals()[sys.argv[1]]()
