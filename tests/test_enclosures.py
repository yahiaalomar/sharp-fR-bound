"""Regression tests for the defect found by the read-only audit: sums of Taylor models of unequal length were formed with zip, which dropped the highest coefficient, the one
that carries the remainder. The tests check CONTAINMENT of exact values (rational brackets, tests/exact_reference.py), not agreement of two programs."""
import sys, json, pathlib, random, itertools, os, subprocess, shutil; from fractions import Fraction as Q; import pytest
ROOT = pathlib.Path(__file__).resolve().parents[1]; SRC = ROOT/'scripts/final'; sys.path[:0] = [str(SRC), str(ROOT/'tests')]
import enclose as en, exact_reference as ex; from enclose import ONE
O, Z, H = (ONE, ONE), (0, 0), ONE >> 4; CFG = json.load(open(ROOT/'configs/final.json', encoding='utf-8'), parse_float=str)['desi_dr2_means']; CFG = {k: v for k, v in CFG.items() if isinstance(v, list)}; q = lambda n: Q(n, ONE)
inside = lambda ref, v: q(v[0]) <= ref[0] and ref[1] <= q(v[1])                              # the whole bracket of the true value lies in the enclosure
truncating = lambda *p: [en.add(*c) for c in zip(*p)]                                        # the original defect
def zero_last(*p): r = [en.add(*c) for c in itertools.zip_longest(*p, fillvalue=Z)]; r[-1] = Z; return r      # the same loss without a change of length
def dust(): return en.Background(O, O, O, Z, lambda s, n: [Z]*(n+1))
def misses(bg, ref, s0, times=8):
    """names of the models that do not contain the true value somewhere on the step"""
    E = bg.model(s0, H, 38)[1]; m = dict(zip(ex.NAMES, [E, *bg.derived(s0, H, E)], strict=True)); bad = {}
    for i in range(times+1):
        t = H*i//times; v = ref(q(s0+t))
        for k in ex.NAMES: bad[k] = bad.get(k, 0)+(not inside(v[k], en.ev(m[k], (t, t))))
    return {k for k in bad if bad[k]}
def unguarded(bg, s0, summing):
    """the models as the old code built them, without the run-time checks of Background.derived"""
    E = bg.model(s0, H, 38)[1]; E1 = en.der(E); E2 = en.der(E1); k = lambda c, p: [en.smul(c, x) for x in p]; return dict(G=summing([en.sdiv(x, 2) for x in E1], [en.neg(x) for x in E]), R=summing(k(12, E), k(3, E1)), **{"R'": summing(k(12, E1), k(3, E2))})

def test_reference_brackets_are_tight_and_correct():
    import mpmath as mp; mp.mp.dps = 170; f = lambda x: mp.mpf(x.numerator)/x.denominator; near = lambda b, v: b[0] <= b[1] and b[1]-b[0] < Q(1, 1 << 450) and abs(f(b[0])-v) < abs(v)*mp.mpf(10)**-130
    for x in ('-7.3', '-0.4', '0', '0.03', '2.5', '20'): assert near(ex.exp((Q(x), Q(x))), mp.exp(f(Q(x))))
    assert near(ex.ln(Q('3.33')), mp.log(mp.mpf('3.33')))
    w0, wa, Om = CFG['+Union3']; r = ex.CPL(w0, wa, Om, '3.33'); a = [mp.mpf(v) for v in (w0, wa, Om)]; Or = mp.mpf('9.1e-5')
    E = lambda N: a[2]*mp.exp(-3*N)+Or*mp.exp(-4*N)+(1-a[2]-Or)*mp.exp(-3*(1+a[0]+a[1])*N-3*a[1]*(1-mp.exp(N))); s = Q(3, 7); N = f(s)-mp.log(mp.mpf('3.33')); v = r(s)
    assert near(v['E'], E(N)); h = mp.mpf(10)**-25; assert abs(f(v["E'"][0])-(E(N+h)-E(N-h))/(2*h)) < 1e-45 and abs(f(v["E''"][0])-(E(N+h)-2*E(N)+E(N-h))/h**2) < 1e-45

def test_sum_of_polynomials_of_unequal_length_encloses():
    g = random.Random(11); lost = 0
    for _ in range(400):
        P = []
        for n in (g.randint(1, 9) for _ in range(g.randint(2, 4))): P.append([tuple(sorted((g.randint(-3*ONE, 3*ONE), g.randint(-3*ONE, 3*ONE)))) for _ in range(n)])
        S = en.padd(*P); assert len(S) == max(map(len, P)); t = Q(g.randint(0, 64), 64); T = (int(t*ONE),)*2
        member = sum(sum(q(g.randint(*x))*t**k for k, x in enumerate(p)) for p in P); assert q(en.ev(S, T)[0]) <= member <= q(en.ev(S, T)[1])      # any member, exact rational arithmetic
        top = sum(sum(q(x[1])*t**k for k, x in enumerate(p)) for p in P); lost += not top <= q(en.ev(truncating(*P), T)[1])
    assert lost > 100                                                                          # the original way of summing fails this test

@pytest.mark.parametrize('s0', [0, 1, 5, 17, 40, 95])
def test_pure_dust_models_enclose(s0):
    assert misses(dust(), ex.dust, s0*H) == set()
@pytest.mark.parametrize('h', CFG)
@pytest.mark.parametrize('zc1', ['2', '3.33'])
def test_production_CPL_models_enclose(h, zc1):
    X, a3, a4, L, Om, Or = en.cpl(CFG[h], zc1); bg = en.Background(a3, a4, Om, Or, X); ref = ex.CPL(*CFG[h], zc1); s0 = 0
    while s0+H <= L[1]: assert misses(bg, ref, s0, 4) == set(), s0/ONE; s0 += H
@pytest.mark.parametrize('h', CFG)
@pytest.mark.parametrize('name', ['chain_density', 'adjusted_density'])
def test_backgrounds_of_the_complete_histories_enclose(monkeypatch, h, name):
    """the backgrounds that r12 really uses (its own source up to the first solution): early era, transition, CPL part. Here the original sums gave false enclosures of R and R'"""
    monkeypatch.setattr(sys, 'argv', ['r12', h, name]); monkeypatch.setenv('FR_FINAL_OUT', str(ROOT/'results/final')); g = {'__name__': 'r12_setup'}; t = (SRC/'r12_history_proof.py').read_text(encoding='utf-8'); assert t.count('six = (') == 1; exec(t.split('six = (')[0], g)
    B, x = en.Background, g['x']; ref, cpl = ex.Complete(*CFG[h], x), ex.CPL(*CFG[h], '3.33'); early, tr, late = B(g['S3'], g['S4'], g['Omt'], g['Or'], g['X0f']), B(g['T3'], g['T4'], g['Omt'], g['Or'], g['Xt']), B(g['a3'], g['a4'], g['Omt'], g['Or'], g['X'])
    for i in (0, 1, 7, 20, 41, 60, 95): assert misses(early, lambda s: ref(s-Q('6.1')), i*H, 4) == set(), i
    lost = {k: 0 for k in ('G', 'R', "R'")}; old = unguarded(tr, 0, truncating)
    for i in range(33):
        s = H*i//32; v = ref(q(s)-Q('0.1'))
        for k in lost: lost[k] += not inside(v[k], en.ev(old[k], (s, s)))
    assert misses(tr, lambda s: ref(s-Q('0.1')), 0, 32) == set() and misses(tr, lambda s: ref(s-Q('0.1')), en.rat('0.0375')[0], 16) == set() and lost['R'] > 0 and lost["R'"] > 0
    for i in range(0, 19, 3): assert misses(late, cpl, i*H, 4) == set(), i
def test_dust_ranges_enclose_on_whole_cells():
    """the ranges used by the proofs, on random subcells: the exact extremes (E, R fall, G and R' rise) must lie inside"""
    g = random.Random(5); bg = dust(); E = bg.model(0, H, 38)[1]; m = dict(zip(ex.NAMES, [E, *bg.derived(0, H, E)], strict=True))
    for _ in range(25):
        a, b = sorted((g.randint(0, H), g.randint(0, H))); va, vb = ex.dust(q(a)), ex.dust(q(b))
        for k in ('E', 'G', 'R', "R'"): w = en.rng(m[k], a, b); assert inside(va[k], w) and inside(vb[k], w), k
def test_solution_encloses_exact_dust_solution():
    """pure dust, E = a^-3: u = 1 solves E u''+(E'/2-E)u'+E'u = -S with S = -E' = 3a^-3 exactly"""
    st = en.Steps(dust(), en.ln('3.33'), [[O, Z]], lambda T: [[en.smul(3, v) for v in T[0]]]); u, u1 = st.at(en.ln('3.33'), 0); assert u[0] <= ONE <= u[1] and u1[0] <= 0 <= u1[1] and u[1]-u[0] < ONE >> 60

@pytest.mark.parametrize('broken', [truncating, zero_last])
def test_containment_fails_without_the_highest_term(broken):
    """the same comparison as above must expose the defect: R and R' of pure dust leave the enclosure"""
    m = unguarded(dust(), 0, broken); out = {k: sum(not inside(ex.dust(q(H*i//8))[k], en.ev(m[k], (H*i//8,)*2)) for i in range(9)) for k in m}; assert out['R'] > 0 and out["R'"] > 0, out
    good = unguarded(dust(), 0, en.padd); assert all(inside(ex.dust(q(H*i//8))[k], en.ev(good[k], (H*i//8,)*2)) for k in good for i in range(9))
@pytest.mark.parametrize('broken,message', [(truncating, 'coefficient of a combined model is missing'), (zero_last, 'excludes the true value')])
def test_run_time_guard_rejects_invalid_models(monkeypatch, broken, message):
    bg = dust(); E = bg.model(0, H, 38)[1]; monkeypatch.setattr(en, 'padd', broken)
    with pytest.raises(en.NotCertified, match=message): bg.derived(0, H, E)
    with pytest.raises(en.NotCertified): en.Steps(dust(), (H, H), [[O, Z]], lambda T: [None])

GOOD = "zip_longest(*p, fillvalue=(0, 0))]"; LENGTH = "need(len(G) == len(R) == len(E) and len(R1) == len(E1) == len(E)-1, 'a coefficient of a combined model is missing')"
@pytest.mark.parametrize('script,args,edits', [
    ('r11_certificate.py', ('+Union3', '2.33'), [(GOOD, 'zip(*p)]')]),
    ('r13_matter_content.py', ('fluid', '+Union3'), [(GOOD, 'zip(*p)]')]),
    ('r12_history_proof.py', ('+Pantheon+', 'adjusted_density'), [(GOOD, 'zip(*p)]')]),
    ('r12_history_proof.py', ('+Pantheon+', 'adjusted_density'), [(GOOD, 'zip(*p)]'), (LENGTH, 'pass')])])
def test_proof_scripts_stop_on_an_invalid_enclosure(tmp_path, script, args, edits):
    """the committed scripts, run with the original defect put back, must end with NotCertified and write no result; in the last case the length check is removed too"""
    d = tmp_path/'scripts/final'; shutil.copytree(SRC, d, ignore=shutil.ignore_patterns('__pycache__')); shutil.copytree(ROOT/'configs', tmp_path/'configs'); shutil.copytree(ROOT/'src', tmp_path/'src', ignore=shutil.ignore_patterns('__pycache__')); o = tmp_path/'out'; o.mkdir()
    for f in [*(ROOT/'results/final').glob('r05_*.json'), *(ROOT/'results/final').glob('profile_*.csv')]: shutil.copy(f, o)
    t = (d/'enclose.py').read_text(encoding='utf-8')
    for a, b in edits: assert t.count(a) == 1, a; t = t.replace(a, b)
    (d/'enclose.py').write_text(t, encoding='utf-8'); r = subprocess.run([sys.executable, '-O', str(d/script), *args], env=dict(os.environ, FR_FINAL_OUT=str(o), PYTHONUTF8='1', PYTHONDONTWRITEBYTECODE='1'), capture_output=True, text=True, encoding='utf-8')
    assert r.returncode != 0 and 'NotCertified' in r.stderr and 'PROVED' not in r.stdout and not list(o.glob(script[:3]+'*')), r.stderr[-300:]

def test_no_silent_zip_in_the_proof_code():
    """every zip in the scripts that prove something either checks the lengths or is the padded sum"""
    import ast
    for n in ('enclose', 'r11_certificate', 'r12_history_proof', 'r13_matter_content'):
        for c in ast.walk(ast.parse((SRC/f'{n}.py').read_text(encoding='utf-8'))):
            if isinstance(c, ast.Call) and getattr(c.func, 'id', '') == 'zip': assert any(k.arg == 'strict' and k.value.value is True for k in c.keywords), (n, c.lineno)
def test_reported_bounds_are_outward():
    g = random.Random(3)
    for _ in range(3000):
        n = g.randint(-(1 << g.randint(1, 460)), 1 << g.randint(1, 460)); assert Q(en.fldn(n)) <= q(n) <= Q(en.flup(n)); assert Q(en.dec(n, 14, False)) <= q(n) <= Q(en.dec(n, 14, True))
