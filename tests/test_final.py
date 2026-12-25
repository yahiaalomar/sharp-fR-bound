"""Fast consistency tests of the final-stage outputs (python -m pytest tests/test_final.py). The full recomputation is scripts/final/run_all.py --check."""
import sys, json, pathlib, re, csv; import numpy as np, pytest
ROOT = pathlib.Path(__file__).resolve().parents[1]; sys.path.insert(0, str(ROOT/'src')); OUT = ROOT/'results/final'; load = lambda n: json.load(open(OUT/f'{n}.json', encoding='utf-8')); H = ['DESI_CMB', 'Pantheon', 'Union3', 'DESY5']
@pytest.mark.parametrize('h', H)
@pytest.mark.parametrize('z', ['1.0', '2.33'])
def test_historical_numerical_certificate(h, z):
    from designer_fr.kbound import K_of; c = load(f'r02_{h}_{z}'); lo, hi = float(c['lower']), float(c['upper']); assert 0 < hi-lo < 1e-9 and float(c['certified_max_Fprime']) < 0 and c['max_dRdN'] < 0 and c['min_E'] > 0
    p = json.load(open(ROOT/'configs/final.json', encoding='utf-8'))['desi_dr2_means'][c['history']]; k = K_of(*p, Or=9.1e-5, zc=float(z), n=128); assert -2e-6 < k-lo < 1e-9+hi-lo          # the grid value errs on the low side
@pytest.mark.parametrize('h', H)
@pytest.mark.parametrize('z', ['1.0', '2.33'])
def test_proof_of_K(h, z):
    from fractions import Fraction as Q; n, o = load(f'r11_{h}_{z}'), load(f'r02_{h}_{z}'); lo, hi = Q(n['lower']), Q(n['upper']); a, b = map(Q, n['printed_bracket']); assert a <= lo <= hi <= b and hi-lo < Q('1e-9') and Q(o['lower']) <= hi and lo <= Q(o['upper'])
    c = n['certified']; assert c['K_enclosure'] and c['Rprime_negative'] and c['E_positive'] and c['R_positive'] and not c['contact_redshift'] and not c['Fprime_today_is_zero']
    row = next(l for l in (ROOT/'paper/generated/tab_certified.tex').read_text(encoding='utf-8').splitlines() if l.split(' & ')[0].replace('\\quad', '').strip('+') == h.replace('_', '+')); assert '['+', '.join(n['printed_bracket'])+']' in row
def test_proof_is_reproduced_and_can_fail(tmp_path):
    import subprocess, os; env = dict(os.environ, FR_FINAL_OUT=str(tmp_path), PYTHONUTF8='1', PYTHONDONTWRITEBYTECODE='1'); run = lambda f: subprocess.run([sys.executable, '-O', str(f), '+Pantheon+', '1.0'], env=env, capture_output=True, text=True); src = ROOT/'scripts/final/r11_certificate.py'
    r = run(src); assert r.returncode == 0, r.stderr; n = json.load(open(tmp_path/'r11_Pantheon_1.0.json')); o = load('r11_Pantheon_1.0'); assert (n['lower'], n['upper']) == (o['lower'], o['upper'])
    t = src.read_text(encoding='utf-8'); a = "num(tr['w_dust'])"; assert t.count(a) == 1; bad = tmp_path/'bad.py'; bad.write_text(f"import sys; sys.path.insert(0, {str(src.parent)!r})\n"+t.replace(a, "num(float(tr['w_dust'])*.9999999)"), encoding='utf-8'); r = run(bad); assert r.returncode and 'NotCertified' in r.stderr      # infeasible trial, assertions switched off by -O
@pytest.mark.parametrize('h', H)
@pytest.mark.parametrize('x', ['chain_density', 'adjusted_density'])
def test_proof_of_histories(h, x):
    n, e = load(f'r12_{h}_{x}'), load(f'r05_{h}')['examples'][x]; lo, hi = map(float, n['fR0_enclosure']); assert lo-1e-10 < -e['abs_fR0'] < hi+1e-10 and set(n['certified']) == {'F>0', 'f_RR>0', 'M^2>0', "F'<0", "R'<0"} and n['max_m_upper'] < 1 and n['max_m_upper'] >= e['max_m'] and n['max_Fprime_upper_after_transition_start'] < 0 and (n['density_group'] == 'fixed chain density') == (x == 'chain_density')
def test_matter_content():
    n = load('r13_neutrino'); assert n['forward_models']['min_drop_minus_K'] > 0 and n['engine_basis_vs_separate_integration'] < 1e-6 and abs(n['omega_nu_h2_engine']/n['omega_nu_h2_CAMB_formula']-1) < 1e-3
    for v in load('r13_neutrino_chains').values(): assert v['max_abs_K_minus_stored'] < 1e-6 and -1e-9 < v['max_lowering_by_the_neutrino_column'] < 2e-5
    for h in H: f = load(f'r13_fluid_{h}'); assert float(f['certified_lower']) <= float(f['certified_upper']) < float(load(f'r11_{h}_2.33')['lower']) and f['counterexample_certified'] and abs(f['numerical_not_certified']['K_by_w']['-0.95']-float(f['certified_lower'])) < 1e-6
    assert round(float(load('r13_fluid_DESI_CMB')['certified_lower']), 3) == .012
@pytest.mark.parametrize('h', H)
def test_complete_histories(h):
    for name, e in load(f'r05_{h}')['examples'].items():
        assert e['conditions_hold'] and e['drop_from_2p33'] >= load(f'r05_{h}')['K'] and e['E_low_z_equals_CPL'] < 1e-12
        r = np.array([[float(v) for v in q.values()] for q in csv.DictReader(open(OUT/f'profile_{h}_{name}.csv'))]); z, F, fR, fRR, m = r[:, 0], r[:, 3], r[:, 4], r[:, 5], r[:, 6]; assert (F > 0).all() and (fRR > 0).all() and (m < 1).all() and (np.diff(fR) <= 1e-12).all() and abs(-fR[-1]-e['abs_fR0']) < 1e-8
def test_two_solvers():
    for h in H:
        for r in load(f'r04_table_{h}')[:7]: assert abs(r['abs_fR0']-r['abs_fR0_solver1']) < 5e-4
def test_battye():
    for r in load('r06_battye'): assert r['least_max_B'] >= r['floor_from_K'] and abs(r['least_max_B']-r['least_max_B_collocation']) < 3e-4 and abs(r['int_epsB']-r['lnF_ratio']) < 1e-5
def test_adversarial():
    r = load('r03_random'); assert r['used'] >= 300 and r['min_drop_minus_K'] > 0
    for r in load('r03_models'): assert r['drop_1.0'] >= r['K_1.0'] and r['drop_2.33'] >= r['K_2.33']
def test_chain_statistics():
    old = json.load(open(ROOT/'results/stage2_final/g3_summary.json'))
    for k, v in load('r08_stats').items(): assert v['stored_difference'] < 1e-5 and v['burnin30_max_shift_sigma'] < .05
    for v in load('r08_recompute').values(): assert v['status_identical'] and v['max_abs_difference'] < 1e-7
    for v in load('r08_raw').values(): assert v['checksum_ok'] == v['identical'] == 4
def test_manuscript_numbers():
    t = re.sub(r'(?m)^%.*$', '', (ROOT/'paper/manuscript.tex').read_text(encoding='utf-8')); n = (ROOT/'paper/generated/numbers.tex').read_text(encoding='utf-8'); keys = set(re.findall(r'namedef\{val@([^}]*)\}', n)); used = set(re.findall(r'\\val\{([^}]*)\}', t)); assert used and used <= keys
    bib = set(re.findall(r'@\w+\{([^,]+),', (ROOT/'paper/references.bib').read_text(encoding='utf-8'))); cited = {c.strip() for g in re.findall(r'\\cite\{([^}]*)\}', t) for c in g.split(',')}; assert cited == bib
    lab = set(re.findall(r'\\label\{([^}]*)\}', t)); tabs = ''.join(f.read_text(encoding='utf-8') for f in (ROOT/'paper/generated').glob('tab_*.tex')); assert set(re.findall(r'\\(?:eq)?ref\{([^}]*)\}', t+tabs)) <= lab
