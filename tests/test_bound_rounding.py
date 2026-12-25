"""Every computed number in the manuscript text is classified here as a lower bound, an upper bound or a value. Bounds must be rounded in the safe direction; a number that is
used but not classified fails the test. The unrounded values are taken from the result files again, not from the table generator."""
import json, pathlib, re, math; from fractions import Fraction as Q; import pytest
ROOT = pathlib.Path(__file__).resolve().parents[1]; OUT = ROOT/'results/final'; load = lambda n: json.load(open(OUT/f'{n}.json', encoding='utf-8')); H = {'cmb': 'DESI_CMB', 'pan': 'Pantheon', 'uni': 'Union3', 'des': 'DESY5'}
NAME = {'cmb': 'DESI+CMB', 'pan': '+Pantheon+', 'uni': '+Union3', 'des': '+DESY5'}
TEX = re.sub(r'(?m)^%.*$', '', (ROOT/'paper/manuscript.tex').read_text(encoding='utf-8')); V = dict(re.findall(r'namedef\{val@([^}]*)\}\{(.*)\}\n', (ROOT/'paper/generated/numbers.tex').read_text(encoding='utf-8')))
def number(s): m = re.fullmatch(r'(-?[\d.]+)?(?:\\times)?(?:10\^\{(-?\d+)\})?', s); return Q(m[1] or 1)*Q(10)**int(m[2] or 0)
K = {(k, z): load(f'r11_{h}_{z}') for k, h in H.items() for z in ('1.0', '2.33')}; low = lambda k, z: 100*Q(K[k, z]['lower']); r2, st = {(k, z): load(f'r02_{h}_{z}') for k, h in H.items() for z in ('1.0', '2.33')}, load('r08_stats')
E4 = {k: load(f'r04_table_{h}') for k, h in H.items()}; ratio = [Q(load(f'r05_{h}')['examples']['adjusted_density']['ratio_to_K']) for h in H.values()]; rnd = load('r03_random'); h12 = [load(f'r12_{h}_{x}') for h in H.values() for x in ('chain_density', 'adjusted_density')]; u = r2['uni', '2.33']
f0 = lambda i, w: w(Q(E4[k][i]['abs_fR0']) for k in H)
LOWER = {**{f'K2pc:{k}': low(k, '2.33') for k in H}, 'K1pc:min': min(low(k, '1.0') for k in H), 'K1pc:max': max(low(k, '1.0') for k in H), 'K2pc:min': min(low(k, '2.33') for k in H), 'K2pc:max': max(low(k, '2.33') for k in H),
    'E:cpl:min': f0(0, min), 'E:cpl:max': f0(0, max), 'E:z2:min': f0(4, min), 'E:z2:max': f0(4, max), 'rand:min': Q(rnd['min_drop_minus_K']), 'chain:neffmin': Q(min(v['neff'] for v in st.values())), 'winf:min': None}
UPPER = {'cert:width': max(Q(c['upper'])-Q(c['lower']) for c in K.values()), 'cert:maxRp': Q(max(c['max_dRdN_upper'] for c in K.values())), 'cert:Fp0': Q(max(b['abs_Fprime_below'] for c in K.values() for b in c['bound_on_abs_Fprime_of_the_minimiser'])),
    'cert:griderr': max(abs(Q(r2[q]['engine_grid128'])-Q(K[q]['lower'])) for q in K), 'cert:unioverlap': Q(u['grid_minimiser_max_Fprime']), 'chain:burnshift': Q(max(v['burnin30_max_shift_sigma'] for v in st.values())), 'chain:Rmaxpc': 100*Q(max(st[f'{n}|{z}']['frac_Rprime_nonneg'] for n in NAME.values() for z in ('1.0', '2.33'))),
    'chain:indep': Q(max(v['max_abs_difference'] for v in load('r08_independent').values())), 'ratio:min': min(ratio), 'ratio:max': max(ratio), 'rand:max': Q(rnd['max_ratio']), 'mmax': Q(max(load('r03_misc')[f'm {n} 2.33']['max_m'] for n in NAME.values())),
    'E:solverdiff': max(abs(Q(r['abs_fR0'])-Q(r['abs_fR0_solver1'])) for k in H for r in E4[k][:7]), 'nu:col': Q(max(v['max_lowering_by_the_neutrino_column'] for v in load('r13_neutrino_chains').values())), 'nu:mean': 100*Q(max(abs(v['relative_difference_to_that']) for v in load('r13_neutrino')['mean_histories'].values())),
    'hist:m': Q(max(v['max_m_upper'] for v in h12)), 'hist:zs': Q(max(v['z_N_s'] for v in h12)), 'winf:max': None}                    # hist:zs: the claim is made for z ABOVE the printed number
VALUES = {'B2:max', 'B2:min', 'DM:max', 'DM:min', 'E:same:max', 'E:same:min', 'EB:cpl:max', 'EB:cpl:min', 'Em:cpl:max', 'Kw-0.98', 'Kw-1.02', 'Kz0.5:cmb', 'Kz1:cmb', 'Kz2:cmb', 'P2lo95:desz', 'P2lo95:des', 'P2median:cmb', 'P2median:desz', 'P2median:des', 'P2median:pan', 'Qcpl:cmb', 'Qcpl:des', 'Qcpl:pan', 'Qcpl:uni',
    'Qcplbad:pan', 'Qz2:cmb', 'Qz2:des', 'Qz2:pan', 'Qz2:uni', 'cert:uniondiff', 'chain:edgepc', 'chain:indeprows', 'chain:rows', 'deficitpc:max', 'deficitpc:min', 'g001pc:max', 'g001pc:min', 'g01pc:max', 'g01pc:min', 'nu:models', 'nu:rows', 'rand:n', 'rs:max', 'rs:min', 'sig:max', 'sig:min', 'sigOm:max', 'sigOm:min',
    'sign:a', 'sign:b', 'thc:hi', 'thc:lo', 'theta:max', 'theta:min', 'thr'}      # descriptive, rounded to nearest
cfg = json.load(open(ROOT/'configs/final.json', encoding='utf-8'), parse_float=str)['desi_dr2_means']; w = [Q(cfg[n][0])+Q(cfg[n][1]) for n in NAME.values()]; LOWER['winf:min'], UPPER['winf:max'] = min(w), max(w)
def test_every_number_in_the_text_is_classified():
    used = set(re.findall(r'\\val\{([^}]*)\}', TEX)); assert used == set(LOWER) | set(UPPER) | VALUES and not set(LOWER) & set(UPPER)
@pytest.mark.parametrize('k', LOWER)
def test_lower_bounds_are_rounded_down(k): assert number(V[k]) <= LOWER[k]
@pytest.mark.parametrize('k', UPPER)
def test_upper_bounds_are_rounded_up(k): assert number(V[k]) >= UPPER[k]
def test_tables_of_bounds():
    rows = {l.split(' & ')[0]: [c.strip(' \\') for c in l.split(' & ')[1:]] for t in ('assumptions', 'early', 'battye') for l in (ROOT/f'paper/generated/tab_{t}.tex').read_text(encoding='utf-8').splitlines() if ' & ' in l}; D = load('r03_drop'); ks = list(H); dn = lambda cells, x: all(0 <= v-Q(c) < Q(1, 10**len(c.split('.')[1])) for c, v in zip(cells, x, strict=True))
    k2 = [Q(K[k, '2.33']['lower']) for k in ks]; assert dn(rows['none'], k2) and dn(rows['extra fluid with $w=-0.95$, free amplitude'], [Q(load(f'r13_fluid_{h}')['certified_lower']) for h in H.values()])
    assert dn(rows['dust density of either sign'], [Q(D[n]['negative_dust']) for n in NAME.values()]) and dn(rows['radiation density of either sign'], [Q(D[n]['negative_radiation']) for n in NAME.values()]) and dn(rows['$K(2.33)$ (no assumption above)'][:4], k2)
    early = [r for r in (ROOT/'paper/generated/tab_early.tex').read_text(encoding='utf-8').splitlines() if ' & ' in r][2:9]; assert len(early) == 7 and all(dn([c.strip() for c in r.split(' & ')[1:5]], [Q(E4[k][i]['abs_fR0']) for k in ks]) for i, r in enumerate(early))
    lab = {'cmb': 'DESI+CMB', 'pan': '\\quad+Pantheon+', 'uni': '\\quad+Union3', 'des': '\\quad+DESY5'}; B = {(r['history'], r['zc']): r['floor_from_K'] for r in load('r06_battye')}; assert all(dn(rows[lab[k]][2:4], [Q(B[NAME[k], z]) for z in (1., 2.33)]) for k in ks)
def test_the_claims_corrected_after_the_audit():
    for bad in ('1.7', '3.6', '1.4'): assert bad not in (V['K2pc:pan'], V['K2pc:uni'], V['K1pc:min'])
    assert V['chain:Rmaxpc'] != '0.05' and number(V['chain:Rmaxpc']) >= Q('0.0518') and number(V['E:cpl:max']) < Q('0.6692')
def test_hard_coded_agreement_of_the_B_solvers(): assert max(abs(r['least_max_B']-r['least_max_B_collocation']) for r in load('r06_battye')) < 3e-4 and '$3\\times10^{-4}$' in TEX
