"""Every certified bound that r11 and r12 print must be the value saved in the JSON file, character by character (float: the shortest round-trip form that json writes)."""
import ast, json, os, pathlib, re, shutil, subprocess, sys; import pytest
ROOT = pathlib.Path(__file__).resolve().parents[1]; SRC, OUT = ROOT/'scripts/final', ROOT/'results/final'; H = {'DESI_CMB': 'DESI+CMB', 'Pantheon': '+Pantheon+', 'Union3': '+Union3', 'DESY5': '+DESY5'}
CASES = [('r11_certificate', f'r11_{h}_{z}', (n, z)) for h, n in H.items() for z in ('1.0', '2.33')]+[('r12_history_proof', f'r12_{h}_{x}', (n, x)) for h, n in H.items() for x in ('chain_density', 'adjusted_density')]
as_json = lambda v: v if isinstance(v, str) else json.dumps(v)
def printed(script, line):
    """the certified values in a console line, as text"""
    if script[:3] == 'r11':
        m = re.fullmatch(r"(\S+) z_c=(\S+): PROVED (\S+) <= K <= (\S+); printed bracket \['(\S+)', '(\S+)'\]; every minimiser has \|F'\| <= (.+); R'/H0\^2 < (\S+); H'/H < (\S+) \| descriptive: \d+ subcells", line); assert m, line
        return [*m.groups()[2:6], *re.findall(r'(\S+) at z=([^,\s]+)', m[7]), m[8], m[9]]
    m = re.fullmatch(r"(\S+) (\S+): PROVED for 0<a<=1: F>0, f_RR>0, M\^2>0, F'<0, R'<0 \| f_R0 in \['(\S+)', '(\S+)'\] \| m < (\S+) \| F' < (\S+) for z < (\S+) \| descriptive: largest difference to the saved profile \S+", line); assert m, line
    return [*m.groups()[2:]]
def saved(script, o):
    if script[:3] == 'r11': return [o['lower'], o['upper'], *o['printed_bracket'], *[(as_json(b['abs_Fprime_below']), as_json(b['z'])) for b in o['bound_on_abs_Fprime_of_the_minimiser']], as_json(o['max_dRdN_upper']), as_json(o['max_h_upper'])]
    return [*o['fR0_enclosure'], as_json(o['max_m_upper']), as_json(o['max_Fprime_upper_after_transition_start']), as_json(o['z_N1'])]
def last_print(script, edit=None):
    """the print statement of the script itself, compiled; it may use nothing but the saved record o"""
    t = ast.parse((SRC/f'{script}.py').read_text(encoding='utf-8')).body[-1]; assert isinstance(t, ast.Expr) and t.value.func.id == 'print'
    if edit is not None: edit(t)
    return t, compile(ast.fix_missing_locations(ast.Module([t], [])), script, 'exec')
def line(code, o): r = []; exec(code, {'o': o, 'print': r.append}); return r[0]
@pytest.mark.parametrize('script,name,args', CASES)
def test_console_equals_json(script, name, args): o = json.load(open(OUT/f'{name}.json', encoding='utf-8')); assert printed(script, line(last_print(script)[1], o)) == saved(script, o)
@pytest.mark.parametrize('script', ['r11_certificate', 'r12_history_proof'])
def test_no_value_is_formatted_again(script): assert not [ast.unparse(n) for n in ast.walk(last_print(script)[0]) if isinstance(n, ast.FormattedValue) and (n.format_spec or n.conversion != -1)]
FLOATS = [('r11_certificate', k) for k in ('abs_Fprime_below', 'max_dRdN_upper', 'max_h_upper')]+[('r12_history_proof', k) for k in ('max_m_upper', 'max_Fprime_upper_after_transition_start')]
@pytest.mark.parametrize('script,key', FLOATS)
@pytest.mark.parametrize('spec', ['.1e', '.3f', '.2f'])
def test_ordinary_formatting_is_detected(script, key, spec):
    """put a format specifier back at one bound: the comparison above must fail"""
    def edit(t):
        n = [v for v in ast.walk(t) if isinstance(v, ast.FormattedValue) and f"'{key}'" in ast.unparse(v.value) and not isinstance(v.value, ast.Call)]; assert len(n) == 1; n[0].format_spec = ast.JoinedStr([ast.Constant(spec)])
    name = next(c[1] for c in CASES if c[0] == script and 'Union3' in c[1]); o = json.load(open(OUT/f'{name}.json', encoding='utf-8')); assert printed(script, line(last_print(script, edit)[1], o)) != saved(script, o)
@pytest.mark.parametrize('script,name,args', [c for c in CASES if c[1] in ('r11_Union3_2.33', 'r12_Union3_chain_density')])
def test_real_run_prints_what_it_saves(tmp_path, script, name, args):
    for f in [*OUT.glob('r05_*.json'), *OUT.glob('profile_*.csv')]: shutil.copy(f, tmp_path)
    r = subprocess.run([sys.executable, '-B', str(SRC/f'{script}.py'), *args], env=dict(os.environ, FR_FINAL_OUT=str(tmp_path), PYTHONUTF8='1'), capture_output=True, text=True, encoding='utf-8'); assert r.returncode == 0, r.stderr
    o = json.load(open(tmp_path/f'{name}.json', encoding='utf-8')); assert printed(script, r.stdout.strip()) == saved(script, o) == saved(script, json.load(open(OUT/f'{name}.json', encoding='utf-8')))
