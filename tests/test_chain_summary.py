"""scripts/stage2_final/g3_summary.py must not lose saved entries when only some chains are present. Synthetic numbers, no DESI data."""
import json, pathlib, shutil, subprocess, sys; import numpy as np, pytest
ROOT = pathlib.Path(__file__).resolve().parents[1]; SAVED = ROOT/'results/stage2_final/g3_summary.json'
@pytest.mark.parametrize('names', [[], ['DESI+CMB', 'DESI+CMB+DESY5(zgt0.1)']])
def test_entries_of_absent_chains_are_kept(tmp_path, names):
    for f in ('scripts/stage2_final/_path.py', 'scripts/stage2_final/g3_summary.py', 'configs/stage2.json', 'results/stage2_final/g3_summary.json'): (tmp_path/f).parent.mkdir(parents=True, exist_ok=True); shutil.copy(ROOT/f, tmp_path/f)
    P = tmp_path/'results/stage2_final/posterior'; P.mkdir(); g = np.random.default_rng(1); n = 800
    for k in names: np.savez(P/f'{k}.npz', weight=g.integers(1, 4, n), chain=np.repeat([1, 2, 3, 4], n//4), **{f'K{z}': g.uniform(.01, .02, n) for z in ('1.0', '2.33')}, **{f's{z}': np.zeros(n, np.int8) for z in ('1.0', '2.33')}, **{f'wr{z}': np.zeros(n, bool) for z in ('1.0', '2.33')})
    r = subprocess.run([sys.executable, '-B', str(tmp_path/'scripts/stage2_final/g3_summary.py')], capture_output=True, text=True); assert r.returncode == 0, r.stderr
    new = tmp_path/'results/stage2_final/g3_summary.json'; a, b = json.loads(SAVED.read_text()), json.loads(new.read_text()); changed = {f'{k}|{z}' for k in names for z in ('1.0', '2.33')}
    assert list(a) == list(b) and len(a) == 30 and {k for k in a if a[k] != b[k]} == changed and all(b[k]['rows'] == n for k in changed)
    if not names: assert new.read_bytes() == SAVED.read_bytes()
