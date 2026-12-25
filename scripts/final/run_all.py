"""One command for the whole paper.   python scripts/final/run_all.py            recompute everything, write results/final, paper/figures, paper/generated
                                     python scripts/final/run_all.py --check    the same into a temporary folder, then compare every number with the saved files
options: --raw DIR (raw DESI chains: check SHA-256 and the compact files), --recompute (K for all 423,733 rows of five chains, about 20-40 min), --jobs N (default 4)
Without the compact chains in data/desi_dr2 the chain-dependent steps are skipped and the saved summaries are used; this is printed, never silent."""
import sys, os, pathlib, subprocess, time, json, tempfile, shutil, math; from concurrent.futures import ThreadPoolExecutor
HERE = pathlib.Path(__file__).resolve().parent; ROOT = HERE.parents[1]; A = sys.argv[1:]; check = '--check' in A; opt = lambda n, d=None: A[A.index(n)+1] if n in A else d; REF, PREF = ROOT/'results/final', ROOT/'paper'
tmp = pathlib.Path(tempfile.mkdtemp()) if check else None; OUT, PAPER = (tmp/'final', tmp/'paper') if check else (REF, PREF); OUT.mkdir(parents=True, exist_ok=True); (OUT/'logs').mkdir(exist_ok=True)
env = dict(os.environ, PYTHONUTF8='1', PYTHONDONTWRITEBYTECODE='1', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', FR_FINAL_OUT=str(OUT), FR_FINAL_PAPER=str(PAPER)); H = ['DESI+CMB', '+Pantheon+', '+Union3', '+DESY5']; t0 = time.time(); bad = []
cfg = json.load(open(ROOT/'configs/final.json', encoding='utf-8')); have = all((ROOT/'data/desi_dr2'/f'{c}.npz').exists() for c in [*cfg['chain_files'].values(), 'DESI+CMB+DESY5(zgt0.1)']) and (ROOT/'results/stage2_final/posterior').exists()
def job(j):
    n, *a = j; r = subprocess.run([sys.executable, '-W', 'ignore', str(HERE/f'{n}.py'), *map(str, a)], capture_output=True, text=True, encoding='utf-8', env=env, cwd=ROOT); name = '_'.join([n]+[str(x).strip('+').replace('+', '_') for x in a if not set('/\\') & set(str(x))]); (OUT/'logs'/f'{name}.txt').write_text(r.stdout+(r.stderr if r.returncode else ''), encoding='utf-8', newline='\n')
    if r.returncode: bad.append(name)
    print(f"{'ok    ' if not r.returncode else 'FAILED'} {name}  ({time.time()-t0:.0f} s)", flush=True); return r.returncode
def stage(jobs):
    with ThreadPoolExecutor(int(opt('--jobs', 4))) as ex: list(ex.map(job, jobs))
for f in ('r08_raw', 'r08_recompute')+(() if have else ('r07_growth', 'r08_stats', 'r08_independent', 'r13_neutrino_chains', *[f"r04_posterior_{h.strip('+').replace('+', '_')}" for h in H])):
    if check and (REF/f'{f}.json').exists(): shutil.copy(REF/f'{f}.json', OUT)
if not have: print('compact DESI chains absent: r08, r04 posterior and r13 chains are NOT rerun, saved summaries are used')
stage([*[('r11_certificate', h, z) for h in H for z in ('1.0', '2.33')], ('r14_controls', 'own'), *[('r14_controls', 'r02', i) for i in range(4)], *[('r13_matter_content', 'fluid', h) for h in H], ('r13_matter_content', 'symbolic')])      # proofs and their controls
stage([('r01_symbolic',), *[('r02_certificate', h, z) for h in H for z in ('1.0', '2.33')], *[('r03_adversarial', m) for m in ('models', 'random', 'drop', 'misc')], ('r04_early_time', 'thresholds'), *[('r04_early_time', 'table', h) for h in H]])
stage([*[('r05_complete_histories', h) for h in H], ('r06_battye',), ('r07_growth',), ('r13_matter_content', 'neutrino')])
stage([('r12_history_proof', h, x) for h in H for x in ('chain_density', 'adjusted_density')])
if have: stage([('r08_desi', 'stats'), ('r13_matter_content', 'chains'), *[('r04_early_time', 'posterior', h) for h in H]]); stage([('r08_desi', 'independent')])
if '--raw' in A: stage([('r08_desi', 'raw', opt('--raw'))])
if '--recompute' in A: stage([('r08_desi', 'recompute', opt('--jobs', 4))])
stage([('r10_tables',), ('r09_figures',)])
if check:
    skip = {'seconds', 'solution_error', 'dual_residual', 'between_node_bound', 'f_from_00_vs_F', 'abs_fR_at_z1000', 'E_low_z_equals_CPL', 'F1_today', 'conservation_error', 'smallest_singular_value_of_normalised_shapes'}
    def diff(a, b, path=''):
        """relative 1e-5 or absolute 2e-7; the names in `skip` are round-off sized diagnostics"""
        if isinstance(a, dict): return [d for k in a.keys() | b.keys() if k not in skip for d in (diff(a[k], b[k], f'{path}/{k}') if k in a and k in b else [f'{path}/{k} missing'])]
        if isinstance(a, list): return [f'{path} length'] if len(a) != len(b) else [d for i, (x, y) in enumerate(zip(a, b)) for d in diff(x, y, f'{path}[{i}]')]
        num = lambda x: isinstance(x, (int, float)) and not isinstance(x, bool)
        if num(a) and num(b): return [] if a == b or math.isclose(a, b, rel_tol=1e-5, abs_tol=2e-7) or (a != a and b != b) else [f'{path}: {a} vs {b}']
        try: return [] if a == b or math.isclose(float(a), float(b), rel_tol=1e-9) else [f'{path}: {a} vs {b}']
        except (TypeError, ValueError): return [f'{path}: {a} vs {b}']
    files = sorted({f.name for f in REF.glob('*.json')} | {f.name for f in OUT.glob('*.json')})
    for f in files:
        d = diff(json.load(open(REF/f, encoding='utf-8')), json.load(open(OUT/f, encoding='utf-8'))) if (REF/f).exists() and (OUT/f).exists() else ['file missing']
        if d: bad.append(f); print('DIFFERENT', f, d[:4])
    for f in sorted((PREF/'generated').glob('*.tex')):
        if f.read_text(encoding='utf-8') != (PAPER/'generated'/f.name).read_text(encoding='utf-8'):      # text, because Git may change line endings
            bad.append(f.name); print('DIFFERENT', f.name)
    print(f'{len(files)} result files and {len(list((PREF/"generated").glob("*.tex")))} LaTeX inputs compared with the saved ones'); shutil.rmtree(tmp)
print(f"{'FAILURES: '+', '.join(bad) if bad else 'ALL STEPS SUCCEEDED'}  ({time.time()-t0:.0f} s)"); sys.exit(bool(bad))
