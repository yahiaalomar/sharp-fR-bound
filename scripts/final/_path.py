"""Shared paths and constants of the final-stage scripts. Run every script from anywhere; nothing here writes files."""
import sys, os, pathlib, json
ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT/'src'), str(pathlib.Path(__file__).parent)]
OUT = pathlib.Path(os.environ.get('FR_FINAL_OUT', ROOT/'results'/'final'))              # run_all.py --check redirects both
PAPER = pathlib.Path(os.environ.get('FR_FINAL_PAPER', ROOT/'paper'))
CFG = json.load(open(ROOT/'configs'/'final.json', encoding='utf-8'))
DESI = {k: tuple(v) for k, v in CFG['desi_dr2_means'].items() if k != 'source'}      # (w0, wa, Omega_m)
CHAIN = CFG['chain_files']                                                              # short name -> chain file stem
OR = CFG['Omega_r']
def save(name, obj):
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT/f'{name}.json').write_text(json.dumps(obj, indent=1, sort_keys=False), encoding='utf-8')
def load(name): return json.load(open(OUT/f'{name}.json', encoding='utf-8'))
