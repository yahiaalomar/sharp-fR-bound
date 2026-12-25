import sys, pathlib, json
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT/'src')); OUT = ROOT/'results'/'stage2_final'; OUT.mkdir(exist_ok=True)
DESI = {k: tuple(v) for k, v in json.load(open(ROOT/'configs'/'stage2.json'))['desi_dr2_means'].items() if k != 'source'}
