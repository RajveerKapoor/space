"""Run the independent-sector test (Sectors >= 82) for every shortlist signal not yet tested.
Period uncertainty: sigma_P ~ (duration * sqrt(N) / (2 SNR)) * sqrt(12 / N) / (baseline / P).
Usage: python indep_batch.py shortlist.csv OUT_DIR [--alternate]"""
import sys, json, traceback
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from independent import test

c = pd.read_csv(sys.argv[1]); out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
ALT = "--alternate" in sys.argv   # alternate-reduction test on Sectors 1-81 (SPOC 2-min and QLP only)
summ_f = out / "summary.jsonl"
done = {json.loads(l)["key"] for l in open(summ_f)} if summ_f.exists() else set()
todo = c[~c.key.isin(done)]


def run(r):
    dur = r.duration_h / 24
    n = max(int(r.n_tr), 2)
    sig_p = (dur * np.sqrt(n) / (2 * r.snr)) * np.sqrt(12 / n) / max(r.tbase / r.period, 1)
    try:
        if ALT:
            _, s = test(int(r.tic), r.period, r.epoch, r.duration_h, str(out / r.key), 0.0, 1, plot=True,
                        provenances=("SPOC", "QLP"), max_sector=81)
        else:
            _, s = test(int(r.tic), r.period, r.epoch, r.duration_h, str(out / r.key), sig_p, 82, plot=True)
    except Exception as exc:
        s = dict(tic=int(r.tic), error=repr(exc)[:200])
    s.update(key=r.key, sigma_p=sig_p, expected_ppm=float(r.depth_local_ppm), period=float(r.period))
    if "best_depth" in s:
        s["z_vs_zero"] = s["best_depth"] / s["best_err"]
        s["z_vs_expected"] = (s["best_depth"] - s["expected_ppm"]) / s["best_err"]
    return s


with ThreadPoolExecutor(3) as pool:
    for s in pool.map(run, [r for _, r in todo.iterrows()]):
        with open(summ_f, "a") as fh:
            fh.write(json.dumps(s, default=float) + "\n")
        print(json.dumps({k: (round(v, 2) if isinstance(v, float) else v) for k, v in s.items()}, default=str), flush=True)
