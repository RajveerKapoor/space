"""TESS photometric check of black-hole candidates: periodogram of QLP / TESS-SPOC / SPOC light curves, peak
period and amplitude, and the deepest dips (eclipses mean a luminous companion).  Usage: python tess_check.py CSV OUT_CSV"""
import sys, warnings
import numpy as np, pandas as pd
from astropy.timeseries import LombScargle
sys.path.insert(0, "/home/user/space/rk-3/code")
from independent import mast_products, read_lc
warnings.filterwarnings("ignore")
c = pd.read_csv(sys.argv[1]); rows = []
for r in c.itertuples():
    if pd.isna(getattr(r, "tic", np.nan)):
        continue
    tic = int(r.tic)
    try:
        prods = [p for p in mast_products(tic, 1) if p["dataURL"].endswith(".fits") and p["provenance_name"] in ("QLP", "TESS-SPOC", "SPOC") and "fast" not in p["dataURL"]]
    except Exception as exc:
        rows.append(dict(source_id=r.source_id, tic=tic, note=f"MAST error {exc!r}"[:80])); continue
    T, F = [], []
    for p in sorted(prods, key=lambda x: int(x["sequence_number"]))[:12]:
        try:
            kind, t, f = read_lc(p)
        except Exception:
            continue
        if len(t) < 100:
            continue
        T.append(t); F.append(f / np.nanmedian(f) - 1)
    if not T:
        rows.append(dict(source_id=r.source_id, tic=tic, note="no TESS light curve")); continue
    t = np.concatenate(T); f = np.concatenate(F); ok = np.isfinite(f); t, f = t[ok], f[ok]
    fr = np.linspace(1 / 30, 1 / 0.2, 60000)
    pw = LombScargle(t, f).power(fr)
    P = 1 / fr[np.argmax(pw)]
    amp = np.nanpercentile(f, 95) - np.nanpercentile(f, 5)
    rows.append(dict(source_id=r.source_id, tic=tic, n_sectors=len(T), n_points=len(t), ls_period_d=round(P, 4),
                     ls_power=round(float(pw.max()), 3), p2p_5_95_ppt=round(amp * 1e3, 2),
                     min_flux_ppt=round(float(np.nanpercentile(f, 0.5)) * 1e3, 1), note=""))
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(sys.argv[2], index=False)
