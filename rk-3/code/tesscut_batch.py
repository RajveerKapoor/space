"""Batch version of the own-photometry tests for every shortlisted signal.

For each signal: Gaia DR3 counterpart (brightest source within 4 arcsec of the TIC J2000 position after moving
Gaia positions back by proper motion), TESScut sector list, then
  out-of-sample: sectors with TESScut images that the search did not use (pixels never searched);
  in-sample:     the search's own sectors, with events within max(0.3 d, duration) of a data edge excluded.
Usage: python tesscut_batch.py shortlist.csv OUT_DIR"""
import io, sys, json, traceback
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).parent))
from tesscut_test import run, summarize

MAST = "https://mast.stsci.edu/api/v0/invoke"


def tic_pos(tic):
    req = {"service": "Mast.Catalogs.Filtered.Tic", "format": "json",
           "params": {"columns": "ID,ra,dec", "filters": [{"paramName": "ID", "values": [str(tic)]}]}}
    d = requests.post(MAST, data={"request": json.dumps(req)}, timeout=120).json()["data"][0]
    return d["ra"], d["dec"]


def gaia_match(ra, dec):
    q = (f"SELECT source_id, ra, dec, pmra, pmdec, phot_g_mean_mag FROM gaiadr3.gaia_source WHERE "
         f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {30/3600}))")
    r = requests.post("https://gaia.ari.uni-heidelberg.de/tap/sync", timeout=120,
                      data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q))
    g = pd.read_csv(io.StringIO(r.text))
    pmr = g.pmra.fillna(0) / 3.6e6 / np.cos(np.radians(g.dec)); pmd = g.pmdec.fillna(0) / 3.6e6
    sep = np.hypot((g.ra - 16 * pmr - ra) * np.cos(np.radians(dec)), g.dec - 16 * pmd - dec) * 3600
    c = g[(sep < 4)].sort_values("phot_g_mean_mag")
    return c.iloc[0] if len(c) else None


def tesscut_sectors(ra, dec):
    d = requests.get(f"https://mast.stsci.edu/tesscut/api/v0.1/sector?ra={ra}&dec={dec}&radius=0m", timeout=120).json()
    return sorted({int(x["sector"]) for x in d.get("results", []) if int(x["sector"]) < 200})


def one(r, out):
    try:
        ra, dec = tic_pos(int(r.tic)); g = gaia_match(ra, dec)
        if g is None:
            return dict(key=r.key, tic=int(r.tic), error="no Gaia match")
        secs = tesscut_sectors(g.ra, g.dec)
        used = {int(s) for s in str(r.sectors).split(",")}
        unused = [s for s in secs if s not in used]
        res = dict(key=r.key, tic=int(r.tic), period=float(r.period), expected_ppm=float(r.depth_local_ppm),
                   sectors_used=sorted(used), sectors_unused=unused)
        dur = r.duration_h / 24
        n = max(int(r.n_tr), 2)
        sig_p = (dur * np.sqrt(n) / (2 * r.snr)) * np.sqrt(12 / n) / max(r.tbase / r.period, 1)
        if unused:
            o = run(int(r.tic), g.ra, g.dec, g.pmra, g.pmdec, r.period, r.epoch, r.duration_h, str(out / f"{r.key}_oos"), unused, sig_p)
            res.update({f"oos_{k}": v for k, v in summarize(o).items()})
        i = run(int(r.tic), g.ra, g.dec, g.pmra, g.pmdec, r.period, r.epoch, r.duration_h, str(out / f"{r.key}_ins"), sorted(used & set(secs)), 0.0)
        res.update({f"ins_{k}": v for k, v in summarize(i).items()})
        if res.get("oos_n"):
            res["oos_z_expected"] = (res["oos_depth"] - res["expected_ppm"]) / res["oos_err"]
        if res.get("ins_n"):
            res["ins_z_expected"] = (res["ins_depth"] - res["expected_ppm"]) / res["ins_err"]
        return res
    except Exception as exc:
        return dict(key=r.key, tic=int(r.tic), error=repr(exc)[:200])


if __name__ == "__main__":
    c = pd.read_csv(sys.argv[1]); out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
    f = out / "summary.jsonl"
    done = {json.loads(l)["key"] for l in open(f)} if f.exists() else set()
    todo = [r for _, r in c.iterrows() if r.key not in done]
    with ThreadPoolExecutor(2) as pool:
        for res in pool.map(lambda r: one(r, out), todo):
            with open(f, "a") as fh:
                fh.write(json.dumps(res, default=float) + "\n")
            print(json.dumps({k: (round(v, 1) if isinstance(v, float) else v) for k, v in res.items()}, default=str), flush=True)
