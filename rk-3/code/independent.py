"""Test a candidate ephemeris in TESS data the search never used (Sectors 82-108).

For every SPOC two-minute, TESS-SPOC FFI and QLP light curve of the star with sequence >= 82, the flux is
detrended with the predicted transit windows masked, then the mean depth inside each predicted window is
measured.  The noise is calibrated with the same box placed at 400 random out-of-transit times per sector.
Usage: python independent.py TIC PERIOD EPOCH DUR_H OUT_PREFIX [--sigma-p SIGMA_P] [--min-sector 82]
"""
import io, sys, json, time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from wotan import flatten

MAST = "https://mast.stsci.edu/api/v0/invoke"
CACHE = Path(__file__).resolve().parent.parent / "work" / "independent_cache"


def mast_products(tic, min_sector):
    req = {"service": "Mast.Caom.Filtered", "format": "json", "pagesize": 2000, "page": 1,
           "params": {"columns": "obs_id,target_name,dataURL,provenance_name,sequence_number,t_exptime",
                      "filters": [{"paramName": "target_name", "values": [str(tic)]},
                                  {"paramName": "obs_collection", "values": ["TESS", "HLSP"]},
                                  {"paramName": "sequence_number", "values": [{"min": min_sector, "max": 200}]}]}}
    for attempt in range(4):
        try:
            r = requests.post(MAST, data={"request": json.dumps(req)}, timeout=120)
            d = r.json()
            return [x for x in d["data"] if x["provenance_name"] in ("SPOC", "TESS-SPOC", "QLP") and x["dataURL"]]
        except Exception as exc:
            time.sleep(5 * (attempt + 1)); err = exc
    raise err


def get(url):
    CACHE.mkdir(parents=True, exist_ok=True)
    fn = CACHE / url.split("/")[-1]
    if not fn.exists():
        if url.startswith("mast:"):
            url = "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + url
        r = requests.get(url, timeout=300); r.raise_for_status(); fn.write_bytes(r.content)
    return fits.open(fn, memmap=False)


def read_lc(prod):
    with get(prod["dataURL"]) as h:
        d = h[1].data; names = d.names
        if "PDCSAP_FLUX" in names:
            flux = d["PDCSAP_FLUX"]; qual = d["QUALITY"]; kind = "SPOC" if prod["provenance_name"] == "SPOC" else "TESS-SPOC"
        elif "SAP_FLUX" in names:
            # QLP: use the raw aperture flux.  QLP's own detrended fluxes (KSPSAP_FLUX / DET_FLUX) suppress transits
            # lasting several hours (found on TIC 233461728: raw dips of 1,000-2,700 ppm became -835 to +524 ppm),
            # so the trend is removed here instead, with the predicted transit windows masked.
            flux = d["SAP_FLUX"]; qual = d["QUALITY"]; kind = "QLP"
        t = d["TIME"].astype(float); f = np.asarray(flux, float)
        ok = np.isfinite(t) & np.isfinite(f) & (qual == 0)
        if prod["provenance_name"] == "SPOC":
            ok &= (np.asarray(d["QUALITY"]) & 0) == 0
        return kind, t[ok], f[ok] / np.nanmedian(f[ok])


def test(tic, P, T0, dur_h, out, sigma_p=0.0, min_sector=82, plot=True, provenances=("SPOC", "TESS-SPOC", "QLP"),
         max_sector=200):
    """Return (per-event DataFrame, summary dict) for one ephemeris.
    With provenances=("SPOC", "QLP") and min_sector=1, max_sector=81 this is the alternate-reduction test: the
    same epochs as the search but other extractions (two-minute pixels, QLP apertures and detrending)."""
    dur = dur_h / 24
    prods = [p for p in mast_products(tic, min_sector) if p["dataURL"].endswith(".fits") and
             ("_lc.fits" in p["dataURL"] or "_llc.fits" in p["dataURL"]) and "fast-lc" not in p["dataURL"]
             and p["provenance_name"] in provenances and p["sequence_number"] <= max_sector]
    rng = np.random.default_rng(tic % 2**32)
    results, panels = [], []
    for prod in sorted(prods, key=lambda p: (p["sequence_number"], p["provenance_name"])):
        try:
            kind, t, f = read_lc(prod)
        except Exception as exc:
            results.append(dict(sector=prod["sequence_number"], product=prod["provenance_name"], error=repr(exc))); continue
        if t.size < 200:
            continue
        cad = np.median(np.diff(t))
        n = np.round((t - T0) / P); dt = t - (T0 + n * P)
        mask = np.abs(dt) < 0.75 * dur + 3 * sigma_p * np.abs(n)
        trend = flatten(t[~mask], f[~mask], method="biweight", window_length=max(0.5, 3 * dur), return_trend=True,
                        break_tolerance=0.4)[1]
        ok = np.isfinite(trend)
        tr = np.interp(t, t[~mask][ok], trend[ok]); y = f / tr - 1
        sig_pt = 1.4826 * np.median(np.abs(y[~mask] - np.median(y[~mask])))
        # random-box noise calibration
        boxes = []
        for _ in range(400):
            c = rng.uniform(t.min() + dur, t.max() - dur)
            m = np.abs(t - c) < dur / 2
            if m.sum() >= 0.6 * dur / cad and not np.any(mask[m]):
                boxes.append(-np.mean(y[m]))
        boxes = np.array(boxes)
        box_sigma = 1.4826 * np.median(np.abs(boxes - np.median(boxes))) if boxes.size > 20 else np.nan
        for k in np.unique(n[(np.abs(dt) < dur / 2)]):
            tm = T0 + k * P; m = np.abs(t - tm) < dur / 2
            cover = m.sum() * cad / dur
            if cover < 0.6:
                continue
            depth = -np.mean(y[m])
            results.append(dict(sector=int(prod["sequence_number"]), product=kind, cycle=int(k), tmid=float(tm),
                                timing_sigma_d=float(sigma_p * abs(k)), coverage=float(cover), depth_ppm=depth * 1e6,
                                box_sigma_ppm=box_sigma * 1e6, point_sigma_ppm=sig_pt * 1e6,
                                rank=float(np.mean(boxes >= depth)) if boxes.size else np.nan))
            panels.append((kind, int(prod["sequence_number"]), tm, t, y))
    res = pd.DataFrame(results)
    res.to_csv(out + ".csv", index=False)
    summary = dict(tic=tic, n_products=len(prods))
    if "depth_ppm" in res:
        r = res.dropna(subset=["depth_ppm", "box_sigma_ppm"])
        r = r[r.box_sigma_ppm > 0]
        summary["n_events"] = int(r.tmid.nunique()) if len(r) else 0
        for kind in ("SPOC", "TESS-SPOC", "QLP"):
            q = r[r["product"] == kind]
            if len(q):
                wgt = 1 / q.box_sigma_ppm**2
                m = float(np.sum(wgt * q.depth_ppm) / np.sum(wgt)); e = float(1 / np.sqrt(np.sum(wgt)))
                summary.update({f"{kind}_n": len(q), f"{kind}_depth": m, f"{kind}_err": e, f"{kind}_snr": m / e})
        # best single product (most events, then lowest error) avoids double counting the same exposures
        best = None
        for kind in ("SPOC", "TESS-SPOC", "QLP"):
            if f"{kind}_n" in summary and (best is None or summary[f"{kind}_err"] < summary[f"{best}_err"]):
                best = kind
        if best:
            summary.update(best_product=best, best_depth=summary[f"{best}_depth"], best_err=summary[f"{best}_err"],
                           best_snr=summary[f"{best}_snr"])
    if plot and len(panels):
        npan = min(len(panels), 12)
        fig, axs = plt.subplots(int(np.ceil(npan / 4)), 4, figsize=(16, 3.2 * int(np.ceil(npan / 4))), squeeze=False)
        for ax, (kind, s, tm, t, y) in zip(axs.flat, panels[:npan]):
            m = np.abs(t - tm) < 5 * dur
            ax.plot((t[m] - tm) * 24, y[m] * 1e3, ".", ms=2, color="0.5")
            b = np.linspace(-5 * dur_h, 5 * dur_h, 31); ii = np.digitize((t[m] - tm) * 24, b)
            ax.plot([((t[m] - tm) * 24)[ii == i].mean() for i in range(1, 31) if np.sum(ii == i) > 2],
                    [(y[m][ii == i]).mean() * 1e3 for i in range(1, 31) if np.sum(ii == i) > 2], "o-", color="C3")
            ax.axvspan(-dur_h / 2, dur_h / 2, color="C3", alpha=0.15); ax.set_title(f"{kind} S{s} {tm:.2f}", fontsize=9)
        fig.tight_layout(); fig.savefig(out + ".png", dpi=90)
    return res, summary


def main():
    tic, P, T0, dur_h, out = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    sigma_p = float(sys.argv[sys.argv.index("--sigma-p") + 1]) if "--sigma-p" in sys.argv else 0.0
    min_sector = int(sys.argv[sys.argv.index("--min-sector") + 1]) if "--min-sector" in sys.argv else 82
    res, summary = test(tic, P, T0, dur_h, out, sigma_p, min_sector)
    print(json.dumps(summary, default=float))
    print(res.to_string())


if __name__ == "__main__":
    main()
