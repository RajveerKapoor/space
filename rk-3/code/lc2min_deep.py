"""Background test in SPOC two-minute light curves.

For every predicted transit: depth in PDCSAP, SAP and raw (SAP + SAP_BKG) flux against a local quadratic baseline,
the change of SPOC's background estimate in transit (as ppm of the target flux; positive = background estimate rises
in transit, which over-subtracts and fakes a dip), and the flux-weighted centroid shift.

A real transit appears in PDCSAP, SAP and raw flux alike, with no change in the background estimate. A dip made by
background over-subtraction is deep in SAP/PDCSAP, shallow in raw flux, and coincides with a background rise.

With --ffi the same test runs on the TESS-SPOC full-frame-image light curves (which also carry SAP_BKG).
Validated on TOI-700 d: background estimate falls in transit (the star's own wings), raw depth >= SAP depth.

Usage: python lc2min_deep.py TIC P T0 DUR_H [--ffi] [--json OUT]"""
import sys, json
import numpy as np
from independent import mast_products, get


def run(tic, P, T0, dur_h, smin=1, smax=200, provenance="SPOC"):
    half = dur_h / 48.0
    prods = [p for p in mast_products(tic, smin) if p["provenance_name"] == provenance and p["dataURL"].endswith("lc.fits")
             and smin <= int(p["sequence_number"]) <= smax]
    rows = []
    for p in sorted(prods, key=lambda x: (int(x["sequence_number"]), x["dataURL"])):
        if "fast-lc" in p["dataURL"]:
            continue
        with get(p["dataURL"]) as h:
            d = h[1].data
            t = d["TIME"].astype(float); q = d["QUALITY"]
            pdc = np.asarray(d["PDCSAP_FLUX"], float); sap = np.asarray(d["SAP_FLUX"], float)
            bkg = np.asarray(d["SAP_BKG"], float)
            c1 = np.asarray(d["MOM_CENTR1"], float); c2 = np.asarray(d["MOM_CENTR2"], float)
        ok = np.isfinite(t) & (q == 0) & np.isfinite(sap) & np.isfinite(pdc) & np.isfinite(bkg)
        if ok.sum() < 100:
            continue
        med = np.median(sap[ok]); medp = np.median(pdc[ok]); cad = np.median(np.diff(t[ok]))
        for n in np.arange(np.ceil((t[ok].min() - T0) / P), np.floor((t[ok].max() - T0) / P) + 1):
            tm = T0 + n * P
            w = ok & (np.abs(t - tm) < 6 * half + 0.25)
            intr = w & (np.abs(t - tm) < half); oot = w & (np.abs(t - tm) > 1.5 * half)
            if intr.sum() < max(2, 0.6 * 2 * half / cad) or oot.sum() < max(8, 2 * half / cad):
                continue
            r = dict(sector=int(p["sequence_number"]), cycle=int(n), tmid=round(float(tm), 4), n_in=int(intr.sum()),
                     product=provenance)
            for name, y, norm in (("pdc", pdc, medp), ("sap", sap, med), ("raw", sap + bkg, med), ("bkg", bkg, med),
                                  ("cx", c1, None), ("cy", c2, None)):
                cf = np.polyfit(t[oot] - tm, y[oot], 2); res = y - np.polyval(cf, t - tm)
                m = np.mean(res[intr]); e = np.std(res[oot]) / np.sqrt(intr.sum())
                if norm is None:
                    r[name], r[name + "_err"] = round(float(m * 21.0), 3), round(float(e * 21.0), 3)  # arcsec
                elif name == "bkg":
                    r[name], r[name + "_err"] = round(float(m / norm * 1e6), 1), round(float(e / norm * 1e6), 1)
                else:
                    r[name], r[name + "_err"] = round(float(-m / norm * 1e6), 1), round(float(e / norm * 1e6), 1)
            rows.append(r)
    summ = dict(tic=tic, period=P, n_events=len(rows))
    for k in ("pdc", "sap", "raw", "bkg", "cx", "cy"):
        if not rows:
            break
        d = np.array([r[k] for r in rows]); e = np.array([r[k + "_err"] for r in rows]); w = 1 / e ** 2
        m = float(np.sum(w * d) / w.sum())
        summ[k] = round(m, 3 if k in ("cx", "cy") else 1); summ[k + "_err"] = round(float(1 / np.sqrt(w.sum())), 3 if k in ("cx", "cy") else 1)
        summ[k + "_chi2"] = round(float(np.sum(w * (d - m) ** 2)), 1)
    return rows, summ


if __name__ == "__main__":
    tic, P, T0, dur = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
    rows, summ = run(tic, P, T0, dur, provenance="TESS-SPOC" if "--ffi" in sys.argv else "SPOC")
    for r in rows:
        print(json.dumps(r))
    print("SUMMARY", json.dumps(summ))
    if "--json" in sys.argv:
        json.dump(dict(rows=rows, summary=summ), open(sys.argv[sys.argv.index("--json") + 1], "w"), indent=1)
