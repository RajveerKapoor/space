"""Which data points drive the binary-lens improvement for GaiaDR3-ULENS-023?

Reads binary_peak.json, refits the single lens and the best binary of each (branch, q) exactly as binary_peak_test.py,
and lists the per-point chi2 difference (single - binary) for the points that change most, plus the per-data-set
totals. With RESTRICT=<days>, the peak-region points (|t - t0| < RESTRICT) of each data set are dropped in turn and the
improvement recomputed (jackknife by data set).

usage: python binary_peak_inspect.py binary_peak.json out.json
"""
import json
import sys

import numpy as np
from scipy.optimize import least_squares

import binary_peak_test as B
import candidate_audit as CA
import common as C
import joint_fit as J
import ulens as U


def fit_pair(sets, sign, p_single0, s, q, al):
    M = CA.Model(sets, sign)
    B.BDS.s = None
    r1 = least_squares(M.resid, p_single0, method="lm", x_scale="jac")
    c1 = M.chi2(r1.x)
    B.BDS.s, B.BDS.q, B.BDS.alpha = s, q, al
    r2 = least_squares(M.resid, r1.x, method="trf", x_scale="jac", max_nfev=400)
    c2 = M.chi2(r2.x)
    per = {}
    for ds in sets:
        B.BDS.s = None
        ra, _ = ds.resid_full(r1.x)
        B.BDS.s = s
        rb, _ = ds.resid_full(r2.x)
        per[ds.name] = (ra, rb)
    B.BDS.s = None
    return r1.x, c1, r2.x, c2, per


def main(inp, out):
    res = json.load(open(inp))
    a = U.load_astrometry(C.epoch_files()[B.SID])
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    s0 = json.load(open(f"../results/xp_cal/{B.SID}.json"))
    report = {}
    for br, sign in (("p", 1), ("m", -1)):
        rows = [g for g in res["grid"] if g["branch"] == br]
        best = min(rows, key=lambda g: g["dchi2"])
        t0par = s0[br]["phot"]["t0par"]
        sets = B.load_sets(ra, dec, t0par)
        M = CA.Model(sets, sign)
        B.BDS.s = None
        p1 = np.array(res["single"][br]["p"])
        J.rescale_and_clip(sets, p1)
        for ds in sets:
            ds.keep |= np.abs(ds.t - p1[0]) < 25
        x1, c1, x2, c2, per = fit_pair(sets, sign, p1, best["s"], best["q"], np.radians(best["alpha_deg"]))
        rep = dict(best=best, chi2_single=c1, chi2_binary=c2, dchi2=c2 - c1, by_set={}, top_points=[])
        pts = []
        for ds in sets:
            ra_, rb_ = per[ds.name]
            k = ds.keep
            rep["by_set"][ds.name] = float((ra_[k] ** 2 - rb_[k] ** 2).sum())
            for i in np.where(k)[0]:
                pts.append((float(ra_[i] ** 2 - rb_[i] ** 2), ds.name, float(ds.t[i] - x1[0]), float(ra_[i]),
                            float(rb_[i])))
        pts.sort(key=lambda z: -abs(z[0]))
        rep["top_points"] = [dict(dchi2=round(z[0], 2), set=z[1], dt=round(z[2], 2), r_single=round(z[3], 2),
                                  r_binary=round(z[4], 2)) for z in pts[:15]]
        # jackknife: drop each data set's points within 10 d of the peak and refit both models
        jk = {}
        for name in [ds.name for ds in sets]:
            sets2 = B.load_sets(ra, dec, t0par)
            for d1, d2 in zip(sets, sets2):
                d2.scale, d2.keep = d1.scale, d1.keep.copy()
                if d2.name == name:
                    d2.keep &= ~(np.abs(d2.t - x1[0]) < 10)
            _, cc1, _, cc2, _ = fit_pair(sets2, sign, x1, best["s"], best["q"], np.radians(best["alpha_deg"]))
            jk[name] = round(cc2 - cc1, 2)
        rep["dchi2_without_peak_points_of"] = jk
        report[br] = rep
        print(json.dumps(rep, indent=1), flush=True)
    json.dump(report, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
