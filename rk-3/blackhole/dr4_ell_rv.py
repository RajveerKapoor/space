"""Track D follow-up: fit DR4 epoch RVs of ellipsoidal compact-companion candidates at their photometric period.

For each star, RVs are fitted with a circular orbit at P_phot and at 2 P_phot (the catalogue period may be the
ellipsoidal half-period), gamma and K free; reports K, chi2 improvement, f(M) = 1.0361e-7 K^3 P and M2,min for the
catalogue's implied primary (assumed 1 Msun when unknown). Circular orbits are appropriate for these tidally
locked short-period systems.

usage: python dr4_ell_rv.py candidates_csv out_csv
"""
import sys

import numpy as np
import pandas as pd

from dr4_epoch import clean, fetch_rvs, m2_min


def fitP(t, v, e, P):
    ph = 2 * np.pi * t / P
    A = np.vstack([np.ones_like(t), np.cos(ph), np.sin(ph)]).T
    coef, *_ = np.linalg.lstsq(A / e[:, None], v / e, rcond=None)
    chi = (((v - A @ coef) / e) ** 2).sum()
    return np.hypot(coef[1], coef[2]), chi


def main(cands, out):
    c = pd.read_csv(cands)
    ep = fetch_rvs(c.source_id)
    rows = []
    for _, s in c.iterrows():
        d = clean(ep[ep.source_id == s.source_id], lenient=True) if len(ep) else ep
        rec = dict(source_id=s.source_id, P_phot=s.period, n=len(d))
        if len(d) >= 6:
            t, v, e = d.obs_time_rv.values, d.radial_velocity.values, d.radial_velocity_error.values
            w = 1 / e ** 2
            chi0 = (w * (v - (w * v).sum() / w.sum()) ** 2).sum()
            best = None
            for P in (s.period, 2 * s.period):
                K, chi = fitP(t, v, e, P)
                if best is None or chi < best[2]:
                    best = (P, K, chi)
            P, K, chi = best
            f = 1.0361e-7 * K ** 3 * P
            rec.update(P_best=P, K=K, chi2_const=chi0, chi2_fit=chi, red_chi2_fit=chi / max(1, len(t) - 3),
                       med_err=float(np.median(e)), fM=f, M2min_m1_1=m2_min(1.0, f))
        rows.append(rec)
    r = pd.DataFrame(rows)
    r.to_csv(out, index=False)
    pd.set_option("display.width", 220)
    print(r.round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
