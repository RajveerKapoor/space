"""Track B follow-up: free Keplerian fits of DR4 epoch RVs for the RV-variable screen's top candidates.

For each star: fetch the epoch RVs (dr4_epoch.fetch_rvs; lenient cleaning when < 8 valid epochs), fit a free-period
Keplerian (0.2-3000 d), and report P, K, e, reduced chi2, the best alias, f(M), M2,min for m1 = 1 Msun and for
m1 = 0.9 Msun, and whether P is physically allowed: the primary (radius R1 from the screen) must fit inside its
Roche lobe, i.e. P >= P_Roche(m1, M2,min).

usage: python dr4_rvvar_fit.py screen_csv out_csv [min_M2min]
"""
import sys

import numpy as np
import pandas as pd

from dr4_epoch import clean, fetch_rvs, fit_orbit, m2_min, mass_function
from dr4_rvvar_screen import G, MSUN, RSUN, roche_frac


def p_roche(m1, m2, r1):
    a = r1 * RSUN / roche_frac(m1 / m2)
    return 2 * np.pi * np.sqrt(a ** 3 / (G * (m1 + m2) * MSUN)) / 86400


def main(screen, out, thr=1.0):
    s = pd.read_csv(screen)
    s = s[s.M2min > thr].sort_values("M2min", ascending=False)
    ep = fetch_rvs(s.source_id)
    rows = []
    for _, r in s.iterrows():
        e_ = ep[ep.source_id == r.source_id] if len(ep) else ep
        c = clean(e_)
        if len(c) < 8:
            c = clean(e_, lenient=True)
        rec = dict(source_id=r.source_id, grvs_mag=r.grvs_mag, K_est=r.K_est, M2min_screen=r.M2min, R1=r.R1, n=len(c))
        if len(c) >= 8:
            f = fit_orbit(c.obs_time_rv.values, c.radial_velocity.values, c.radial_velocity_error.values, 0.2, 3000)
            fm = mass_function(f["P"], f["K"], f["e"])
            m2 = m2_min(1.0, fm)
            rec.update(P=f["P"], K=f["K"], e=f["e"], red_chi2=f["red_chi2"], rms=f["rms"],
                       chi2_const=f["chi2_const"], chi2_kep=f["chi2_kep"], P_alt=f["P_alt"],
                       chi2_alt=f["chi2_alt"], fM=fm, M2min_m1_1=m2, M2min_m1_09=m2_min(0.9, fm),
                       P_roche=p_roche(1.0, max(m2, 0.05), r.R1))
            rec["roche_ok"] = rec["P"] >= rec["P_roche"]
        rows.append(rec)
    d = pd.DataFrame(rows)
    d.to_csv(out, index=False)
    pd.set_option("display.width", 250)
    print(d.round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 1.0)
