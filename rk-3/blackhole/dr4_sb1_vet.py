"""Track A of the DR4 black-hole search: re-fit Gaia DR4 SB1 orbits with heavy minimum companions.

Input : nss_masses rows with combination_method SB1_M1, m2_lower > 3 Msun and m2_lower > m1
        (scratch file sb1_merged.csv built from gaiadr4.nss_masses + nss_two_body_orbit + gaia_source),
        minus every source in gaiadr4.bh_two_body_orbit.
Steps : download the DR4 epoch RVs, refit each orbit independently (dr4_epoch.fit_orbit),
        compare with the Gaia solution, compute the mass function and M2,min from our own fit.
Output: results/blackhole/dr4/sb1_refits.csv
"""
import os
import sys

import numpy as np
import pandas as pd

from dr4_epoch import clean, fetch_rvs, fit_orbit, m2_min, mass_function

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results", "blackhole", "dr4")


def main(merged, bhfile):
    m = pd.read_csv(merged)
    bh = pd.read_csv(bhfile)
    m = m[~m.source_id.isin(bh.source_id)].drop_duplicates("source_id")
    print(len(m), "SB1 candidates outside Gaia's BH table", flush=True)
    rows = []
    for k in range(0, len(m), 40):
        sub = m.iloc[k:k + 40]
        ep = fetch_rvs(sub.source_id)
        for _, s in sub.iterrows():
            c = clean(ep[ep.source_id == s.source_id]) if len(ep) else ep.iloc[0:0]
            rec = dict(source_id=s.source_id, n_valid=len(c))
            if len(c) >= 8:
                pmin = max(0.2, 0.3 * s.period) if s.period > 1 else 0.2
                try:
                    r = fit_orbit(c.obs_time_rv.values, c.radial_velocity.values,
                                  c.radial_velocity_error.values, pmin=0.2, pmax=3000)
                    f = mass_function(r["P"], r["K"], r["e"])
                    rec.update({f"fit_{a}": b for a, b in r.items()})
                    rec["fit_fm"] = f
                    rec["fit_m2min"] = m2_min(s.m1, f) if np.isfinite(s.m1) else np.nan
                    rec["med_err"] = float(np.median(c.radial_velocity_error))
                except Exception as e:  # noqa: BLE001
                    rec["error"] = str(e)
            rows.append(rec)
        print(f"{min(k + 40, len(m))}/{len(m)} done", flush=True)
    r = pd.DataFrame(rows)
    out = m.merge(r, on="source_id", how="left")
    out["period_match"] = np.abs(out.fit_P / out.period - 1) < 0.02
    os.makedirs(OUT, exist_ok=True)
    name = os.environ.get("SB1_OUT", "sb1_refits.csv")
    out.to_csv(os.path.join(OUT, name), index=False)
    print("wrote", os.path.join(OUT, name))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
