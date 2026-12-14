"""Summary of the blended G+BP+RP rescan (results/xp_scan) of every event with a physical deflection above 3 sigma.

For each event: the preferred u0 branch (photometric+astrometric branch probability), theta_E and its significance
along the blended trajectory, pi_E, the source fraction in G, BP and RP, the joint lens mass, and the catalogue's
values (theta_E along the catalogue trajectory from the population audit, catalogue pi_E, and the implied mass).
Events whose blended-trajectory theta_E is below 3 sigma are kept but flagged.

usage: python xp_scan_summary.py ../results/xp_scan ../results/population_full.csv out.csv
"""
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

import ulens as U


def main(d, pop, out):
    P = pd.read_csv(pop).set_index("source_id")
    rows = []
    for f in sorted(glob.glob(os.path.join(d, "*.json"))):
        s = json.load(open(f))
        if "branch_prob" not in s:
            continue
        br = max(s["branch_prob"], key=s["branch_prob"].get)
        B = s[br]
        A, J, Ph = B["astro_map"], B["joint"], B["phot"]
        sid = s["source_id"]
        r = P.loc[sid]
        fs = Ph.get("fs_map", {})
        m_cat = r.thetaE / (U.KAPPA * r.piE) if r.piE > 0 and r.thetaE > 0 else np.nan
        rows.append(dict(source_id=sid, G=round(s["g"], 2), branch=br, branch_prob=round(s["branch_prob"][br], 2),
                         datasets=";".join(s["datasets"]),
                         thetaE_cat_traj=round(r.thetaE, 3), z_cat_traj=round(r.z_phys, 2), piE_cat=round(r.piE, 4),
                         M_cat_traj=round(m_cat, 3),
                         thetaE=round(A["thetaE"], 3), thetaE_err=round(A["thetaE_err"], 3),
                         z=round(A["thetaE"] / A["thetaE_err"], 2), loo_min=round(A["loo_min"], 3),
                         piE=J["piE"][2], tE=Ph["tE"][1], fs_G=fs.get("Gaia_G"), fs_BP=fs.get("Gaia_BP"),
                         fs_RP=fs.get("Gaia_RP"), M_2=J["M"][0], M_16=J["M"][1], M_50=J["M"][2], M_84=J["M"][3],
                         M_98=J["M"][4], P_M_gt2=J["P_M_gt2"], P_M_gt3=J["P_M_gt3"],
                         ok=bool(A["thetaE"] / A["thetaE_err"] >= 3)))
    T = pd.DataFrame(rows).sort_values("M_50", ascending=False)
    T.to_csv(out, index=False)
    ok = T[T.ok]
    print(f"{len(T)} events, {len(ok)} with theta_E >= 3 sigma along the blended trajectory")
    blended = ok[ok.fs_G < 0.8]
    print(f"{len(blended)} of them blended (f_s,G < 0.8)")
    rat = (ok.M_50 / ok.M_cat_traj).replace([np.inf, -np.inf], np.nan).dropna()
    print("M_blended / M_catalogue-trajectory: median %.2f, 16-84%% %.2f-%.2f" % tuple(np.percentile(rat, [50, 16, 84])))
    rb = (blended.M_50 / blended.M_cat_traj).replace([np.inf, -np.inf], np.nan).dropna()
    if len(rb):
        print("  blended only: median %.2f, 16-84%% %.2f-%.2f" % tuple(np.percentile(rb, [50, 16, 84])))
    pr = (ok.piE / ok.piE_cat).replace([np.inf, -np.inf], np.nan).dropna()
    print("pi_E blended / catalogue: median %.2f" % np.median(pr))
    print(ok.head(15)[["source_id", "G", "branch", "branch_prob", "z", "piE", "piE_cat", "fs_G", "M_16", "M_50",
                       "M_84", "M_cat_traj", "P_M_gt3"]].to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:4])
