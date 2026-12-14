"""Combine the population verification with the independent photometric refit of each verified event.

An event stays in the final catalogue if, in the u0 branch preferred after the refit, the deflection along the
refitted best-fit trajectory is still above 3 sigma (calibrated errors) and peaks within 30 deg of it. Its mass is the joint posterior.

usage: python verified_refit_summary.py
"""
import json
import os

import numpy as np
import pandas as pd

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
SRC = ["candidates_cal", "verified_cal", "gaialist_cal"]


def find(sid):
    for s in SRC:
        p = os.path.join(R, s, f"{sid}.json")
        if os.path.exists(p):
            return p, s
    return None, None


def main():
    v = pd.read_csv(os.path.join(R, "verified_thetaE.csv"))
    rows = []
    for _, r in v.iterrows():
        sid = int(r.source_id)
        p, src = find(sid)
        out = dict(source_id=sid, refit_source=src)
        if p is None:
            rows.append(out)
            continue
        s = json.load(open(p))
        bp = s.get("branch_prob") or {}
        ok = [b for b in ("p", "m") if "error" not in s.get(b, {"error": 1})]
        if not ok:
            out.update(refit_ok=False, note="no physical photometric solution")
            rows.append(out)
            continue
        br = max(ok, key=lambda b: bp.get(b, 0.5))
        A, P, Jn = s[br]["astro_map"], s[br]["phot"], s[br]["joint"]
        phi = ((A["phi_rot_best"] + 180) % 360) - 180
        out.update(refit_branch=br, refit_branch_prob=bp.get(br), refit_tE=P["tE"][1], refit_u0=P["u0"][1],
                   refit_piE=P["piE"][1], refit_piE_lo=P["piE"][0], refit_piE_hi=P["piE"][2], refit_fsG=P["fsG_map"], thetaE_refit=A["thetaE"],
                   thetaE_refit_err=A["thetaE_err"], z_refit=A["z_phys"], phi_refit=phi, loo_min_refit=A["loo_min"],
                   thetaE_joint=Jn["thetaE"][2], thetaE_joint_lo=Jn["thetaE"][1], thetaE_joint_hi=Jn["thetaE"][3],
                   M=Jn["M"][2], M_lo=Jn["M"][1], M_hi=Jn["M"][3], M_975=Jn["M"][4], P_M_gt3=Jn["P_M_gt3"],
                   ess=Jn["ess"])
        out["refit_ok"] = bool(A["z_phys"] > 3 and abs(phi) <= 30)
        rows.append(out)
    S = v.merge(pd.DataFrame(rows), on="source_id", how="left")
    S.to_csv(os.path.join(R, "verified_catalogue.csv"), index=False, float_format="%.4f")
    print(S[["source_id", "G", "thetaE", "thetaE_err", "refit_source", "refit_branch", "refit_piE", "thetaE_refit",
             "thetaE_refit_err", "z_refit", "phi_refit", "refit_ok", "M", "M_lo", "M_hi"]].round(3).to_string(index=False))
    print("final:", int(S.refit_ok.fillna(False).sum()), "of", len(S))


if __name__ == "__main__":
    main()
