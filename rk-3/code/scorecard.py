"""One table with every test for every shortlisted signal, and a fixed classification rule.

Inputs (work/): triage/shortlist.csv; tesscut_batch/summary.jsonl (own photometry, in-sample and out-of-sample);
indep_alt_sap/summary.jsonl (Sectors 1-81 in SPOC two-minute and raw-QLP light curves);
indep_sap/summary.jsonl (Sectors >= 82 in SPOC, TESS-SPOC and raw-QLP light curves).

Rule (z = (measured - expected)/error, s = measured/error):
  refuted     : any out-of-sample measurement (own photometry in unused sectors, or HLSP Sectors >= 82) with
                >= 2 events and z < -4
  strong      : >= 2 independent reductions (SPOC two-minute, raw QLP, own photometry) with s >= 4 and z > -2.5,
                and not refuted
  supported   : exactly one such reduction, not refuted
  unresolved  : everything else
Usage: python scorecard.py WORK_DIR OUT.csv"""
import sys, json
from pathlib import Path
import numpy as np
import pandas as pd

w = Path(sys.argv[1])
s = pd.read_csv(w / "triage" / "shortlist.csv")


def load(f):
    d = {}
    if (w / f).exists():
        for l in open(w / f):
            r = json.loads(l); d[r["key"]] = r
    return d


own, alt, s82 = load("tesscut_batch/summary.jsonl"), load("indep_alt_sap/summary.jsonl"), load("indep_sap/summary.jsonl")
rows = []
for _, r in s.iterrows():
    k = r.key; exp = r.depth_local_ppm
    row = dict(key=k, tic=int(r.tic), period=r.period, depth_ppm=round(exp), snr=round(r.snr, 2), rp_rearth=round(r.rp_rearth, 2),
               insol=round(r.insol, 2), tmag=round(r.tmag, 2), n_transits=int(r.n_tr), known_class=r.known_class)
    reps, oos_refute = [], False
    o = own.get(k, {})
    if o.get("ins_n"):
        row.update(own_ins=f"{o['ins_depth']:.0f}+-{o['ins_err']:.0f} (chi2 {o['ins_chi2']:.0f}/{o['ins_dof']})")
        if o["ins_depth"] / o["ins_err"] >= 4 and (o["ins_depth"] - exp) / o["ins_err"] > -2.5:
            reps.append("own")
    if o.get("oos_n"):
        z = (o["oos_depth"] - exp) / o["oos_err"]
        row.update(own_oos=f"{o['oos_depth']:.0f}+-{o['oos_err']:.0f} (n={o['oos_n']}, z={z:.1f})")
        if o["oos_n"] >= 2 and z < -4 and o["oos_err"] < exp:
            oos_refute = True
    a = alt.get(k, {})
    for prod in ("SPOC", "QLP"):
        if a.get(f"{prod}_n"):
            d, e = a[f"{prod}_depth"], a[f"{prod}_err"]
            row[f"alt_{prod}"] = f"{d:.0f}+-{e:.0f} (n={a[f'{prod}_n']})"
            if d / e >= 4 and (d - exp) / e > -2.5:
                reps.append(prod)
    b = s82.get(k, {})
    for prod in ("SPOC", "TESS-SPOC", "QLP"):
        if b.get(f"{prod}_n"):
            d, e, n = b[f"{prod}_depth"], b[f"{prod}_err"], b[f"{prod}_n"]
            z = (d - exp) / e
            row[f"s82_{prod}"] = f"{d:.0f}+-{e:.0f} (n={n}, z={z:.1f})"
            if n >= 2 and z < -4 and e < exp:
                oos_refute = True
    row["reproduced_in"] = ",".join(reps)
    row["verdict"] = "refuted" if oos_refute else ("strong" if len(reps) >= 2 else ("supported" if len(reps) == 1 else "unresolved"))
    rows.append(row)
out = pd.DataFrame(rows).sort_values(["verdict", "snr"], ascending=[True, False])
out.to_csv(sys.argv[2], index=False)
print(out.verdict.value_counts().to_string())
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 40)
print(out[out.verdict.isin(["strong", "supported"])][["tic", "period", "depth_ppm", "rp_rearth", "insol", "tmag", "n_transits",
      "reproduced_in", "own_ins", "own_oos", "alt_SPOC", "alt_QLP", "s82_QLP", "verdict"]].to_string(index=False))
