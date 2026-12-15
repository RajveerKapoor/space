"""Absolute-scale audit (U1 + rulers vs clocks).

Dimensionless data (CMB, BAO, SN shape) are invariant along the CGK scaling
direction. Along that direction H0 = H0_LCDM * lam and every time interval
scales as 1/lam. This script confronts the two remaining worlds with absolute data:
  (i)  lam = 1, distance-network value biased by b (free);
  (ii) lam free (scaling-type early universe), no ladder bias.
Inputs: rk-5 LCDM no-ladder best fit (H0, t0), the free-form A = H0 t0 from the
DESI DR2 + Pantheon+ shape (any FLRW cosmology), and absolute measurements given
as rows (kind, value, err) in CSV files written by the compilation step.
Usage: python abs_scale_audit.py rulers.csv clocks_selected.csv
  rulers.csv columns: name, h0, err
  clocks_selected.csv columns: name, t_obj_gyr, err, delay_gyr
"""
import sys, json, numpy as np, pandas as pd
H0_LCDM, sH0_LCDM = 68.245, 0.45     # rk-5 SPA+DESI DR2+PP LCDM fit (lcdm L0)
import os
# Default since REVIEW_U2: ladder-equivalent A_eff = H0_cosmographic(0.023<z<0.15) * t0 = 0.959 +- 0.009
# (node-independent: 0.9584-0.9593 across node sets; results/review_u2/a_nodes.csv). The pre-registered
# value 0.95258 +- 0.01065 normalised A to the extrapolated H(z=0) node and is kept via ABS_A/ABS_SA.
A = float(os.environ.get("ABS_A", 0.959)); sA = float(os.environ.get("ABS_SA", 0.009))
K = 977.792                          # Gyr km/s/Mpc
def t0_of_H0(h): return A * K / h

def scan(rulers, clocks, ladder=None, lams=np.linspace(0.95, 1.15, 2001)):
    out = []
    for lam in lams:
        h = H0_LCDM * lam
        t0 = t0_of_H0(h); st0 = t0 * sA / A
        chi = {}
        for _, r in rulers.iterrows():
            chi["R:" + r["name"]] = ((r.h0 - h) / r.err) ** 2
        for _, c in clocks.iterrows():
            tb = c.t_obj_gyr + c.delay_gyr      # lower bound on the cosmic age
            z = (tb - t0) / np.hypot(c.err, st0)
            chi["C:" + c["name"]] = max(z, 0.0) ** 2   # one-sided: only a too-young Universe costs
        if ladder is not None:
            chi["L:" + ladder[0]] = ((ladder[1] - h) / ladder[2]) ** 2
        out.append((lam, h, t0, sum(chi.values()), chi))
    best = min(out, key=lambda x: x[3])
    return best, out

if __name__ == "__main__":
    rul = pd.read_csv(sys.argv[1]); clk = pd.read_csv(sys.argv[2])
    ladder = ("H0DN", 73.50, 0.81)
    for lad in (None, ladder):
        best, out = scan(rul, clk, lad)
        lam, h, t0, chi2, parts = best
        print(f"ladder={'none' if lad is None else lad[0]}: best lam={lam:.4f} H0={h:.2f} t0={t0:.2f} chi2={chi2:.2f}")
        for k, v in parts.items():
            print(f"   {k:40s} pull={np.sign(v)*np.sqrt(v):5.2f}")
