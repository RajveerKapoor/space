"""Tension budget, December 2026: SH0ES ladder variants (Gaia DR4 MW anchor, NGC 5584 / SN 2007af treatment,
host variance component) against early-universe and inverse-ladder references.

Ladder variants are exact GLS refits of the R22 system.  The inverse ladder (this work) is DESI DR2 BAO +
Pantheon+ with a free piecewise-linear H(z), calibrated with the Planck LCDM sound horizon r_d = 147.09 +- 0.26 Mpc.
The SN-magnitude zero-points are compared on the Pantheon+ system (y_SH0ES - m_b_corr = +0.007 mag, median over 77 LCs).
"""
import numpy as np, pandas as pd
from shoes import ShoesSystem

S = ShoesSystem()
L0 = np.delete(S.L, 44, axis=1); I46, IMB = 45, 42
R22_ROW = -5.9034
U = np.zeros((len(S.y), 37))
for r in range(3130, 3207):
    U[r, np.flatnonzero(S.L[r, :37] != 0)[0]] = 1.0
SYS_OFFSET = 0.007                     # y_SH0ES - m_b_corr(Pantheon+) for calibrators
INV = dict(MB=-19.4250, eMB=0.0152, H0=67.561, eH0=0.659)   # results/inverse_ladder.csv, free H(z), r_d = 147.09
RD, ERD = 147.09, 0.26
eMB_inv = np.hypot(INV["eMB"], 5 / np.log(10) * ERD / RD)
eH0_inv = np.hypot(INV["eH0"], INV["H0"] * ERD / RD)

ANCHORS = {   # MW anchor row value and sigma; DR4 rows = R22 row + (DR4 M1 - EDR3-pipeline M1), sigma = stat (+) 0.010 sys
    "EDR3 (R22)": (R22_ROW, 0.025),
    "DR4 field, zp pinned by cluster test": (R22_ROW + 0.0016, np.hypot(0.0153, 0.010)),
    "DR4 field, zp free (self-calibrated)": (R22_ROW - 0.0409, np.hypot(0.0208, 0.010)),
    "DR4 cluster Cepheids, zp 0": (R22_ROW + 0.0123, np.hypot(0.0172, 0.010)),
}


def fit(anchor="EDR3 (R22)", free_5584=False, s_host=0.0):
    y = S.y.copy(); C = S.C.copy()
    m, s = ANCHORS[anchor]
    y[3208] = m; C[3208, 3208] = s ** 2
    if s_host > 0:
        C = C + s_host ** 2 * U @ U.T
    L = np.column_stack([L0, U[:, 26]]) if free_5584 else L0
    P = np.linalg.inv(C)
    H = L.T @ P @ L; Hi = np.linalg.inv(H)
    q = Hi @ (L.T @ P @ y)
    h = 10 ** (q[I46] / 5)
    return dict(H0=h, eH0=h * np.log(10) / 5 * np.sqrt(Hi[I46, I46]), MB=q[IMB] - SYS_OFFSET, eMB=np.sqrt(Hi[IMB, IMB]))


REFS = {"Planck 2018": (67.36, 0.54), "SPT+ACT+Planck CMB (2025)": (67.19, 0.38), "P-ACT-LB + DESI DR2 (2025)": (68.43, 0.27),
        "Inverse ladder (this work)": (INV["H0"], eH0_inv)}

if __name__ == "__main__":
    rows = []
    for a in ANCHORS:
        for f5 in (False, True):
            for sh in (0.0, 0.075):
                if sh and not f5:
                    continue
                r = fit(a, f5, sh)
                dMB = r["MB"] - INV["MB"]; edMB = np.hypot(r["eMB"], eMB_inv)
                row = dict(anchor=a, N5584_SN_offset_free=f5, s_host=sh, **r,
                           dMB_vs_inverse=dMB, sig_MB=dMB / edMB, rd_required=RD * 10 ** (-dMB / 5),
                           erd_required=RD * 10 ** (-dMB / 5) * np.log(10) / 5 * edMB)
                for k, (h, e) in REFS.items():
                    row["T[" + k + "]"] = (r["H0"] - h) / np.hypot(r["eH0"], e)
                rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv("/home/user/space/rk-4/results/tension_budget.csv", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
    print(df.round(3).to_string())
    print("inverse ladder M_B = %.4f +- %.4f (incl r_d err); H0 = %.2f +- %.2f" % (INV["MB"], eMB_inv, INV["H0"], eH0_inv))
