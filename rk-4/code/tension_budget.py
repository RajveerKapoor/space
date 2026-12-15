"""Tension budget, December 2026 (post-review version).

Exact GLS refits of the R22 system over every combination of
  anchor     : EDR3 (R22) and five DR4 variants (anchor_v2.py: R22 b,Z; chi2-scaled errors)
  volume prior on the MW calibration: off / on (shift from prior_test.py for the matching zp treatment)
  SN 2007af  : as is / Student-t host offsets (s = 0.075, nu = 4; EM) / its SN offset freed (mean-shift)
  host scatter: REML-fitted s_host on the calibrator-SN rows, re-estimated for each combination (not with Student-t)
Comparisons
  * H0 against CMB LCDM: Planck 2018, SPT+ACT+Planck (2025), P-ACT-LB + DESI DR2 (2025)
  * M_B against the inverse ladder (DESI DR2 BAO + Pantheon+, flat, free piecewise-linear H(z), r_d = 147.09 +- 0.26):
    M_B is node-independent (-19.4236 .. -19.4263), H0 at fixed r_d is not, so the inverse ladder is compared in M_B
    and as the sound horizon the ladder requires.
Linear algebra: P' = C'^-1 by Sherman-Morrison (anchor variance change), host terms by Woodbury (37 x 37).
"""
import numpy as np, pandas as pd
from shoes import ShoesSystem
from anchor_v2 import variants

S = ShoesSystem()
L0 = np.delete(S.L, 44, axis=1); I46, IMB = 45, 42
R22_ROW, R22_SIG = -5.9034, 0.025
U = np.zeros((len(S.y), 37))
for r in range(3130, 3207):
    U[r, np.flatnonzero(S.L[r, :37] != 0)[0]] = 1.0
INV_MB, INV_EMB = -19.4250, 0.0152
RD, ERD = 147.09, 0.26
INV_EMB_TOT = np.sqrt(INV_EMB ** 2 + (5 / np.log(10) * ERD / RD) ** 2 + 0.0015 ** 2)   # + node systematic
REFS = {"Planck 2018": (67.36, 0.54), "SPT+ACT+Planck": (67.19, 0.38), "P-ACT-LB+DESI DR2": (68.43, 0.27)}
VOLUME_SHIFT = {"edr3": -0.0518, "zp free": -0.0403, "zp prior": -0.0188, "zp fixed +4.9": -0.0043, "zp fixed 0": -0.0044, "cluster": 0.0}
P = S.Ci
_, LOGDETC = np.linalg.slogdet(S.C)


def system(m_mw, s_mw):
    """P', y', logdet C' for the anchor row replaced by (m_mw, s_mw)."""
    d = s_mw ** 2 - S.C[3208, 3208]
    pe = P[:, 3208].copy()
    fac = d / (1 + d * pe[3208])
    Pp = P - fac * np.outer(pe, pe)
    y = S.y.copy(); y[3208] = m_mw
    return Pp, y, LOGDETC + np.log1p(d * pe[3208])


def gls(Pp, y, logdetC, L, D=None):
    PL, Py = Pp @ L, Pp @ y
    H, b = L.T @ PL, L.T @ Py
    logdet = logdetC
    if D is not None:
        B = U.T @ Pp; BL = B @ L; By = B @ y; A = B @ U
        K = np.linalg.inv(np.diag(1 / D) + A)
        H = H - BL.T @ K @ BL; b = b - BL.T @ K @ By
        logdet += np.linalg.slogdet(np.eye(37) + D[:, None] * A)[1]
    Hi = np.linalg.inv(H); q = Hi @ b
    r = y - L @ q
    Pr = Pp @ r
    if D is not None:
        Pr = Pr - B.T @ (K @ (B @ r))
    chi2 = float(r @ Pr)
    reml = -0.5 * (logdet + np.linalg.slogdet(H)[1] + chi2)
    return q, Hi, reml, (B if D is not None else None), Pr


def reml_s(Pp, y, ld, L):
    grid = np.concatenate([[1e-4], np.linspace(0.005, 0.20, 40)])
    ll = [gls(Pp, y, ld, L, np.full(37, s ** 2))[2] for s in grid]
    return grid[int(np.argmax(ll))]


def student_t(Pp, y, ld, L, s=0.075, nu=4, iters=300):
    w = np.ones(37)
    for _ in range(iters):
        D = s ** 2 / w
        q, Hi, _, B, Pr = gls(Pp, y, ld, L, D)
        A = B @ U; K = np.linalg.inv(np.diag(1 / D) + A)
        UPV_r = U.T @ Pr
        dhat = D * UPV_r
        UPVU = A - A @ K @ A
        var = D - D * np.diag(UPVU) * D
        wn = (nu + 1) / (nu + (dhat ** 2 + var) / s ** 2)
        if np.max(np.abs(wn - w)) < 1e-7:
            break
        w = wn
    return q, Hi, w


def run():
    ref, av = variants()
    anchors = {"EDR3 (R22)": (0.0, R22_SIG, "edr3")}
    anchors.update({k: (v[0], v[1], v[2]) for k, v in av.items()})
    rows = []
    for an, (dM, sig, mode) in anchors.items():
        for vol in (False, True):
            if vol and VOLUME_SHIFT[mode] == 0.0:
                continue
            m = R22_ROW + dM + (VOLUME_SHIFT[mode] if vol else 0.0)
            Pp, y, ld = system(m, sig)
            for sn in ("as is", "Student-t", "freed"):
                L = np.column_stack([L0, U[:, 26]]) if sn == "freed" else L0
                if sn == "Student-t":
                    q, Hi, w = student_t(Pp, y, ld, L)
                    sh = np.nan; w5584 = w[26]
                else:
                    sh = reml_s(Pp, y, ld, L)
                    q, Hi, _, _, _ = gls(Pp, y, ld, L, np.full(37, sh ** 2) if sh > 1e-3 else None)
                    w5584 = np.nan
                h = 10 ** (q[I46] / 5); eh = h * np.log(10) / 5 * np.sqrt(Hi[I46, I46])
                MB, eMB = q[IMB] - 0.0036, np.sqrt(Hi[IMB, IMB])
                dMB = MB - INV_MB; edMB = np.hypot(eMB, INV_EMB_TOT)
                row = dict(anchor=an, volume_prior=vol, SN2007af=sn, s_host=sh, w_N5584=w5584, H0=h, eH0=eh, MB=MB, eMB=eMB,
                           T_inverse_MB=dMB / edMB, rd_required=RD * 10 ** (-dMB / 5), erd_required=RD * 10 ** (-dMB / 5) * np.log(10) / 5 * edMB)
                for k, (hr, er) in REFS.items():
                    row["T_" + k] = (h - hr) / np.hypot(eh, er)
                rows.append(row)
                print(f"{an:45s} vol={int(vol)} {sn:9s} s={sh:.3f} H0={h:.2f}±{eh:.2f} "
                      + " ".join(f"{row['T_'+k]:.2f}" for k in REFS) + f" | MB {row['T_inverse_MB']:.2f}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv("/home/user/space/rk-4/results/tension_budget.csv", index=False)
    return df


if __name__ == "__main__":
    df = run()
    T = df[[c for c in df.columns if c.startswith("T_")]]
    print("\nmin tension over all rows per reference:\n", T.min().round(2).to_string())
    print("rows with any tension < 3 sigma:", int((T.min(axis=1) < 3).sum()), "of", len(df))
