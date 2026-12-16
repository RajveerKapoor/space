"""Attack A, P2 kill test (PREREG.md section 3). Same-scale calibrator vs non-calibrator SNe Ia.
D1: Li+25 (arXiv:2504.08921) Table 3, TRGB mu-bar and Pantheon+ standardized mags (not blind; see PREREG 0).
D2: SBF-host SNe (Garnavich+23 list, Pantheon+SH0ES rows, as code/t3_sbf.py), Fornax removed, Jensen+25 TRGB zp.
Prediction: Delta = <M>(non-cal) - <M>(R22 cal) = -0.172 (P2), 0 (null / P1)."""
import sys, json
import numpy as np, pandas as pd
sys.path.insert(0, "/home/user/space/rk-5/code"); sys.path.insert(0, "/home/user/space/rk-4/code")
import t3_sbf as t3

HERE = "/home/user/space/rk-5/attacks/A/"
P2 = -0.172

def d1_table():
    cols = ["n","gal","muH","sH","srcH","muA","sA","muJ","sJ","srcJ","muF","sF","mubar","smu","sn","m","sm","MB","sMB","H0","muC","sC"]
    t = pd.read_csv(HERE + "li25_table3_raw.csv", header=None, names=cols, na_values=["--"])
    t["sn"] = t.sn.str.strip(); t["gal"] = t.gal.str.strip()
    t["C"] = t.muC.notna()
    return t

def d1_block(t, mu_col="mubar", s_col="smu", byhost=False, drop=()):
    t = t[~t.gal.isin(drop)].copy()
    mu = t[mu_col].fillna(t.mubar).values; smu = t[s_col].fillna(t.smu).values
    y = t.m.values - mu
    # sigma(M_B) column contains SN + distance error; rebuild: SN part = sqrt(sMB^2 - smu_bar^2) (floor 0.05)
    ssn = np.sqrt(np.clip(t.sMB.values**2 - t.smu.values**2, 0.05**2, None))
    C = np.diag(ssn**2)
    g = t.gal.values
    for i in range(len(t)):
        for j in range(len(t)):
            if g[i] == g[j]:
                C[i, j] += smu[i] * smu[j] if i != j else smu[i]**2
    if byhost:
        cep_hosts = set(t.gal[t.C])
        grp = np.where(t.gal.isin(cep_hosts), "C", "N")
    else:
        grp = np.where(t.C, "C", "N")
    return y, C, grp, t

def d2_block(pv_scale=1.0, extra=0.04, shift=-0.011, cal=0.048):
    d, cov = t3.load()
    cid = d.CID.astype(str).values
    host = np.array([t3.SNHOST.get(c, "") for c in cid])
    fornax = {"NGC1316", "NGC1380", "NGC1404"}
    keep = np.array([(h in t3.SBF) and (h not in fornax) for h in host]) & (d.IS_CALIBRATOR == 0).values
    idx = np.flatnonzero(keep)
    s = d.iloc[idx].reset_index(drop=True); h = host[idx]
    mu = np.array([t3.SBF[x][0] + shift for x in h]); smu = np.array([np.hypot(t3.SBF[x][1], extra) for x in h])
    y = s.m_b_corr.values - mu
    C = cov[np.ix_(idx, idx)].copy()
    for i in range(len(idx)):
        for j in range(len(idx)):
            if h[i] == h[j]:
                C[i, j] += smu[i] * smu[j]
    C += cal**2
    D = 10 ** ((mu - 25) / 5)
    return y, C, np.array(["S"] * len(idx)), pd.DataFrame({"CID": s.CID, "host": h, "D": D, "y": y})

def fit(y, C, grp, labels):
    X = np.column_stack([(grp == L).astype(float) for L in labels])
    Ci = np.linalg.inv(C)
    b, cb, chi2 = t3.gls(y, X, Ci)
    return b, cb, chi2, len(y) - len(labels)

def joint(y1, C1, g1, y2, C2, g2):
    y = np.r_[y1, y2]; C = np.block([[C1, np.zeros((len(y1), len(y2)))], [np.zeros((len(y2), len(y1))), C2]])
    return y, C, np.r_[g1, g2]

def contrast(b, cb, w):  # w: weights on params
    w = np.asarray(w, float); return float(w @ b), float(np.sqrt(w @ cb @ w))

def sigext(y, C, grp, labels):
    """PREREG rule: add common sigma_extra on diagonal until chi2/dof = 1 (if > 1)."""
    b, cb, chi2, dof = fit(y, C, grp, labels)
    if chi2 / dof <= 1: return 0.0
    lo, hi = 0.0, 0.5
    for _ in range(60):
        m = 0.5 * (lo + hi)
        _, _, c2, _ = fit(y, C + np.eye(len(y)) * m**2, grp, labels)
        lo, hi = (m, hi) if c2 / dof > 1 else (lo, m)
    return 0.5 * (lo + hi)

def report(name, D, s):
    return {"name": name, "Delta": round(D, 4), "sigma": round(s, 4), "z_P2": round((D - P2) / s, 2), "z_0": round(D / s, 2)}

def main():
    out = {}
    t = d1_table()
    y1, C1, g1, t1 = d1_block(t)
    out["D1_counts"] = {"C": int((g1 == "C").sum()), "N": int((g1 == "N").sum())}
    se1 = sigext(y1, C1, g1, ["C", "N"])
    for tag, ext in [("nominal", 0.0), ("sigma_extra", se1)]:
        b, cb, chi2, dof = fit(y1, C1 + np.eye(len(y1)) * ext**2, g1, ["C", "N"])
        D, s = contrast(b, cb, [-1, 1])
        out[f"D1_{tag}"] = dict(report("D1 " + tag, D, s), MC=round(b[0], 4), MN=round(b[1], 4), chi2=round(chi2, 2), dof=dof, sigma_extra=round(ext, 4))
    y2, C2, g2, t2 = d2_block()
    out["D2_rows"] = int(len(y2)); out["D2_hosts"] = int(t2.host.nunique())
    # D2 internal scatter rule
    se2 = sigext(y2, C2, g2, ["S"])
    out["D2_sigma_extra"] = round(se2, 4)
    for tag, e1, e2 in [("nominal", 0.0, 0.0), ("sigma_extra", se1, se2)]:
        y, C, g = joint(y1, C1 + np.eye(len(y1)) * e1**2, g1, y2, C2 + np.eye(len(y2)) * e2**2, g2)
        b, cb, chi2, dof = fit(y, C, g, ["C", "N", "S"])
        D2, s2 = contrast(b, cb, [-1, 0, 1])
        out[f"D2_{tag}"] = dict(report("D2 " + tag, D2, s2), MS=round(b[2], 4))
        # combined: inverse-variance weight of (N - C) and (S - C) contrasts with covariance
        A = np.array([[-1, 1, 0], [-1, 0, 1]], float)
        v = A @ b; V = A @ cb @ A.T; Vi = np.linalg.inv(V); one = np.ones(2)
        Dc = float(one @ Vi @ v / (one @ Vi @ one)); sc = float(1 / np.sqrt(one @ Vi @ one))
        out[f"combined_{tag}"] = report("combined " + tag, Dc, sc)
        # D2 far (D > 40 Mpc)
        far = (t2.D.values > 40)
        yf, Cf, gf = joint(y1, C1 + np.eye(len(y1)) * e1**2, g1, y2[far], (C2 + np.eye(len(y2)) * e2**2)[np.ix_(far, far)], g2[far])
        bf, cbf, _, _ = fit(yf, Cf, gf, ["C", "N", "S"])
        Df, sf = contrast(bf, cbf, [-1, 0, 1])
        out[f"D2far_{tag}"] = dict(report("D2 D>40Mpc " + tag, Df, sf), n=int(far.sum()))
    # sensitivities (not for verdict)
    sens = {}
    for tag, kw in [("D1_byhost", dict(byhost=True)), ("D1_noN1316", dict(drop=("N1316",))), ("D1_A22", dict(mu_col="muA", s_col="sA"))]:
        yy, CC, gg, _ = d1_block(t, **kw)
        b, cb, _, _ = fit(yy, CC, gg, ["C", "N"]); D, s = contrast(b, cb, [-1, 1]); sens[tag] = report(tag, D, s)
    y2b, C2b, g2b, _ = d2_block(extra=0.0)
    y, C, g = joint(y1, C1, g1, y2b, C2b, g2b); b, cb, _, _ = fit(y, C, g, ["C", "N", "S"])
    sens["D2_no_pergal_0.04"] = report("D2 no 0.04", *contrast(b, cb, [-1, 0, 1]))
    # Cepheid-scale SBF vs R22 Cepheid mu for group C
    tc = t.copy(); tc["mubar_c"] = tc.muC.fillna(tc.mubar); tc["smu_c"] = tc.sC.fillna(tc.smu)
    yc, Cc, gc, _ = d1_block(tc, mu_col="mubar_c", s_col="smu_c")
    y2c, C2c, g2c, _ = d2_block(shift=0.0, extra=0.0, cal=0.09)  # Blakeslee+21 Cepheid-based SBF systematic 0.09
    y, C, g = joint(yc[gc == "C"], Cc[np.ix_(gc == "C", gc == "C")], gc[gc == "C"], y2c, C2c, g2c)
    b, cb, _, _ = fit(y, C, g, ["C", "S"]); sens["D2_cepheid_scale"] = report("D2 Cepheid scale", *contrast(b, cb, [-1, 1]))
    out["sensitivities"] = sens
    # verdict
    c = out["combined_nominal"]; d2 = out["D2_nominal"]
    if c["z_P2"] >= 4 and d2["z_P2"] >= 2.5: v = "KILLED (P2-sel)"
    elif c["z_0"] >= 3 and c["Delta"] < 0 and c["z_P2"] <= 2: v = "SUPPORTED"
    else: v = "INCONCLUSIVE"
    out["verdict_P2sel"] = v
    out["verdict_P2vol"] = "KILLED" if out["D2far_nominal"]["z_P2"] >= 4 else "not killed"
    json.dump(out, open(HERE + "p2_samescale.json", "w"), indent=1)
    t2.to_csv(HERE + "p2_d2_rows.csv", index=False)
    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()
