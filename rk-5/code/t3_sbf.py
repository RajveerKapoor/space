"""T3 (pre-registered in PLAN.md, commit 7d6bc7d): SBF-distance kill test of the SN-only time-like transition L5t.

T3 alone: SN Ia rows in IR-SBF hosts. y = m_b_corr - mu_SBF. A3: y = M. B3(D_t): y = M + Delta*[D_SBF < D_t].
Joint: T1 calibrators (Cepheid mu) + T1 non-calibrators 0.003<z<0.15 (SBF-host SNe removed) + SBF rows.
  A: y = M + delta*cal + s*sbf ;  B(D_t): y = M + Delta*[D < D_t] + s*sbf  (same parameter count).
Covariance: released Pantheon+SH0ES STAT+SYS submatrix + sigma_mu_host^2 on every pair of rows in the same SBF host.
"""
import sys
import numpy as np, pandas as pd
sys.path.insert(0, "/home/user/space/rk-5/code")
sys.path.insert(0, "/home/user/space/rk-4/code")
import inverse_ladder as il
from kill_tests import Sub

OUT = "/home/user/space/rk-5/results/"

# Jensen+21 WFC3/IR (m-M) and total error; Fornax from Garnavich+23 Table 1 (IR column; ACS in FORNAX_ACS)
SBF = {"IC2597": (33.673, 0.082), "NGC0383": (34.101, 0.084), "NGC0495": (34.049, 0.081), "NGC0524": (32.212, 0.090),
       "NGC0809": (34.376, 0.109), "NGC0890": (33.296, 0.081), "NGC0910": (34.459, 0.093), "NGC1200": (33.660, 0.080),
       "NGC1201": (31.347, 0.074), "NGC1259": (34.365, 0.105), "NGC1272": (34.256, 0.099), "NGC1278": (34.202, 0.106),
       "NGC2258": (33.781, 0.094), "NGC2765": (33.725, 0.083), "NGC2962": (32.532, 0.084), "NGC3392": (33.861, 0.088),
       "NGC4036": (31.776, 0.078), "NGC4386": (32.427, 0.080), "NGC5353": (32.711, 0.076), "NGC5490": (34.267, 0.080),
       "NGC5839": (32.369, 0.078), "NGC6702": (33.992, 0.087), "NGC6964": (33.685, 0.096), "ESO125-G006": (34.896, 0.195),
       "NGC1380": (31.465, 0.075), "NGC1404": (31.453, 0.084), "NGC1316": (31.200, 0.093)}
FORNAX_ACS = {"NGC1380": (31.609, 0.075), "NGC1404": (31.503, 0.072), "NGC1316": (31.583, 0.065)}
# Garnavich+23 SN -> host (Pantheon+ CIDs; PSNJ0107203 = SN 2015ar)
SNHOST = {"1980N": "NGC1316", "1981D": "NGC1316", "2006dd": "NGC1316", "2006mr": "NGC1316", "1992A": "NGC1380",
          "1995D": "NGC2962", "1997E": "NGC2258", "1999ej": "NGC0495", "2000cx": "NGC0524", "2008Q": "NGC0524",
          "2002cs": "NGC6702", "2002ha": "NGC6964", "2003hv": "NGC1201", "2006ef": "NGC0809", "2007cv": "IC2597",
          "2007gi": "NGC4036", "2007on": "NGC1404", "2011iv": "NGC1404", "2008L": "NGC1259", "2008R": "NGC1200",
          "2008hs": "NGC0910", "2008hv": "NGC2765", "2008ia": "ESO125-G006", "2010Y": "NGC3392", "iPTF13ebh": "NGC0890",
          "2014bv": "NGC4386", "PSNJ0107203": "NGC0383", "2015ar": "NGC0383", "2017hle": "NGC0383", "2015bo": "NGC5490",
          "2015bp": "NGC5839", "2016ajf": "NGC1278", "2016arc": "NGC1272", "2019ein": "NGC5353"}
GRID = np.r_[np.arange(10, 100, 2.5), np.arange(100, 301, 10)]


def gls(y, X, Cinv):
    F = X.T @ Cinv @ X
    b = np.linalg.solve(F, X.T @ Cinv @ y)
    r = y - X @ b
    return b, np.linalg.inv(F), float(r @ Cinv @ r)


def load():
    d = pd.read_csv(il.D + "sn/Pantheon+SH0ES.dat", sep=r"\s+")
    n = int(open(il.D + "sn/Pantheon+SH0ES_STAT+SYS.cov").readline())
    cov = np.loadtxt(il.D + "sn/Pantheon+SH0ES_STAT+SYS.cov", skiprows=1).reshape(n, n)
    return d, cov


def run(d, cov, th, m, pv_scale=1.0, sbf=SBF, drop_hosts=(), dmax=1e9, diagcov=False, quiet=False, tag="main"):
    cid = d.CID.astype(str).values
    host = np.array([SNHOST.get(c, "") for c in cid])
    keep_host = np.array([(h in sbf) and (h not in drop_hosts) and (10 ** ((sbf[h][0] - 25) / 5) <= dmax) if h else False for h in host])
    is_sbf = (host != "") & keep_host & (d.IS_CALIBRATOR == 0).values
    any_sbfhost = host != ""   # remove every SBF-host SN from the z-based set (even if its host is dropped in a sensitivity)
    cal = (d.IS_CALIBRATOR == 1).values
    nc = (~cal) & (~any_sbfhost) & (d.zHD > 0.003).values & (d.zHD < 0.15).values
    idx = np.flatnonzero(cal | nc | is_sbf)
    s = d.iloc[idx].reset_index(drop=True)
    C = cov[np.ix_(idx, idx)].copy()
    isc, iss = cal[idx], is_sbf[idx]
    isz = ~(isc | iss)
    h = host[idx]
    if diagcov:  # sensitivity: RAW^2 + 0.10^2 diag, 0.10^2 between duplicate rows of the same SN (SBF rows only)
        js = np.flatnonzero(iss)
        C[np.ix_(js, js)] = 0.0
        for a in js:
            for b in js:
                if s.CID.iloc[a] == s.CID.iloc[b]:
                    C[a, b] = 0.10 ** 2 + (s.m_b_corr_err_RAW.iloc[a] ** 2 if a == b else 0.0)
        # keep cross terms with non-SBF rows at zero for this sensitivity
        jo = np.flatnonzero(~iss)
        C[np.ix_(js, jo)] = 0.0
        C[np.ix_(jo, js)] = 0.0
    if pv_scale != 1.0:
        add = (pv_scale ** 2 - 1) * s.m_b_corr_err_VPEC.values ** 2
        C[np.diag_indices_from(C)] += np.where(isz, add, 0.0)
    musbf = np.array([sbf[x][0] if iss[i] else np.nan for i, x in enumerate(h)])
    esbf = np.array([sbf[x][1] if iss[i] else 0.0 for i, x in enumerate(h)])
    js = np.flatnonzero(iss)
    for a in js:
        for b in js:
            if h[a] == h[b]:
                C[a, b] += esbf[a] ** 2
    DMz = m.DM(th, s.zHD.values)
    mu = np.where(isc, s.CEPH_DIST.values, np.where(iss, musbf, 5 * np.log10((1 + s.zHEL.values) * DMz) + 25))
    Dist = np.where(isc, 10 ** ((s.CEPH_DIST.values - 25) / 5), np.where(iss, 10 ** ((musbf - 25) / 5), DMz))
    y = s.m_b_corr.values - mu
    one = np.ones(len(y))
    Cinv = np.linalg.inv(C)
    Cs_inv = np.linalg.inv(C[np.ix_(js, js)])
    bA, cA, chiA = gls(y, np.c_[one, isc.astype(float), iss.astype(float)], Cinv)
    bA3, cA3, chiA3 = gls(y[js], one[js][:, None], Cs_inv)
    rows = []
    for Dt in GRID:
        after = (Dist < Dt).astype(float)
        bB, cB, chiB = gls(y, np.c_[one, after, iss.astype(float)], Cinv)
        na = int(after[js].sum())
        if 3 <= na <= len(js) - 3:
            b3, c3, chi3 = gls(y[js], np.c_[one[js], after[js]], Cs_inv)
            d3, e3, dchi3 = b3[1], np.sqrt(c3[1, 1]), chi3 - chiA3
        else:
            d3 = e3 = dchi3 = np.nan
        rows.append(dict(D_t=Dt, n_sbf_after=na, n_cal_after=int(after[isc].sum()), n_z_after=int(after[isz].sum()),
                         Delta_joint=bB[1], eDelta_joint=np.sqrt(cB[1, 1]), s_joint=bB[2], dchi2_joint=chiB - chiA,
                         Delta_SBF=d3, eDelta_SBF=e3, dchi2_T3=dchi3))
    df = pd.DataFrame(rows)
    info = dict(tag=tag, pv=pv_scale, n_rows=len(y), n_cal=int(isc.sum()), n_z=int(isz.sum()), n_sbf_rows=int(iss.sum()),
                n_sbf_sn=int(s.CID[iss].nunique()), n_sbf_hosts=int(len(set(h[iss]))),
                M_A=bA[0], delta_A=bA[1], edelta_A=np.sqrt(cA[1, 1]), s_A=bA[2], es_A=np.sqrt(cA[2, 2]), chi2_A=chiA,
                M_SBF=bA3[0], eM_SBF=np.sqrt(cA3[0, 0]), chi2_A3=chiA3, dof_A3=int(iss.sum()) - 1,
                min_dchi2_joint=df.dchi2_joint.min(), Dt_min_joint=df.D_t[df.dchi2_joint.idxmin()])
    if not quiet:
        print(f"[{tag} pv{pv_scale:g}] rows {len(y)}: cal {isc.sum()}, z {isz.sum()}, SBF {iss.sum()} rows / "
              f"{info['n_sbf_sn']} SNe / {info['n_sbf_hosts']} hosts")
        print(f"  A: M={bA[0]:.4f} delta_cal={bA[1]:.4f}+-{info['edelta_A']:.4f} s_SBF={bA[2]:.4f}+-{info['es_A']:.4f} chi2={chiA:.2f}")
        print(f"  SBF-only mean M_SBF = {bA3[0]:.4f} +- {info['eM_SBF']:.4f}, chi2 = {chiA3:.2f} / {info['dof_A3']} dof")
        print(f"  min joint dchi2(B-A) = {info['min_dchi2_joint']:.2f} at D_t = {info['Dt_min_joint']}")
    return df, info, dict(s=s, iss=iss, isc=isc, y=y, Dist=Dist, h=h)


def verdict(m1, m2, rev):
    if rev:
        return "REVIVED"
    if m1 >= 9 and m2 >= 9:
        return "KILLED"
    if m1 >= 9:
        return "KILLED (nominal PV only)"
    if m1 < 4:
        return "SURVIVES"
    return "INCONCLUSIVE"


def main():
    d, cov = load()
    m = Sub(zmin=0.023)
    th, _, _, _ = m.fit()
    pd.set_option("display.width", 220)
    out = {}
    df1, i1, aux = run(d, cov, th, m, 1.0)
    df2, i2, _ = run(d, cov, th, m, 2.0)
    t1 = pd.read_csv(OUT + "t1_transition_pv1.csv")
    print(df1[df1.D_t <= 100].round(3).to_string(index=False))
    # pulls vs the T1 model-B step
    print("\nT3-alone step vs the T1 step (L5t prediction):")
    pulls = []
    for Dt in [50, 52.5, 55, 57.5, 60]:
        r3 = df1[np.isclose(df1.D_t, Dt)].iloc[0]
        rt = t1[np.isclose(t1.D_t, Dt)].iloc[0]
        p = (rt.Delta_B - r3.Delta_SBF) / np.hypot(rt.eDelta_B, r3.eDelta_SBF)
        pulls.append(dict(D_t=Dt, Delta_T1=rt.Delta_B, eT1=rt.eDelta_B, Delta_SBF=r3.Delta_SBF, eSBF=r3.eDelta_SBF,
                          dchi2_T3=r3.dchi2_T3, pull=p))
    pdf = pd.DataFrame(pulls)
    print(pdf.round(3).to_string(index=False))
    win = df1[(df1.D_t >= 40) & (df1.D_t <= 70)]
    rev = False
    for _, r in win.iterrows():
        rt = t1[np.isclose(t1.D_t, r.D_t)].iloc[0]
        p = (rt.Delta_B - r.Delta_SBF) / np.hypot(rt.eDelta_B, r.eDelta_SBF)
        if r.dchi2_T3 <= -9 and abs(p) < 2:
            rev = True
    v = verdict(i1["min_dchi2_joint"], i2["min_dchi2_joint"], rev)
    print(f"\nJoint min dchi2: PV1 {i1['min_dchi2_joint']:.2f} (D_t={i1['Dt_min_joint']}), PV2 {i2['min_dchi2_joint']:.2f} "
          f"(D_t={i2['Dt_min_joint']}); REVIVED={rev}")
    print("T3 verdict on L5t:", v)
    df1.to_csv(OUT + "t3_sbf_pv1.csv", index=False)
    df2.to_csv(OUT + "t3_sbf_pv2.csv", index=False)
    pdf.to_csv(OUT + "t3_sbf_pulls.csv", index=False)
    # per-SN table (SBF rows)
    s, iss, y, Dist, h = aux["s"], aux["iss"], aux["y"], aux["Dist"], aux["h"]
    tab = pd.DataFrame(dict(CID=s.CID[iss].values, IDSURVEY=s.IDSURVEY[iss].values, host=h[iss], D_SBF=Dist[iss],
                            zHD=s.zHD[iss].values, m_b_corr=s.m_b_corr[iss].values, y=y[iss]))
    tab.sort_values("D_SBF").to_csv(OUT + "t3_sbf_rows.csv", index=False)
    # sensitivities
    sens = {}
    for tag, kw in [("fornax_ACS", dict(sbf={**SBF, **FORNAX_ACS})), ("no_NGC1316", dict(drop_hosts=("NGC1316",))),
                    ("diagcov", dict(diagcov=True)), ("D_le_80", dict(dmax=80.0))]:
        a, ia, _ = run(d, cov, th, m, 1.0, quiet=True, tag=tag, **kw)
        b, ib, _ = run(d, cov, th, m, 2.0, quiet=True, tag=tag, **kw)
        r55 = a[np.isclose(a.D_t, 55)].iloc[0]
        sens[tag] = dict(min_joint_pv1=ia["min_dchi2_joint"], Dt_pv1=ia["Dt_min_joint"], min_joint_pv2=ib["min_dchi2_joint"],
                         Dt_pv2=ib["Dt_min_joint"], Delta_SBF_55=r55.Delta_SBF, eDelta_SBF_55=r55.eDelta_SBF,
                         min_dchi2_T3=a.dchi2_T3.min(), n_sbf_rows=ia["n_sbf_rows"])
    sdf = pd.DataFrame(sens).T
    print("\nSensitivities (not used for the verdict):")
    print(sdf.round(3).to_string())
    sdf.to_csv(OUT + "t3_sbf_sensitivities.csv")
    import json
    json.dump(dict(main_pv1=i1, main_pv2=i2, verdict=v, revived=rev, pulls=pulls, sensitivities=sens),
              open(OUT + "t3_sbf.json", "w"), indent=1, default=float)
    return v


if __name__ == "__main__":
    main()
