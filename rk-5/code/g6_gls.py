"""G6 redone as a joint GLS fit with the released Pantheon+SH0ES STAT+SYS covariance (referee REVIEW_1, fix 1).

The old survey_offsets.py weighted calibrators by m_b_corr_err_DIAG. For calibrators that error is dominated by the
peculiar-velocity term, which does not apply to a Cepheid distance, so the nearest calibrators got almost no weight.
Here everything is fitted at once:
  * DESI DR2 BAO (r_d = 147.09 Mpc) with a free-form piecewise-linear H(z) (rk-4 inverse_ladder nodes);
  * Hubble-flow SNe (z_HD > 0.023, IS_CALIBRATOR = 0): m_b_corr = M_HF[g] + mu_model(z);
  * calibrator SNe (IS_CALIBRATOR = 1): m_b_corr = M_HF[g] + Delta[g] + CEPH_DIST;
  * one covariance for all SN rows, taken from the released STAT+SYS matrix. It contains the Cepheid host-distance
    term and the correlations between duplicate light curves of the same SN.
Delta_s = M_cal,s - M_HF,s is the within-photometric-system calibrator offset. A cross-survey zero-point cancels in
it, and the ladder value 73 needs Delta_s = 0.

Groupings: 'single' (one M_HF, one Delta: the plain joint fit), 'rk5' (survey_offsets.GROUPS) and 'idsurvey' (one
group per Pantheon+ IDSURVEY). For each grouping we fit (a) one Delta per system that has calibrators and (b) one
common Delta. The homogeneity chi2 is chi2(b) - chi2(a), with n_sys - 1 dof. It is cross-checked against the GLS
scatter of the per-system Delta_s about their weighted mean, using their full covariance.

Run from rk-5/code:  python g6_gls.py   -> results/g6_gls_systems.csv, results/g6_gls_summary.csv/.json
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, time
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.linalg import cholesky
from scipy.stats import chi2 as chi2dist

sys.path.insert(0, "/home/user/space/rk-4/code")
sys.path.insert(0, "/home/user/space/rk-5/code")
import inverse_ladder as il
from survey_offsets import GROUPS

OUT = "/home/user/space/rk-5/results/"
NODES = (0, 0.1, 0.25, 0.4, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0, 2.4)
ZMIN = 0.023


def load():
    d = pd.read_csv(il.D + "sn/Pantheon+SH0ES.dat", sep=r"\s+")
    n = int(open(il.D + "sn/Pantheon+SH0ES_STAT+SYS.cov").readline())
    cov = np.loadtxt(il.D + "sn/Pantheon+SH0ES_STAT+SYS.cov", skiprows=1).reshape(n, n)
    return d, cov


class Joint(il.Model):
    """Parameters: H(z) nodes, M_HF per group (HF + calibrator rows), Delta per calibrator group (or one common)."""

    def __init__(self, d, cov, group_of, common_delta=False, zmin=ZMIN):
        self.bao, cb = il.load_bao()
        sel = (((d.zHD > zmin) & (d.IS_CALIBRATOR == 0)) | (d.IS_CALIBRATOR == 1)).values
        i = np.flatnonzero(sel)
        self.sn = d.iloc[i].reset_index(drop=True)
        self.iscal = self.sn.IS_CALIBRATOR.values == 1
        self.Ws = cholesky(np.linalg.inv(cov[np.ix_(i, i)]))
        self.Wb = cholesky(np.linalg.inv(cb))
        self.nodes = np.array(NODES, float)
        self.zg = np.linspace(0, 2.5, 5001)
        self.lcdm = False
        g = self.sn.apply(group_of, axis=1).astype(str).values
        self.groups = sorted(set(g))
        self.gi = np.array([self.groups.index(x) for x in g])
        self.cal_groups = sorted(set(g[self.iscal]))
        self.common = common_delta
        if common_delta:
            self.di = np.zeros(len(g), int)
            self.nD = 1
        else:
            self.di = np.array([self.cal_groups.index(x) if c else 0 for x, c in zip(g, self.iscal)])
            self.nD = len(self.cal_groups)
        self.nM = len(self.groups)
        self.mu_cal = self.sn.CEPH_DIST.values
        self.hf_dl_z = self.sn.zHD.values
        self.hf_zhel = self.sn.zHEL.values

    def resid(self, th):
        nn = len(self.nodes)
        M = th[nn:nn + self.nM]
        D = th[nn + self.nM:]
        b = self.bao
        dm = self.DM(th, b.z.values) / il.RD0
        dh = il.C / self.H(th, b.z.values) / il.RD0
        dv = (b.z.values * dm ** 2 * dh) ** (1 / 3)
        pred = np.where(b.q == "DM_over_rs", dm, np.where(b.q == "DH_over_rs", dh, dv))
        rb = self.Wb @ (b.v.values - pred)
        mu = 5 * np.log10((1 + self.hf_zhel) * self.DM(th, self.hf_dl_z)) + 25
        mu = np.where(self.iscal, self.mu_cal, mu)
        model = M[self.gi] + np.where(self.iscal, D[self.di], 0.0) + mu
        rs = self.Ws @ (self.sn.m_b_corr.values - model)
        return np.concatenate([rb, rs])

    def fit(self):
        th0 = list(68 * np.sqrt(0.31 * (1 + self.nodes) ** 3 + 0.69)) + [-19.43] * self.nM + [0.17] * self.nD
        r = least_squares(self.resid, th0, method="trf", x_scale="jac", xtol=1e-12, ftol=1e-12, gtol=1e-12)
        cov = np.linalg.pinv(r.jac.T @ r.jac)
        return r.x, cov, float(np.sum(r.fun ** 2)), len(r.fun) - len(r.x)


GROUPINGS = {
    "single": lambda row: "all",
    "rk5": lambda row: GROUPS.get(int(row.IDSURVEY), "other"),
    "idsurvey": lambda row: "%d" % int(row.IDSURVEY) + (" (%s)" % GROUPS[int(row.IDSURVEY)] if int(row.IDSURVEY) in GROUPS else ""),
}


def main():
    t0 = time.time()
    d, cov = load()
    sys_rows, summ = [], []
    for gname, gfun in GROUPINGS.items():
        ma = Joint(d, cov, gfun, common_delta=False)
        tha, Ca, chia, dofa = ma.fit()
        mb = Joint(d, cov, gfun, common_delta=True)
        thb, Cb, chib, dofb = mb.fit()
        nn = len(ma.nodes)
        sM = slice(nn, nn + ma.nM)
        sD = slice(nn + ma.nM, None)
        Mv, eM = tha[sM], np.sqrt(np.diag(Ca)[sM])
        Dv, CD = tha[sD], Ca[sD, sD]
        eD = np.sqrt(np.diag(CD))
        for k, g in enumerate(ma.groups):
            hf = (ma.gi == k) & ~ma.iscal
            cal = (ma.gi == k) & ma.iscal
            row = dict(grouping=gname, system=g, n_HF=int(hf.sum()), zmed_HF=float(np.median(ma.sn.zHD[hf])) if hf.any() else np.nan,
                       n_cal_rows=int(cal.sum()), n_cal_SN=int(ma.sn.CID[cal].nunique()), M_HF=Mv[k], eM_HF=eM[k])
            if g in ma.cal_groups:
                j = ma.cal_groups.index(g)
                row.update(Delta=Dv[j], eDelta=eD[j], nsig=Dv[j] / eD[j], M_cal=Mv[k] + Dv[j])
            sys_rows.append(row)
        # GLS weighted mean of per-system Delta with full covariance, and the scatter chi2 about it
        Ci = np.linalg.inv(CD)
        one = np.ones(len(Dv))
        wmean = one @ Ci @ Dv / (one @ Ci @ one)
        ewm = 1 / np.sqrt(one @ Ci @ one)
        r = Dv - wmean
        chi_scatter = float(r @ Ci @ r)
        Dc, eDc = thb[-1], np.sqrt(Cb[-1, -1])
        dchi = chib - chia
        nsys = len(ma.cal_groups)
        summ.append(dict(grouping=gname, n_systems_with_cal=nsys, n_groups=ma.nM, Delta_common=Dc, eDelta_common=eDc,
                         nsig_common=Dc / eDc, Delta_wmean_of_systems=wmean, eDelta_wmean=ewm,
                         chi2_per_system_fit=chia, dof_per_system_fit=dofa, chi2_common_fit=chib, dof_common_fit=dofb,
                         homog_chi2=dchi, homog_dof=nsys - 1, homog_p=float(chi2dist.sf(dchi, nsys - 1)) if nsys > 1 else np.nan,
                         homog_chi2_scatter=chi_scatter, Delta_min=Dv.min(), Delta_max=Dv.max(),
                         nsig_min=(Dv / eD).min(), nsig_max=(Dv / eD).max(),
                         H0_at_rd147=thb[0], M_HF_if_single=thb[nn] if ma.nM == 1 else np.nan))
        print(f"[{gname}] {nsys} systems: common Delta = {Dc:.4f} +- {eDc:.4f} ({Dc / eDc:.2f} sigma); "
              f"homogeneity chi2 = {dchi:.2f}/{nsys - 1} (scatter form {chi_scatter:.2f}); ({time.time() - t0:.0f}s)", flush=True)
    sysdf = pd.DataFrame(sys_rows)
    sumdf = pd.DataFrame(summ)
    pd.set_option("display.width", 250)
    print(sysdf.round(4).to_string(index=False))
    print(sumdf.round(4).T.to_string())
    sysdf.to_csv(OUT + "g6_gls_systems.csv", index=False)
    sumdf.to_csv(OUT + "g6_gls_summary.csv", index=False)
    with open(OUT + "g6_gls_summary.json", "w") as f:
        json.dump(dict(notes="Joint GLS: DESI DR2 BAO + Pantheon+ HF (zHD>0.023) + calibrators via CEPH_DIST, released STAT+SYS "
                             "covariance; Delta = M_cal - M_HF within a photometric group; r_d = 147.09 (Delta is r_d-independent).",
                       summary=sumdf.to_dict(orient="records")), f, indent=1, default=float)


if __name__ == "__main__":
    main()
