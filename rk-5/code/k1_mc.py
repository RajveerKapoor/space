"""K1 significance with Monte Carlo errors on the age factor A (referee REVIEW_1, fix 3).

age_factor.py propagates the node errors of the free-form DESI DR2 BAO + Pantheon+ fit to A = H0 t0 with the Gaussian
(Laplace) approximation. Here we check that error by refitting noisy mocks:
  truth    = the best-fit flat free-form H(z) and M_B from the real data (r_d = 147.09; A does not depend on r_d);
  mocks    = truth + correlated Gaussian noise drawn from the DESI DR2 BAO covariance and the Pantheon+ STAT+SYS
             covariance (Hubble flow, z_HD > 0.023);
  refits   = (a) flat free-form H(z) [as age_factor.py]; (b) the same plus a free curvature Omega_k, where
             D_M = D_C S_k(Omega_k (H0 D_C/c)^2), with H0 = H(z=0) (Omega_k is r_d-independent);
  A_max    = A_low(0..2.4) + (2/3) / (E(2.4) sqrt(1 - f_x)), with f_x <= 0.10 (fraction of w<0 components at z = 2.4;
             in the curved fit an open-curvature term counts towards f_x, and a closed one only strengthens the bound).
sigma_A(MC) = scatter of A_max over mock refits. The mean Laplace sigma per mock and the bias are reported as well.

Ages-only significance vs the ladder (SH0ES R22 73.04 +- 1.04; H0DN 73.50 +- 0.81):
  H0_age = A_max GYR / t_U, with eH0 = H0_age sqrt((sA/A)^2 + (s_t/t_U)^2) and s_t = stat (+) sys;
  t_U: GC-III 13.57 (0.15 stat, 0.23 sys); GC-IV 13.81 (0.25, 0.23); formation-delay shifts 0 and -0.1 Gyr.
A variants: Laplace (as age_factor.py) | flat with sigma from MC | Omega_k free (A from the curved fit on data,
sigma from MC curved refits). The ages-only number does not use the CC arm. A naive independent combination with
the model-scaled CC H0 (cc_model_cov.py, IMF+SPS+stlib) is added as a reference if that file exists.

Run from rk-5/code:  python k1_mc.py [N_MOCK]   (default 250)
  -> results/k1_mc_mocks.csv, results/k1_mc_A.csv, results/k1_mc_significance.csv, results/k1_mc.json
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, time
import numpy as np, pandas as pd
from scipy.optimize import least_squares

sys.path.insert(0, "/home/user/space/rk-4/code")
import inverse_ladder as il

OUT = "/home/user/space/rk-5/results/"
GYR = 977.792
FX = 0.10
LADDER = {"SH0ES R22": (73.04, 1.04), "H0DN 2025": (73.50, 0.81)}
AGES = {"GC-III Valcin+25": (13.57, 0.15, 0.23), "GC-IV Valcin+26 metal-poor": (13.81, 0.25, 0.23)}
SHIFTS = (0.0, -0.1)
ZA = np.linspace(0, 2.4, 2401)


class Flat(il.Model):
    def fit(self, th0=None):
        if th0 is None:
            th0 = list(68 * np.sqrt(0.31 * (1 + self.nodes) ** 3 + 0.69)) + [-19.4]
        r = least_squares(self.resid, th0, method="lm", x_scale="jac")
        return r.x, np.linalg.inv(r.jac.T @ r.jac), float(np.sum(r.fun ** 2))


class Curved(il.Model):
    """Parameters: nodes, Omega_k, M_B. H(z) uses th[:n_nodes] (inherited)."""

    def DM(self, th, z):
        hg = self.H(th, self.zg)
        I = np.concatenate([[0], np.cumsum(0.5 * (1 / hg[1:] + 1 / hg[:-1]) * np.diff(self.zg))]) * il.C
        dc = np.interp(z, self.zg, I)
        ok = th[len(self.nodes)]
        y = ok * (th[0] * dc / il.C) ** 2
        s = np.sqrt(np.abs(y))
        with np.errstate(invalid="ignore", divide="ignore"):
            S = np.where(np.abs(y) < 1e-8, 1 + y / 6, np.where(y > 0, np.sinh(s) / s, np.sin(s) / s))
        return dc * S

    def fit(self, th0=None):
        if th0 is None:
            th0 = list(68 * np.sqrt(0.31 * (1 + self.nodes) ** 3 + 0.69)) + [0.0, -19.4]
        r = least_squares(self.resid, th0, method="lm", x_scale="jac")
        return r.x, np.linalg.inv(r.jac.T @ r.jac), float(np.sum(r.fun ** 2))


def a_max(m, th, fx=FX):
    E = m.H(th, ZA) / th[0]
    f = 1 / ((1 + ZA) * E)
    return np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(ZA)) + (2 / 3) / (E[-1] * np.sqrt(1 - fx))


def laplace_sigma(m, th, C, fx=FX):
    """Linear propagation sqrt(g C g), with g = dA/dtheta from central differences (A depends on the nodes only)."""
    g = np.zeros(len(th))
    for i in range(len(m.nodes)):
        h = 1e-4 * abs(th[i])
        tp, tm = th.copy(), th.copy()
        tp[i] += h
        tm[i] -= h
        g[i] = (a_max(m, tp, fx) - a_max(m, tm, fx)) / (2 * h)
    return float(np.sqrt(g @ C @ g))


def main():
    n_mock = int(sys.argv[1]) if len(sys.argv) > 1 else 250
    t0 = time.time()
    rng = np.random.default_rng(20261215)
    mf, mc = Flat(zmin=0.023), Curved(zmin=0.023)
    # ---------- real data
    thf, Cf, chif = mf.fit()
    thc, Cc, chic = mc.fit()
    nn = len(mf.nodes)
    S = np.random.default_rng(1).multivariate_normal(thf, Cf, 4000)  # as age_factor.py
    As = np.array([a_max(mf, s) for s in S])
    real = dict(A_flat=a_max(mf, thf), eA_flat_laplace_lin=laplace_sigma(mf, thf, Cf), A_flat_sampled_mean=As.mean(),
                eA_flat_sampled=As.std(), chi2_flat=chif, A_curved=a_max(mc, thc), eA_curved_laplace_lin=laplace_sigma(mc, thc, Cc),
                Omega_k=thc[nn], eOmega_k=np.sqrt(Cc[nn, nn]), chi2_curved=chic, MB_flat=thf[-1], MB_curved=thc[-1],
                A_flat_fx006=a_max(mf, thf, 0.06), A_curved_fx006=a_max(mc, thc, 0.06))
    print({k: round(v, 5) for k, v in real.items()}, f"({time.time() - t0:.0f}s)", flush=True)

    # ---------- mocks around the flat best fit
    b0, Cb = il.load_bao()
    s0 = mf.sn.copy()
    _, Cs = il.load_sn(0.023)
    Lb, Ls = np.linalg.cholesky(Cb), np.linalg.cholesky(Cs)
    rb_true = b0.v.values - np.linalg.solve(mf.Wb, mf.resid(thf)[:len(b0)])  # BAO model prediction at truth (resid = Wb (v - pred))
    dl = (1 + s0.zHEL.values) * mf.DM(thf, s0.zHD.values)
    m_true = thf[-1] + 5 * np.log10(dl) + 25
    A_true = a_max(mf, thf)
    rows = []
    for k in range(n_mock):
        vb = rb_true + Lb @ rng.standard_normal(len(b0))
        ms = m_true + Ls @ rng.standard_normal(len(s0))
        for m in (mf, mc):
            m.bao = b0.assign(v=vb)
            m.sn = s0.assign(m_b_corr=ms)
        th1, C1, c1 = mf.fit(th0=thf)
        th2, C2, c2 = mc.fit(th0=np.concatenate([thf[:-1], [0.0], thf[-1:]]))
        rows.append(dict(mock=k, A_flat=a_max(mf, th1), sL_flat=laplace_sigma(mf, th1, C1), MB_flat=th1[-1], eMB_flat=np.sqrt(C1[-1, -1]),
                         chi2_flat=c1, A_curved=a_max(mc, th2), sL_curved=laplace_sigma(mc, th2, C2), Ok=th2[nn],
                         eOk=np.sqrt(C2[nn, nn]), MB_curved=th2[-1], chi2_curved=c2))
        if (k + 1) % 25 == 0:
            d = pd.DataFrame(rows)
            print(f"  {k + 1} mocks: sA flat {d.A_flat.std():.4f} (Laplace {d.sL_flat.mean():.4f}), "
                  f"curved {d.A_curved.std():.4f} (Laplace {d.sL_curved.mean():.4f}) ({time.time() - t0:.0f}s)", flush=True)
    M = pd.DataFrame(rows)
    M.to_csv(OUT + "k1_mc_mocks.csv", index=False)
    n = len(M)
    se = lambda x: x.std() / np.sqrt(2 * (n - 1))  # standard error of a Gaussian sd
    Asum = dict(n_mock=n, A_true=A_true,
                sA_MC_flat=M.A_flat.std(), sA_MC_flat_err=se(M.A_flat), sA_laplace_mean_flat=M.sL_flat.mean(),
                bias_A_flat=M.A_flat.mean() - A_true,
                sA_MC_curved=M.A_curved.std(), sA_MC_curved_err=se(M.A_curved), sA_laplace_mean_curved=M.sL_curved.mean(),
                bias_A_curved=M.A_curved.mean() - A_true, sOk_MC=M.Ok.std(), eOk_laplace_mean=M.eOk.mean(),
                sMB_MC_flat=M.MB_flat.std(), eMB_laplace_mean_flat=M.eMB_flat.mean(), **real)
    pd.DataFrame([Asum]).to_csv(OUT + "k1_mc_A.csv", index=False)
    print(pd.Series(Asum).round(5).to_string())

    # ---------- significance table
    variants = {
        "Laplace flat (age_factor.py)": (real["A_flat_sampled_mean"], real["eA_flat_sampled"]),
        "flat, sigma_A from MC": (real["A_flat"], Asum["sA_MC_flat"]),
        "Omega_k free, sigma_A from MC": (real["A_curved"], Asum["sA_MC_curved"]),
    }
    cc = None
    if os.path.exists(OUT + "cc_model_cov.csv"):
        c = pd.read_csv(OUT + "cc_model_cov.csv")
        r = c[(c.covariance == "IMF+SPS +stlib") & (c.method == "model-scaled, iterated")].iloc[0]
        cc = (r.H0, r.eH0)
    sig = []
    for vn, (A, eA) in variants.items():
        for an, (t, st, sy) in AGES.items():
            et = np.hypot(st, sy)
            for sh in SHIFTS:
                tt = t + sh
                H0a = A * GYR / tt
                eH0a = H0a * np.hypot(eA / A, et / tt)
                for ln, (HL, eL) in LADDER.items():
                    row = dict(A_variant=vn, f_x=FX, A=A, sigma_A=eA, ages=an, t_U=tt, t_f_shift=sh, e_tU=et, H0_age=H0a,
                               eH0_age=eH0a, ladder=ln, H0_ladder=HL, nsig_age=(HL - H0a) / np.hypot(eL, eH0a))
                    if cc is not None:
                        w = np.array([1 / eH0a ** 2, 1 / cc[1] ** 2])
                        Hc = (H0a * w[0] + cc[0] * w[1]) / w.sum()
                        row.update(H0_CC_model=cc[0], H0_age_plus_CCmodel_naive=Hc,
                                   nsig_age_plus_CCmodel_naive=(HL - Hc) / np.hypot(eL, 1 / np.sqrt(w.sum())))
                    sig.append(row)
    D = pd.DataFrame(sig)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 40)
    print(D.round(3).to_string(index=False))
    D.to_csv(OUT + "k1_mc_significance.csv", index=False)
    with open(OUT + "k1_mc.json", "w") as f:
        json.dump(dict(A=Asum, nsig_range={vn: [float(D[D.A_variant == vn].nsig_age.min()), float(D[D.A_variant == vn].nsig_age.max())]
                                           for vn in variants},
                       runtime_s=time.time() - t0), f, indent=1, default=float)
    print(f"done in {time.time() - t0:.0f}s")


if __name__ == "__main__":
    main()
