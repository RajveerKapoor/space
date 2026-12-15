"""Sensitivity of A = H0 t0 (and of lens time-delay distances) to the free-form node choice (referee review_u2).

Imports rk-4 inverse_ladder read-only (run with python -I -B so no bytecode is written). Writes only to review_u2.
A_max = int_0^2.4 dz/((1+z)E) + (2/3)/(E(2.4) sqrt(1-f_x)), f_x = 0.10 (as rk-5 k1_mc.py, flat).
Also reports A_max for f_x = 0.15 / 0.20 (members whose physical matter density at z = 2.4 is EDE-like or CMB-LCDM-like
at H0 = 73.5) and the implied omega_m(z=2.4) for H0 = 73.5.
Lens test: D_dt H0 = (1+zd) D_d D_s / D_ds * H0 for (zd, zs) = (0.5, 2.0), (0.3, 1.5) from the free-form fit vs flat LCDM.
"""
import sys, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/space/rk-4/code")
import inverse_ladder as il

GYR = 977.792
ZA = np.linspace(0, 2.4, 2401)


def a_max(m, th, fx=0.10):
    E = m.H(th, ZA) / th[0]
    f = 1 / ((1 + ZA) * E)
    return np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(ZA)) + (2 / 3) / (E[-1] * np.sqrt(1 - fx)), E[-1]


def dc(Hf, z, zg=np.linspace(0, 2.5, 5001)):
    hg = Hf(zg)
    I = np.concatenate([[0], np.cumsum(0.5 * (1 / hg[1:] + 1 / hg[:-1]) * np.diff(zg))])
    return np.interp(z, zg, I)


def ddt_h0(Hf, H0, zd, zs, ok=0.0):
    """(1+zd) D_d D_s / D_ds times H0 (units of c); flat unless ok != 0 (then S_k with Omega_k)."""
    xd, xs = dc(Hf, zd) * H0, dc(Hf, zs) * H0
    if ok == 0:
        Sd, Ss, Sds = xd, xs, xs - xd
    else:
        k = np.sqrt(abs(ok))
        S = (lambda x: np.sinh(k * x) / k) if ok > 0 else (lambda x: np.sin(k * x) / k)
        Sd, Ss = S(xd), S(xs)
        # D_ds (comoving transverse) for curved space: S(xs - xd)
        Sds = S(xs - xd)
    Dd, Ds, Dds = Sd / (1 + zd), Ss / (1 + zs), Sds / (1 + zs)
    return (1 + zd) * Dd * Ds / Dds


rows = []
NODESETS = {
    "rk default (11)": (0, 0.1, 0.25, 0.4, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0, 2.4),
    "sparse (6)": (0, 0.3, 0.7, 1.2, 1.8, 2.4),
    "dense (17)": (0, 0.05, 0.1, 0.175, 0.25, 0.325, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.15, 1.3, 1.6, 2.0, 2.4),
    "low-z dense (13)": (0, 0.03, 0.06, 0.1, 0.25, 0.4, 0.6, 0.8, 1.0, 1.3, 1.6, 2.0, 2.4),
}
lcdm_ref = None
for name, nodes in NODESETS.items():
    for zmin in (0.023, 0.05):
        if name != "rk default (11)" and zmin != 0.023:
            continue
        m = il.Model(nodes=nodes, zmin=zmin)
        th, cov, chi2, dof = m.fit()
        S = np.random.default_rng(1).multivariate_normal(th, cov, 1500)
        As = np.array([a_max(m, s)[0] for s in S])
        A10, E24 = a_max(m, th, 0.10)
        A15, _ = a_max(m, th, 0.15)
        A20, _ = a_max(m, th, 0.20)
        # ladder-equivalent H0: cosmographic (q0=-0.55, j0=1) fit to the model's d_L over the SH0ES Hubble-flow range
        zs_ = m.sn.zHD.values[(m.sn.zHD.values > 0.023) & (m.sn.zHD.values < 0.15)]
        dlm = m.DM(th, zs_) * (1 + zs_)
        q0, j0 = -0.55, 1.0
        cz = il.C * zs_ * (1 + 0.5 * (1 - q0) * zs_ - (1 - q0 - 3 * q0 ** 2 + j0) * zs_ ** 2 / 6)
        Heff = np.exp(np.mean(np.log(cz / dlm)))
        Hf = lambda z, m=m, th=th, Heff=Heff: m.H(th, z) / Heff
        lens = [ddt_h0(Hf, 1.0, zd, zs) for zd, zs in ((0.5, 2.0), (0.3, 1.5))]
        r_eff = Heff / th[0]
        om24 = (1 - 0.10) * E24 ** 2 * 0.735 ** 2 / 3.4 ** 3
        Aeff = A10 * r_eff
        Aeff_s = np.array([a_max(m, s_)[0] * np.exp(np.mean(np.log(cz / (m.DM(s_, zs_) * (1 + zs_))))) / s_[0] for s_ in S[:300]])
        rows.append(dict(nodes=name, zmin=zmin, chi2=chi2, dof=dof, A_max=A10, sA=As.std(), Heff_over_H0node=r_eff,
                         A_eff=Aeff, sA_eff=Aeff_s.std(), t0_735_eff=Aeff * GYR / 73.5, A_fx015=A15, A_fx020=A20, E24=E24,
                         t0_735=A10 * GYR / 73.5, t0_735_fx015=A15 * GYR / 73.5, t0_735_fx020=A20 * GYR / 73.5,
                         omega_m_needed_fx010=om24, Ddt_H0_05_20=lens[0], Ddt_H0_03_15=lens[1]))
        print(rows[-1], flush=True)

# flat LCDM references for the lens distances
for Om in (0.30, 0.315, 0.33):
    Hf = lambda z, Om=Om: np.sqrt(Om * (1 + z) ** 3 + 1 - Om)
    rows.append(dict(nodes=f"flat LCDM Om={Om}", Ddt_H0_05_20=ddt_h0(Hf, 1.0, 0.5, 2.0), Ddt_H0_03_15=ddt_h0(Hf, 1.0, 0.3, 1.5)))
# curvature effect at fixed E(z) (LCDM Om=0.315 shape)
Hf = lambda z: np.sqrt(0.315 * (1 + z) ** 3 + 1 - 0.315)
for ok in (-0.1, 0.1):
    rows.append(dict(nodes=f"Om=0.315 E(z) with Omega_k={ok} in S_k", Ddt_H0_05_20=ddt_h0(Hf, 1.0, 0.5, 2.0, ok),
                     Ddt_H0_03_15=ddt_h0(Hf, 1.0, 0.3, 1.5, ok)))
D = pd.DataFrame(rows)
pd.set_option("display.width", 250)
print(D.round(4).to_string(index=False))
D.to_csv("/home/user/space/rk-5/results/review_u2/a_nodes.csv", index=False)
