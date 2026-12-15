"""K1: age-ladder squeeze, a candidate class-(c) statement (pre-registered in rk-5/PLAN.md).

Class C_E is every explanation where the true global H0 equals the ladder value and z <= 2.4 is flat FLRW obeying
CDDR, so DESI BAO and SNe measure the true E(z). It needs rho >= 0 at z > 2.4, with at most a fraction f_x in w < 0
components at z = 2.4. Then t_U = A/H0, where A = int_0^inf dz / ((1+z)E) is fixed by data up to the tail bound.

Clocks blind to pre-recombination physics:
  (i)  stellar ages:        H0_age = A / t_U;
  (ii) cosmic chronometers: H0_CC  = GLS fit of H_CC(z_i) = H0 * E(z_i) with E from the same free-form fit.
Both are compared with the ladder (SH0ES R22 73.04 +- 1.04; H0DN 73.50 +- 0.81).
"""
import sys
import numpy as np, pandas as pd

sys.path.insert(0, "/home/user/space/rk-4/code")
from inverse_ladder import Model

GYR = 977.792
rng = np.random.default_rng(7)

LADDER = {"SH0ES R22": (73.04, 1.04), "H0DN 2025": (73.50, 0.81)}
# t_U = age of the Universe (formation delay included as each paper adopts it); (mean, stat, sys)
AGES = {
    "GC-III Valcin+25 (t_f incl.)": (13.57, 0.15, 0.23),
    "GC-IV Valcin+26 metal-poor": (13.81, 0.25, 0.23),
    "Field SGB Banik+26 (A*+0.2)": (14.00, 0.18, 0.40),
    "MSTO/SGB Tomasetti+25": (13.80, 1.00, 1.30),
}


def cc_data(slib=False):
    d = "/home/user/space/rk-5/data/cc/"
    z, H, e = np.genfromtxt(d + "HzTable_MM_BC03.dat", comments="#", usecols=(0, 1, 2), unpack=True, delimiter=",")
    zm, imf, sl, sps, spsooo = np.genfromtxt(d + "data_MM20.dat", comments="#", unpack=True)
    C = np.diag(e ** 2)
    terms = [imf, spsooo] + ([sl] if slib else [])
    for t in terms:
        f = np.interp(z, zm, t) / 100 * H
        C = C + np.outer(f, f)
    return z, H, C


def node_samples(n=6000, zmin=0.023):
    m = Model(zmin=zmin)
    th, cov, chi2, dof = m.fit()
    return m, th, rng.multivariate_normal(th, cov, n)


def E_of(m, s, z):
    return m.H(s, np.atleast_1d(z)) / m.H(s, np.array([0.0]))[0]


def A_parts(m, s, zmax=2.4):
    z = np.linspace(0, zmax, 2401)
    f = 1 / ((1 + z) * E_of(m, s, z))
    return np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(z)), E_of(m, s, zmax)[0]


def main():
    m, th, S = node_samples()
    AL = np.array([A_parts(m, s) for s in S])
    Alow, E24 = AL[:, 0], AL[:, 1]
    res = {}
    print(f"A_low = {Alow.mean():.4f} +- {Alow.std():.4f};  E(2.4) = {E24.mean():.3f} +- {E24.std():.3f}")
    for fx in (0.0, 0.06, 0.10, 0.20, 0.30):
        A = Alow + (2 / 3) / (E24 * np.sqrt(1 - fx))
        res[fx] = (A.mean(), A.std())
        print(f"  f_x <= {fx:.2f}:  A_max = {A.mean():.4f} +- {A.std():.4f}")

    # cosmic chronometers with E(z) from the same fit
    out = {}
    for slib in (False, True):
        z, H, C = cc_data(slib)
        Ci = np.linalg.inv(C)
        h0s, v = [], []
        for s in S[:3000]:
            E = E_of(m, s, z)
            F = E @ Ci @ E
            h0s.append((E @ Ci @ H) / F)
            v.append(1 / F)
        h0s, v = np.array(h0s), np.array(v)
        out[slib] = (h0s.mean(), np.sqrt(v.mean() + h0s.var()))
        print(f"H0_CC (E from DESI+PP, cov IMF+SPS{'+stlib' if slib else ''}) = {out[slib][0]:.2f} +- {out[slib][1]:.2f}")
    H0cc, eH0cc = out[True]  # conservative: with stellar-library term

    rows = []
    for fx in (0.06, 0.10, 0.30):
        A, eA = res[fx]
        for an, (t, st, sy) in AGES.items():
            et = np.hypot(st, sy)
            for tf_shift in (0.0, -0.1):  # -0.1: shorter formation delay (0.1 Gyr) -> lower t_U bound
                tt = t + tf_shift
                H0a = A * GYR / tt
                eH0a = H0a * np.hypot(eA / A, et / tt)
                comb_w = np.array([1 / eH0a ** 2, 1 / eH0cc ** 2])
                H0c = (H0a * comb_w[0] + H0cc * comb_w[1]) / comb_w.sum()
                eH0c = 1 / np.sqrt(comb_w.sum())
                for ln, (HL, eL) in LADDER.items():
                    n_age = (HL - H0a) / np.hypot(eL, eH0a)
                    n_comb = (HL - H0c) / np.hypot(eL, eH0c)
                    window = (HL - 2 * eL) <= (H0a + 2 * eH0a)
                    rows.append(dict(f_x=fx, ages=an, t_f_shift=tf_shift, t_U=tt, e_tU=et, A=A, H0_age=H0a, eH0_age=eH0a,
                                     ladder=ln, nsig_age=n_age, window_2sig_open=window, H0_age_plus_CC=H0c,
                                     eH0_age_plus_CC=eH0c, nsig_age_plus_CC=n_comb, t0_at_ladder=A * GYR / HL,
                                     et0_at_ladder=A * GYR / HL * np.hypot(eA / A, eL / HL)))
    df = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    cols = ["f_x", "ages", "t_f_shift", "t_U", "e_tU", "H0_age", "eH0_age", "ladder", "nsig_age", "window_2sig_open",
            "H0_age_plus_CC", "eH0_age_plus_CC", "nsig_age_plus_CC", "t0_at_ladder"]
    print(df[cols].round(3).to_string(index=False))
    df.to_csv("/home/user/space/rk-5/results/age_squeeze.csv", index=False)
    pd.DataFrame([dict(H0_CC=out[False][0], eH0_CC=out[False][1], H0_CC_stlib=out[True][0], eH0_CC_stlib=out[True][1])]
                 ).to_csv("/home/user/space/rk-5/results/cc_H0.csv", index=False)


if __name__ == "__main__":
    main()
