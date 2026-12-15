"""Dimensionless age factor A = H0 t0 from data, with no dark-energy model.

Free-form (piecewise-linear) H(z) fitted to DESI DR2 BAO + Pantheon+ (rk-4 inverse_ladder.Model; flat FLRW,
distance duality). A = A_low + A_tail:
  A_low  = int_0^2.4 dz / ((1+z) E(z)), E = H/H0 from the fitted nodes (r_d-independent: H -> lam H leaves E fixed);
  A_tail = int_2.4^inf dz / ((1+z) E(z)). Upper bound: any component with w >= 0 dilutes at least as fast as matter
           going forward, so E^2(z) >= E^2(2.4) (1 - f_x) ((1+z)/3.4)^3, with f_x the fraction at z = 2.4 of
           components with w < 0. Hence A_tail <= (2/3) / (E(2.4) sqrt(1 - f_x)). We use f_x <= 0.10 (LCDM: 0.06).
           Lower bound (adds radiation, LCDM-like): computed for reference.
Then t0 = A / H0, and any explanation in which the TRUE H0 is h_true has t0 <= A_max / H0.
"""
import sys
import numpy as np
sys.path.insert(0, "/home/user/space/rk-4/code")
from inverse_ladder import Model

GYR = 977.792  # 1/(km/s/Mpc) in Gyr


def a_low(m, th, zmax=2.4):
    z = np.linspace(0, zmax, 4001)
    E = m.H(th, z) / m.H(th, np.array([0.0]))[0]
    f = 1 / ((1 + z) * E)
    return np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(z)), m.H(th, np.array([zmax]))[0] / m.H(th, np.array([0.0]))[0]


def main():
    out = []
    for zmin in (0.023, 0.01):
        m = Model(zmin=zmin)
        th, cov, chi2, dof = m.fit()
        A0, E24 = a_low(m, th)
        # propagate by sampling the Gaussian approximation of the node posterior
        rng = np.random.default_rng(1)
        S = rng.multivariate_normal(th, cov, 4000)
        vals = np.array([a_low(m, s) for s in S])
        Al, Ee = vals[:, 0], vals[:, 1]
        tail_max = (2 / 3) / (Ee * np.sqrt(1 - 0.10))
        tail_lcdm = (2 / 3) / (Ee * np.sqrt(1 - 0.06))
        Amax = Al + tail_max
        Alc = Al + tail_lcdm
        print(f"zmin={zmin}: A_low = {Al.mean():.4f} +- {Al.std():.4f}, E(2.4) = {Ee.mean():.3f} +- {Ee.std():.3f}")
        print(f"   A (LCDM-like tail) = {Alc.mean():.4f} +- {Alc.std():.4f};  A_max (f_x<=0.10) = {Amax.mean():.4f} +- {Amax.std():.4f}")
        for H0 in (67.4, 68.4, 70.0, 72.0, 73.0, 73.5):
            t = Amax * GYR / H0
            print(f"   H0={H0}: t0 <= {t.mean():.2f} +- {t.std():.2f} Gyr  (LCDM-like tail {np.mean(Alc*GYR/H0):.2f})")
        out.append(dict(zmin=zmin, A_low=Al.mean(), eA_low=Al.std(), E24=Ee.mean(), A_lcdm=Alc.mean(), eA=Alc.std(),
                        A_max=Amax.mean(), eA_max=Amax.std()))
    import pandas as pd
    pd.DataFrame(out).to_csv("/home/user/space/rk-5/results/age_factor.csv", index=False)


if __name__ == "__main__":
    main()
