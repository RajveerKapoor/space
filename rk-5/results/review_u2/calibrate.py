"""Monte Carlo calibration of the U2 tension statistic (referee review_u2).

Null: true H0 = 73.50 (the distance network is right), every ruler unbiased with its quoted error, the oldest objects
formed at t = 0 (lag 0, the worst case for the null, i.e. the case that makes old clocks most likely), A drawn with its
error. Statistic as in abs_scale_combined.tension: T = sqrt(min_H[chi2_abs + ((H - H0DN_obs)/0.81)^2] - min_H chi2_abs).
Also: distribution of chi2_min of the absolute-only fit under a common-H0 truth (is chi2 = 1.65 for 9 inputs odd?).
Usage: python -I -B calibrate.py
"""
import numpy as np
from scipy.stats import norm

rng = np.random.default_rng(7)
K, A, sA = 977.792, 0.95258, 0.01065
H = np.linspace(60, 85, 1251)
rul = np.array([[71.6, 4.0], [70.2, 1.8], [71.7, 8.5], [67.3, 17.3], [67.2, 3.4], [68.21, 3.93]])
clk = np.array([[13.74, 0.372], [12.93, 0.54], [13.0, 1.1]])
N = 20000


def stats(h_true, n=N, lag=0.0):
    Tst = np.empty(n); cmin = np.empty(n); Hb = np.empty(n)
    for s in range(0, n, 2000):
        m = min(2000, n - s)
        r_obs = h_true + rng.standard_normal((m, len(rul))) * rul[:, 1]
        a_obs = A + sA * rng.standard_normal(m)                     # measured A (true A = A)
        t_true = A * K / h_true
        c_obs = (t_true - lag) + rng.standard_normal((m, len(clk))) * clk[:, 1]
        dn_obs = 73.5 + 0.81 * rng.standard_normal(m)
        chi = (((r_obs[:, :, None] - H[None, None, :]) / rul[None, :, 1, None]) ** 2).sum(1)
        t0 = a_obs[:, None] * K / H[None, :]
        st0 = t0 * sA / a_obs[:, None]
        for j in range(len(clk)):
            z = (c_obs[:, j, None] - t0) / np.hypot(clk[j, 1], st0)
            chi += np.maximum(z, 0) ** 2
        tot = chi + ((H[None, :] - dn_obs[:, None]) / 0.81) ** 2
        Tst[s:s + m] = np.sqrt(np.maximum(tot.min(1) - chi.min(1), 0))
        cmin[s:s + m] = chi.min(1)
        Hb[s:s + m] = H[chi.argmin(1)]
    return Tst, cmin, Hb


if __name__ == "__main__":
    T, c, hb = stats(73.5)
    for t in (2.0, 2.5, 3.0, 3.14):
        p = (T >= t).mean()
        print(f"null H0=73.5, lag 0: P(T >= {t}) = {p:.4f}  -> Gaussian-equivalent {norm.isf(p / 2):.2f} sigma (two-sided); nominal two-sided p = {2*norm.sf(t):.4f}")
    print(f"null: mean H0_hat = {hb.mean():.2f}, sd = {hb.std():.2f} (bias of the absolute-only estimator if H0 = 73.5)")
    T2, c2, hb2 = stats(69.1)
    print(f"truth 69.1: chi2_min of absolute-only fit: mean {c2.mean():.2f}, median {np.median(c2):.2f}; P(chi2 <= 1.65) = {(c2 <= 1.65).mean():.3f}")
    print(f"truth 69.1: mean H0_hat = {hb2.mean():.2f}, sd = {hb2.std():.2f}")
    T3, c3, hb3 = stats(69.1, lag=0.5)
    print(f"truth 69.1, lag 0.5 Gyr: chi2_min mean {c3.mean():.2f}; P(chi2 <= 1.65) = {(c3 <= 1.65).mean():.3f}")
