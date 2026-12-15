"""Robust ladder: Student-t host offsets for the calibrator SNe (no host removed by hand).

Each host h has an offset delta_h on its SN rows, delta_h ~ t_nu(0, s).  As a Gaussian scale mixture,
delta_h | w_h ~ N(0, s^2 / w_h), w_h ~ Gamma(nu/2, nu/2).  EM: with V = C + U diag(s^2/w) U^T, refit GLS,
compute the BLUP and posterior variance of delta, update w_h = (nu+1) / (nu + (dhat^2 + var)/s^2).
Hosts whose SN disagrees with their Cepheids get w_h << 1 and are down-weighted automatically.
"""
import numpy as np, pandas as pd
from host_scatter import S, L, P, U, I46, hostmap


def fit(s, nu, iters=200):
    w = np.ones(37)
    for _ in range(iters):
        D = s ** 2 / w
        V = S.C + (U * D) @ U.T
        Vi = np.linalg.inv(V)
        H = L.T @ Vi @ L; Hi = np.linalg.inv(H)
        q = Hi @ (L.T @ Vi @ S.y)
        r = S.y - L @ q
        UVi = U.T @ Vi
        dhat = D * (UVi @ r)
        var = D - D * np.einsum("ij,ji->i", UVi, U) * D
        wn = (nu + 1) / (nu + (dhat ** 2 + var) / s ** 2)
        if np.max(np.abs(wn - w)) < 1e-6:
            break
        w = wn
    h = 10 ** (q[I46] / 5)
    return h, h * np.log(10) / 5 * np.sqrt(Hi[I46, I46]), w, dhat


if __name__ == "__main__":
    rows = []
    for s in [0.05, 0.075, 0.10]:
        for nu in [1, 2, 4, 8]:
            h, e, w, d = fit(s, nu)
            i = int(np.argmin(w))
            rows.append(dict(s=s, nu=nu, H0=h, eH0=e, tension_planck=(h - 67.4) / np.hypot(e, 0.5),
                             min_w_host=hostmap.host[i], min_w=w[i], w_N5584=w[26], second_min_w=np.sort(w)[1]))
            print("s=%.3f nu=%d  H0=%.3f +- %.3f  w(N5584)=%.3f  lowest-w host %s  2nd-lowest w %.3f"
                  % (s, nu, h, e, w[26], hostmap.host[i], np.sort(w)[1]), flush=True)
    pd.DataFrame(rows).to_csv("/home/user/space/rk-4/results/host_robust_t.csv", index=False)
