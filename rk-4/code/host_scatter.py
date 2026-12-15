"""Is the host-to-host scatter of the SH0ES ladder fully described by its covariance matrix?

(1) Hausman-type influence of each SN host:  for an efficient GLS estimator, deleting host j changes
    q46 = 5 log H0 by d_j with Var(d_j) = Var(q46 | no j) - Var(q46 | all)  under the model.  z_j = d_j / sqrt(Var).
(2) Variance component:  add a common random offset ~N(0, s^2) to all calibrator-SN rows of a host
    (a Cepheid-vs-SN mismatch per host, whatever its origin: crowding, metallicity, dust, SN-host physics).
    Covariance V = C + s^2 U U^T, U = host indicator of the 77 SN rows.  Fit s by REML (Woodbury, exact).
    Mocks drawn from C alone give the null distribution of the statistics.
"""
import sys
import numpy as np, pandas as pd
from shoes import ShoesSystem

S = ShoesSystem()
L = np.delete(S.L, 44, axis=1)          # column 44 is unused
I46 = 45                                 # index of 5logH0 after deleting column 44
P = S.Ci
NP = L.shape[1]
sn_rows = np.arange(3130, 3207)
U = np.zeros((len(S.y), 37))
for r in sn_rows:
    U[r, np.flatnonzero(S.L[r, :37] != 0)[0]] = 1.0
hostmap = pd.read_csv("/home/user/space/rk-4/data/shoes/host_index_map.csv").set_index("idx")
_, logdetC = np.linalg.slogdet(S.C)
PU = P @ U
UPU = U.T @ PU
PL = P @ L
ULP = U.T @ PL       # 37 x NP
H0m = L.T @ PL


def gls_V(y, s2):
    """GLS with V = C + s2 U U^T via Woodbury. Returns q, cov(q), REML loglike."""
    Py = P @ y
    if s2 > 0:
        K = np.linalg.inv(np.eye(37) / s2 + UPU)
        H = H0m - ULP.T @ K @ ULP
        bvec = L.T @ Py - ULP.T @ K @ (U.T @ Py)
        logdetV = logdetC + np.linalg.slogdet(np.eye(37) + s2 * UPU)[1]
        Vinv_r = lambda r: P @ r - PU @ (K @ (PU.T @ r))
    else:
        H, bvec, logdetV = H0m, L.T @ Py, logdetC
        Vinv_r = lambda r: P @ r
    Hi = np.linalg.inv(H)
    q = Hi @ bvec
    r = y - L @ q
    chi2 = float(r @ Vinv_r(r))
    reml = -0.5 * (logdetV + np.linalg.slogdet(H)[1] + chi2)
    return q, Hi, reml, chi2


def fit_s(y, grid=np.concatenate([[0], np.linspace(0.005, 0.25, 50)])):
    ll = np.array([gls_V(y, s ** 2)[2] for s in grid])
    i = int(np.argmax(ll))
    return grid[i], ll - ll.max(), grid


def host_influence(y):
    """z_j for each host deletion (exact, via fast deletion with the host's mu parameter dropped)."""
    Py = P @ y
    b = L.T @ Py
    Hi = np.linalg.inv(H0m)
    q = Hi @ b
    out = []
    for j in range(37):
        rows = np.flatnonzero(S.L[:, j] != 0)
        keep = np.setdiff1d(np.arange(NP), [j])
        A = PL[rows]
        X = np.linalg.solve(P[np.ix_(rows, rows)], np.column_stack([A, Py[rows]]))
        He = (H0m - A.T @ X[:, :NP])[np.ix_(keep, keep)]
        be = (b - A.T @ X[:, NP])[keep]
        Hie = np.linalg.inv(He)
        qe = Hie @ be
        i = int(np.flatnonzero(keep == I46)[0])
        d = qe[i] - q[I46]
        v = Hie[i, i] - Hi[I46, I46]
        out.append((d, v))
    d, v = np.array(out).T
    return d, v, d / np.sqrt(v)


if __name__ == "__main__":
    y = S.y
    d, v, z = host_influence(y)
    h0 = 10 ** (gls_V(y, 0)[0][I46] / 5)
    df = pd.DataFrame(dict(idx=range(37), host=hostmap.host.values, sne=hostmap.sne.values,
                           dH0=h0 * np.log(10) / 5 * d, sd_dH0=h0 * np.log(10) / 5 * np.sqrt(v), z=z))
    df.to_csv("/home/user/space/rk-4/results/host_influence.csv", index=False)
    print(df.sort_values("z").round(3).to_string())
    print("sum z^2 = %.1f (37 hosts); max|z| = %.2f" % (np.sum(z ** 2), np.max(np.abs(z))))

    s_hat, dll, grid = fit_s(y)
    print("REML s_host = %.3f mag; Delta lnL(s=0) = %.2f" % (s_hat, dll[0]))
    prof = pd.DataFrame(dict(s=grid, dlnL=dll))
    rows = []
    for s in [0, 0.03, 0.05, 0.07, 0.1, s_hat]:
        q, Hi, ll, chi2 = gls_V(y, s ** 2)
        H = 10 ** (q[I46] / 5); e = H * np.log(10) / 5 * np.sqrt(Hi[I46, I46])
        rows.append(dict(s=s, H0=H, eH0=e, bW_offset=q[41], chi2=chi2, tension_planck=(H - 67.4) / np.hypot(e, 0.5)))
        print("s=%.3f  H0=%.3f +- %.3f  chi2=%.1f  tension=%.2f" % (s, H, e, chi2, rows[-1]["tension_planck"]))
    pd.DataFrame(rows).to_csv("/home/user/space/rk-4/results/host_scatter_fits.csv", index=False)
    prof.to_csv("/home/user/space/rk-4/results/host_scatter_profile.csv", index=False)

    n = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    if n:
        rng = np.random.default_rng(7)
        q0 = gls_V(y, 0)[0]
        Lc = np.linalg.cholesky(S.C)
        res = []
        for k in range(n):
            ym = L @ q0 + Lc @ rng.standard_normal(len(y))
            _, _, zm = host_influence(ym)
            sm, dm, _ = fit_s(ym)
            res.append(dict(sumz2=np.sum(zm ** 2), maxabsz=np.max(np.abs(zm)), minz=zm.min(), s_hat=sm, dlnL0=dm[0]))
            print(k, np.round(list(res[-1].values()), 3), flush=True)
        R = pd.DataFrame(res)
        R.to_csv("/home/user/space/rk-4/results/host_scatter_mocks.csv", index=False)
        print("mock sum z^2: median %.1f, 95%% %.1f; p(>=real)=%.3f" % (R.sumz2.median(), R.sumz2.quantile(.95), np.mean(R.sumz2 >= np.sum(z ** 2))))
        print("mock min z: 5%% %.2f; p(<=real)=%.3f" % (R.minz.quantile(.05), np.mean(R.minz <= z.min())))
        print("mock s_hat: median %.3f, 95%% %.3f; p(>=real)=%.3f" % (R.s_hat.median(), R.s_hat.quantile(.95), np.mean(R.s_hat >= s_hat)))
