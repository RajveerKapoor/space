"""Null distribution for adversarial host deletion: mocks drawn from the SH0ES GLS model itself.

y_mock = L q_hat + chol(C) z.  For each mock, run the same greedy host deletion and record the H0 drop
after k deletions (k = 1..15).  If the real data's drop curve sits inside the mock band, no subset of hosts
drives H0 beyond what Gaussian noise in a homogeneous ladder would produce.
"""
import sys
import numpy as np, pandas as pd
import robustness as R

S = R.S
q_hat, Ai, _ = S.solve()
Lc = np.linalg.cholesky(S.C)
hosts = {k: u for k, u in R.units().items() if u["kind"] == "host"}
K = 15


def greedy_drop(y):
    Py = R.P @ y
    b = S.L.T @ Py
    def sol(rows, drop):
        keep = np.setdiff1d(np.arange(R.NP), np.array(drop, int))
        if len(rows):
            rows = np.asarray(rows, int); Pss = R.P[np.ix_(rows, rows)]; A = R.PL[rows]
            X = np.linalg.solve(Pss, np.column_stack([A, Py[rows]]))
            He = R.H - A.T @ X[:, :R.NP]; be = b - A.T @ X[:, R.NP]
        else:
            He, be = R.H, b
        q = np.linalg.solve(He[np.ix_(keep, keep)], be[keep])
        return 10 ** (q[int(np.flatnonzero(keep == 46)[0])] / 5)
    h0 = sol([], [])
    rows, drop, avail, path = [], [], dict(hosts), [h0]
    for k in range(K):
        best = min(avail, key=lambda key: sol(np.concatenate([rows, avail[key]["rows"]]), drop + avail[key]["drop"]))
        rows = list(np.concatenate([rows, avail[best]["rows"]]).astype(int)); drop += avail[best]["drop"]; del avail[best]
        path.append(sol(rows, drop))
    return np.array(path)


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    rng = np.random.default_rng(seed)
    real = greedy_drop(S.y)
    out = [dict(kind="real", **{f"k{k}": real[0] - real[k] for k in range(K + 1)})]
    for i in range(n):
        y = S.L @ q_hat + Lc @ rng.standard_normal(len(S.y))
        p = greedy_drop(y)
        out.append(dict(kind="mock", **{f"k{k}": p[0] - p[k] for k in range(K + 1)}))
        print(i, np.round(p[0] - p[[1, 3, 5, 7, 10, 15]], 2), flush=True)
    pd.DataFrame(out).to_csv(f"/home/user/space/rk-4/results/host_deletion_mocks_s{seed}.csv", index=False)
