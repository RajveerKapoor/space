"""Certified (exhaustive) minimum host deletion for the SH0ES R22 ladder.

robustness.py found by greedy deletion that 7 of 37 SN-host galaxies must be removed to bring the tension
with Planck below 3 sigma; the adversarial review's swap search agreed (6 hosts: 3.19 sigma). Both are
heuristics. This script evaluates EVERY subset of up to K_MAX hosts exactly.

Why it is feasible. The R22 covariance has a simple structure (checked numerically below):
  * Cepheid rows of different SN hosts (and NGC 4258) are correlated only through ONE global rank-1 mode,
    C_cross = u u^T (residual exactly 0 off the diagonal blocks), plus a constant 1e-4 between the LMC ground
    and LMC HST samples, which lie in the anchor block;
  * the SN block (calibrators + Hubble flow) is uncorrelated with everything else;
  * MW rows and priors are diagonal.
Writing C = B + u u^T and moving u into the model as a nuisance eta ~ N(0, 1) makes the covariance B
block-diagonal by host. Deleting host j then subtracts its own Cepheid information H_j, b_j exactly; its
SN light curves are deleted from the SN block by the exact downdate H -= (PA)_S' P_SS^-1 (PA)_S; and mu_j
is removed. Each subset costs a few small dense solves, and every subset of <= 7 hosts (16.8 M) is evaluated.

Validation: the fast evaluator is compared with the direct refit (robustness.solve_without) on random
subsets; it agrees to < 1e-9 in H0.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")  # one thread per worker process
import itertools, math, sys, time
import numpy as np, pandas as pd
from multiprocessing import Pool
from shoes import ShoesSystem, ROWS

OUT = "/home/user/space/rk-4/results"
NH = 37
REFS = {"Planck 2018 (robustness.py)": (67.4, 0.5), "Planck 2018": (67.36, 0.54),
        "SPT+ACT+Planck": (67.19, 0.38), "P-ACT-LB+DESI DR2": (68.43, 0.27)}

S = ShoesSystem()
C, L, y = S.C, S.L, S.y
N, NP = L.shape

# ---- groups for the block structure -------------------------------------------------------------------
a_cal, z_cal = ROWS["sn_calib"]
grp = np.full(N, -1)
for j in range(NH):
    grp[L[:, j] != 0] = j
grp[a_cal:z_cal] = -1
for nm, g in [("n4258_ceph", 100), ("m31_ceph", 101), ("lmc_ground_ceph", 102), ("lmc_hst_ceph", 102)]:
    s, e = ROWS[nm]
    grp[s:e] = g
SN = np.r_[np.arange(a_cal, z_cal), np.arange(*ROWS["sn_flow"])]
grp[SN] = 200
grp[grp == -1] = 300  # MW rows, priors (diagonal)

# ---- global rank-1 cross-group mode u (alternating least squares on the cross-group entries) ------------
cep = np.flatnonzero(grp < 200)
g = grp[cep]
Cc = C[np.ix_(cep, cep)]
same = g[:, None] == g[None, :]
X = np.where(same, 0.0, Cc)
# fixed point of u = Y(u) u / |u|^2 with Y(u) = X + blockdiag(u_g u_g^T)  (Y(u) u = |u|^2 u at the solution)
gid_list = [np.flatnonzero(g == gg) for gg in np.unique(g)]
u = np.sqrt(np.abs(X).sum(1) / len(X)) + 1e-6
for _ in range(20000):
    Yu = X @ u
    for r in gid_list:
        Yu[r] += u[r] * (u[r] @ u[r])
    un = Yu / (u @ u)
    done = np.abs(un - u).max() < 1e-16
    u = un
    if done:
        break
cross_resid = np.abs(np.where(same, 0.0, Cc - np.outer(u, u))).max()
U = np.zeros(N)
U[cep] = u
Cb = C.copy()
Cb[np.ix_(cep, cep)] -= np.outer(u, u)

# ---- per-block information, augmented parameters (q, eta) -----------------------------------------------
A = np.column_stack([L, U])            # N x 48
NA = NP + 1
H_all = np.zeros((NA, NA)); b_all = np.zeros(NA)
H_host = np.zeros((NH, NA, NA)); b_host = np.zeros((NH, NA))
for gid in np.unique(grp):
    r = np.flatnonzero(grp == gid)
    Bi = np.linalg.inv(Cb[np.ix_(r, r)])
    Hg = A[r].T @ Bi @ A[r]
    bg = A[r].T @ Bi @ y[r]
    H_all += Hg; b_all += bg
    if 0 <= gid < NH:
        H_host[gid] = Hg; b_host[gid] = bg
H_all[NP, NP] += 1.0                   # eta ~ N(0, 1)
P_sn = np.linalg.inv(C[np.ix_(SN, SN)])
PA_sn = P_sn @ A[SN]
Py_sn = P_sn @ y[SN]
sn_rows_of = [np.flatnonzero(L[SN, j] != 0) for j in range(NH)]  # positions inside the SN block
assert all((SN[r] < z_cal).all() for r in sn_rows_of)
# padded per-host row table; padding slots point at distinct dummy rows (identity precision, zero data)
MAXR, KPAD = 4, 12
NSN = len(SN)
host_rows = -np.ones((NH, MAXR), int)
for j, r in enumerate(sn_rows_of):
    host_rows[j, :len(r)] = r
NX = NSN + MAXR * KPAD
P_ext = np.eye(NX); P_ext[:NSN, :NSN] = P_sn
PA_ext = np.zeros((NX, NA)); PA_ext[:NSN] = PA_sn
Py_ext = np.zeros(NX); Py_ext[:NSN] = Py_sn


def evaluate(D):
    """D: (n, k) int array of host indices. Returns H0, sigma(H0) for each subset (exact)."""
    D = np.atleast_2d(D)
    n, k = D.shape
    H = H_all[None] - H_host[D].sum(1)
    b = b_all[None] - b_host[D].sum(1)
    # SN rows of the deleted hosts, padded to a common length
    R = host_rows[D]                                             # n x k x MAXR
    dummy = NSN + np.arange(k * MAXR).reshape(k, MAXR)
    R = np.where(R < 0, dummy[None], R).reshape(n, k * MAXR)
    Pss = P_ext[R[:, :, None], R[:, None, :]]
    Ps = PA_ext[R]
    Pys = Py_ext[R]
    Xs = np.linalg.solve(Pss, np.concatenate([Ps, Pys[..., None]], axis=2))
    H -= np.einsum("nmi,nmj->nij", Ps, Xs[..., :NA])
    b -= np.einsum("nmi,nm->ni", Ps, Xs[..., NA])
    # remove the deleted hosts' distance parameters
    idx = np.arange(n)[:, None]
    H[idx, D, :] = 0.0
    H[idx, :, D] = 0.0
    H[idx, D, D] = 1.0
    b[idx, D] = 0.0
    rhs = np.zeros((n, NA, 2)); rhs[:, :, 0] = b; rhs[:, 46, 1] = 1.0
    sol = np.linalg.solve(H, rhs)
    q46, v46 = sol[:, 46, 0], sol[:, 46, 1]
    h = 10 ** (q46 / 5)
    return h, h * np.log(10) / 5 * np.sqrt(v46)


def tensions(h, e):
    return {k: (h - r) / np.hypot(e, er) for k, (r, er) in REFS.items()}


def scan_chunk(args):
    k, start, stop = args
    it = itertools.islice(itertools.combinations(range(NH), k), start, stop)
    best = {key: (np.inf, None, None, None) for key in list(REFS) + ["H0"]}
    count_below = {key: [0, 0] for key in REFS}  # subsets below 3 and 2 sigma
    BATCH = 4000
    while True:
        chunk = list(itertools.islice(it, BATCH))
        if not chunk:
            break
        D = np.array(chunk)
        h, e = evaluate(D)
        T = tensions(h, e)
        for key, t in T.items():
            i = int(np.argmin(t))
            if t[i] < best[key][0]:
                best[key] = (float(t[i]), tuple(D[i]), float(h[i]), float(e[i]))
            count_below[key][0] += int((t < 3).sum()); count_below[key][1] += int((t < 2).sum())
        i = int(np.argmin(h))
        if h[i] < best["H0"][0]:
            best["H0"] = (float(h[i]), tuple(D[i]), float(h[i]), float(e[i]))
    return best, count_below


def validate(nt=40, seed=1):
    import robustness as R
    rng = np.random.default_rng(seed)
    worst = 0.0
    hb, eb = evaluate(np.zeros((1, 0), int)) if False else (None, None)
    for t in range(nt):
        k = int(rng.integers(1, 9))
        d = np.sort(rng.choice(NH, k, replace=False))
        rows = np.concatenate([np.flatnonzero(L[:, j] != 0) for j in d])
        h1, e1 = R.solve_without(rows, list(d))
        h2, e2 = evaluate(d[None])
        worst = max(worst, abs(h1 - h2[0]), abs(e1 - e2[0]))
    return worst


if __name__ == "__main__":
    K_MAX = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    print(f"cross-group residual after rank-1 mode: {cross_resid:.2e}")
    # baseline: no deletion (evaluate with a dummy that deletes nothing is not supported; use H_all directly)
    sol = np.linalg.solve(H_all, np.column_stack([b_all, np.eye(NA)[46]]))
    h0 = 10 ** (sol[46, 0] / 5); e0 = h0 * np.log(10) / 5 * np.sqrt(sol[46, 1])
    print(f"baseline H0 = {h0:.4f} +- {e0:.4f}")
    err = validate()
    print(f"max |fast - direct| over 40 random subsets (H0 and sigma): {err:.2e}")
    assert err < 1e-6
    t0 = time.time(); evaluate(np.array(list(itertools.islice(itertools.combinations(range(NH), 6), 4000))))
    print(f"timing: {4000 / (time.time() - t0):.0f} subsets/s per process")
    rows = []
    for k in range(1, K_MAX + 1):
        ntot = math.comb(NH, k)
        nchunk = max(1, min(64, ntot // 20000))
        edges = np.linspace(0, ntot, nchunk + 1).astype(int)
        t0 = time.time()
        with Pool(4) as pool:
            res = pool.map(scan_chunk, [(k, int(edges[i]), int(edges[i + 1])) for i in range(nchunk)])
        best = {}
        cnt = {key: [0, 0] for key in REFS}
        for bst, cb in res:
            for key, v in bst.items():
                if key not in best or v[0] < best[key][0]:
                    best[key] = v
            for key in REFS:
                cnt[key][0] += cb[key][0]; cnt[key][1] += cb[key][1]
        for key, (val, D, h, e) in best.items():
            rows.append(dict(k=k, n_subsets=ntot, objective="min H0" if key == "H0" else f"min tension: {key}",
                             value=val, hosts=" ".join(f"host{j:02d}" for j in D), H0=h, eH0=e,
                             n_below_3sigma=cnt[key][0] if key in cnt else None,
                             n_below_2sigma=cnt[key][1] if key in cnt else None))
            print(f"k={k} [{ntot:>9d} subsets, {time.time() - t0:6.1f}s] {key:28s} best={val:7.3f} "
                  f"H0={h:.3f}+-{e:.3f} hosts={D}" + (f" n<3σ={cnt[key][0]} n<2σ={cnt[key][1]}" if key in cnt else ""),
                  flush=True)
        pd.DataFrame(rows).to_csv(f"{OUT}/certified_deletion.csv", index=False)
