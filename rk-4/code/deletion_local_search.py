"""Upper bounds on the minimum host deletion for k beyond exhaustive reach (k = 9..12; the evaluator pads to 12).

Uses the exact fast evaluator of certified_deletion.py. For each k and each reference, a multi-start
best-improvement swap search minimises the tension directly: start from the greedy H0-minimising set, from
the exhaustive optimum at k-1 plus the best single addition, and from random sets; repeatedly apply the best
1-for-1 swap (all k x (37-k) swaps evaluated exactly in one batch) until no swap improves. The result is an
achieved set, hence a valid upper bound on the minimum tension at that k; together with the exhaustive
results for k <= 8 it brackets the minimum number of hosts that must be removed.
"""
import itertools, sys
import numpy as np, pandas as pd
import certified_deletion as cd

OUT = "/home/user/space/rk-4/results"
NH = cd.NH


def tension(D, ref):
    h, e = cd.evaluate(D)
    r, er = cd.REFS[ref]
    return (h - r) / np.hypot(e, er), h, e


def swap_search(start, ref, max_iter=200):
    cur = np.sort(np.array(start))
    t, h, e = tension(cur[None], ref)
    best = (float(t[0]), cur, float(h[0]), float(e[0]))
    for _ in range(max_iter):
        out = np.setdiff1d(np.arange(NH), best[1])
        cand = []
        for i in range(len(best[1])):
            for j in out:
                s = best[1].copy(); s[i] = j
                cand.append(np.sort(s))
        C = np.array(cand)
        t, h, e = tension(C, ref)
        i = int(np.argmin(t))
        if t[i] < best[0] - 1e-12:
            best = (float(t[i]), C[i], float(h[i]), float(e[i]))
        else:
            break
    return best


if __name__ == "__main__":
    kmin, kmax, nrand = (int(a) for a in (sys.argv[1:4] if len(sys.argv) > 3 else (9, 12, 40)))  # k <= 12 (KPAD)
    rng = np.random.default_rng(7)
    greedy = pd.read_csv(f"{OUT}/greedy_deletion_hosts.csv")
    gorder = [int(s[4:]) for s in greedy.removed.dropna()]
    exact = pd.read_csv(f"{OUT}/certified_deletion.csv")
    rows = []
    prev = {}
    for ref in cd.REFS:
        sub = exact[(exact.objective == f"min tension: {ref}") & (exact.k == kmin - 1)]
        prev[ref] = [int(x[4:]) for x in sub.hosts.iloc[0].split()] if len(sub) else gorder[: kmin - 1]
    for k in range(kmin, kmax + 1):
        for ref in cd.REFS:
            starts = [gorder[:k]]
            p = prev[ref]
            rest = np.setdiff1d(np.arange(NH), p)
            ext = np.array([np.sort(np.r_[p, j]) for j in rest])
            t, _, _ = tension(ext, ref)
            starts.append(list(ext[int(np.argmin(t))]))
            starts += [list(rng.choice(NH, k, replace=False)) for _ in range(nrand)]
            best = None
            for s0 in starts:
                b = swap_search(s0, ref)
                if best is None or b[0] < best[0]:
                    best = b
            prev[ref] = list(best[1])
            rows.append(dict(k=k, reference=ref, min_tension_found=best[0], H0=best[2], eH0=best[3],
                             hosts=" ".join(f"host{j:02d}" for j in best[1]), n_starts=len(starts)))
            print(f"k={k:2d} {ref:28s} T={best[0]:.3f} H0={best[2]:.3f}+-{best[3]:.3f} hosts={list(best[1])}", flush=True)
        pd.DataFrame(rows).to_csv(f"{OUT}/deletion_local_search.csv", index=False)
