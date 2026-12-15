"""List the host subsets that cross a tension threshold, restricted to subsets containing NGC 5584 (host 26).

If the counts here equal the counts of the full exhaustive scan (certified_deletion.py), every crossing subset
contains NGC 5584. Writes results/deletion_crossing_sets.csv.
"""
import itertools, sys
import numpy as np, pandas as pd
from multiprocessing import Pool
import certified_deletion as cd

OUT = "/home/user/space/rk-4/results"
NAMES = pd.read_csv(f"{OUT}/host_influence.csv").set_index("idx")
CASES = [(4, "P-ACT-LB+DESI DR2", 3.0), (7, "Planck 2018 (robustness.py)", 3.0), (7, "Planck 2018", 3.0),
         (8, "SPT+ACT+Planck", 3.0), (8, "P-ACT-LB+DESI DR2", 2.0), (8, "Planck 2018 (robustness.py)", 3.0)]
others = [j for j in range(cd.NH) if j != 26]


def work(args):
    k, start, stop = args
    it = itertools.islice(itertools.combinations(others, k - 1), start, stop)
    found = []
    while True:
        ch = list(itertools.islice(it, 4000))
        if not ch:
            break
        D = np.sort(np.column_stack([np.array(ch), np.full(len(ch), 26)]), axis=1)
        h, e = cd.evaluate(D)
        for (kk, ref, thr) in CASES:
            if kk != k:
                continue
            r, er = cd.REFS[ref]
            t = (h - r) / np.hypot(e, er)
            for i in np.flatnonzero(t < thr):
                found.append(dict(k=k, reference=ref, threshold=thr, tension=float(t[i]), H0=float(h[i]), eH0=float(e[i]),
                                  hosts=" ".join(NAMES.loc[j, "host"] for j in D[i]), idx=" ".join(map(str, D[i]))))
    return found


if __name__ == "__main__":
    import math
    rows = []
    for k in sorted({c[0] for c in CASES}):
        n = math.comb(len(others), k - 1)
        edges = np.linspace(0, n, 33).astype(int)
        with Pool(4) as p:
            for f in p.map(work, [(k, int(edges[i]), int(edges[i + 1])) for i in range(32)]):
                rows += f
        print(f"k={k} done ({n} subsets containing NGC 5584)", flush=True)
    d = pd.DataFrame(rows).sort_values(["k", "reference", "tension"])
    d.to_csv(f"{OUT}/deletion_crossing_sets.csv", index=False)
    print(d.groupby(["k", "reference", "threshold"]).size())
    for (k, ref, thr), g in d.groupby(["k", "reference", "threshold"]):
        if len(g) <= 10:
            print(f"\nk={k} {ref} < {thr}:"); print(g[["tension", "H0", "eH0", "hosts"]].to_string(index=False))
    # host frequency among the 357 Planck k=8 crossing sets
    g = d[(d.k == 8) & (d.reference == "Planck 2018 (robustness.py)")]
    if len(g):
        cnt = pd.Series(" ".join(g.hosts).split()).value_counts()
        print("\nhost frequency in k=8 Planck <3σ sets:\n", cnt.head(15).to_string())
