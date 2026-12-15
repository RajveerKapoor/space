"""Ladder-free absolute scale for ANY FLRW model: combine anchor-independent rulers (H0) and clocks (t0 = A/H0).

Profile chi2(H0) from abs_scale_audit.scan without the ladder; 68% interval from Delta chi2 = 1;
tension with the distance network (H0DN 73.50 +- 0.81) and with the CMB-LCDM fit (68.245 +- 0.45);
leave-one-out over every input. Clocks are one-sided (only a too-young Universe costs), so the
interval is asymmetric. Usage: python -I abs_scale_combined.py rulers.csv clocks.csv tag
"""
import sys, json, numpy as np, pandas as pd
sys.path.insert(0, "/home/user/space/rk-5/code")
from abs_scale_audit import scan

LAMS = np.linspace(0.92, 1.15, 4601)


def profile(rul, clk):
    best, out = scan(rul, clk, None, LAMS)
    h = np.array([o[1] for o in out]); c = np.array([o[3] for o in out])
    i = np.argmin(c); ok = h[c <= c[i] + 1]
    return h[i], ok.min(), ok.max(), c[i], h, c


def tension(h, c, ref, sref):
    # chi2 of the combined absolute-scale curve plus a Gaussian reference, minimised jointly vs separately
    tot = c + ((h - ref) / sref) ** 2
    d = tot.min() - c.min()
    return np.sqrt(max(d, 0))


if __name__ == "__main__":
    rul = pd.read_csv(sys.argv[1]); clk = pd.read_csv(sys.argv[2]); tag = sys.argv[3]
    res = {}
    hb, lo, hi, cmin, h, c = profile(rul, clk)
    n = len(rul) + len(clk)
    res["all"] = dict(H0=hb, lo=lo, hi=hi, chi2=cmin, n=n, T_ladder=tension(h, c, 73.50, 0.81),
                      T_cmb=tension(h, c, 68.245, 0.45))
    print(f"[{tag}] all: H0 = {hb:.2f} (+{hi-hb:.2f}/-{hb-lo:.2f}), chi2 = {cmin:.2f} for {n} inputs;"
          f" tension with H0DN = {res['all']['T_ladder']:.2f} sigma; with CMB-LCDM = {res['all']['T_cmb']:.2f} sigma")
    for kind, df in (("R", rul), ("C", clk)):
        for j in range(len(df)):
            r2 = rul.drop(rul.index[j]) if kind == "R" else rul
            c2 = clk.drop(clk.index[j]) if kind == "C" else clk
            hb2, lo2, hi2, cm2, hh, cc = profile(r2, c2)
            name = df.iloc[j]["name"]
            res["drop " + name] = dict(H0=hb2, lo=lo2, hi=hi2, chi2=cm2, T_ladder=tension(hh, cc, 73.50, 0.81),
                                       T_cmb=tension(hh, cc, 68.245, 0.45))
            print(f"   drop {name:38s}: H0 = {hb2:.2f} (+{hi2-hb2:.2f}/-{hb2-lo2:.2f}); T_ladder = {res['drop '+name]['T_ladder']:.2f}; T_cmb = {res['drop '+name]['T_cmb']:.2f}")
    # rulers only and clocks only
    for lab, r3, c3 in (("rulers only", rul, clk.iloc[0:0]), ("clocks only", rul.iloc[0:0], clk)):
        hb3, lo3, hi3, cm3, hh, cc = profile(r3, c3)
        res[lab] = dict(H0=hb3, lo=lo3, hi=hi3, T_ladder=tension(hh, cc, 73.50, 0.81))
        print(f"   {lab:43s}: H0 = {hb3:.2f} (+{hi3-hb3:.2f}/-{hb3-lo3:.2f}); T_ladder = {res[lab]['T_ladder']:.2f}")
    json.dump(res, open(f"/home/user/space/rk-5/results/u1/abs_scale_combined_{tag}.json", "w"), indent=1)
