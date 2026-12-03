"""Table 2 of hz_candidates.tex: the next four predicted transits of each candidate, with the posterior T14 and
mid-transit depth from the ExoFOP-format file written by ctoi_file.py.

Usage: python ephem_table.py build/ephemerides_2026-12_2027-06.csv build/params_planet_TEMPLATE_001.txt build/ephem_table.tex
"""
import sys
import pandas as pd


def main(eph_csv, params, out):
    e = pd.read_csv(eph_csv)
    lines = [l for l in open(params).read().splitlines() if not l.startswith("\\")]
    cols = lines[0].split("|")
    par = {int(r["target"][3:-3]): r for r in (dict(zip(cols, l.split("|"))) for l in lines[1:])}
    rows = []
    for name, g in e.groupby("name", sort=False):
        g = g.head(4); p = par[int(g.tic.iloc[0])]
        times = ", ".join(t[5:] if i else t for i, t in enumerate(g.tmid_utc))
        rows.append(f"{name} & {times} & {g.sigma_h.min():.2f}--{g.sigma_h.max():.2f} & "
                    f"{float(p['duration']):.2f} & " + f"{float(p['depth']):,.0f}".replace(",", "\\,") + "\\\\")
    tex = ["\\begin{tabular}{llccr}", "\\toprule",
           "Candidate & Next transits (UTC; 2026 or 2027) & $\\sigma$ (h) & $T_{14}$ (h) & Depth (ppm)\\\\", "\\midrule",
           *rows, "\\bottomrule", "\\end{tabular}"]
    open(out, "w").write("\n".join(tex) + "\n")
    print("\n".join(tex))


if __name__ == "__main__":
    main(*sys.argv[1:4])
