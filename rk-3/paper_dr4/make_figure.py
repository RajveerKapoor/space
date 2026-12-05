"""Figure for the Gaia DR4 black-hole research note.

(a) Epoch-RV test of every orbit-based entry in Gaia DR4's black-hole table with >= 5 RVS epochs: the fitted RV
    semi-amplitude over the one a dark companion predicts from the astrometric orbit (blackhole/dr4_astro_rvtest.py).
(b) Companion mass from the published astrometric orbit over Gaia's nss_masses m2_lower (16th percentile), against period over the
    ~1,900-day DR4 baseline, for all 168 dark-companion astrometric solutions with m2_lower > 3 and m2 > m1.

Usage: python make_figure.py ../results/blackhole/dr4 build
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.family": "serif", "font.size": 8.5, "axes.linewidth": 0.7,
                     "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True})


def main(resdir, out):
    r = pd.read_csv(Path(resdir) / "rvtest_gaia_bh_table.csv")
    r = r[r.n_rv >= 5]
    m = pd.read_csv(Path(resdir) / "astro_dark_mass_consistency.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.1, 2.9), gridspec_kw=dict(width_ratios=[1, 1.25]))

    rng = np.random.default_rng(3)
    groups = [(1, "solid BHs", "k", "o"), (2, "uncertain", "C0", "s"), (3, "refuted", "C3", "x")]
    a.axhspan(0.6, 1.25, color="C2", alpha=0.12, lw=0)
    for i, (cl, lab, col, mk) in enumerate(groups):
        s = r[r.confidence_level == cl]
        x = i + rng.uniform(-0.18, 0.18, len(s))
        y = np.clip(s.K_ratio.values, 0.004, None)
        if mk == "s":
            a.scatter(x, y, s=14, marker=mk, facecolors="none", edgecolors=col, lw=0.8)
        else:
            a.scatter(x, y, s=14, marker=mk, color=col, lw=0.9 if mk == "x" else 0)
        if cl == 2:
            for xx, yy, name in zip(x, y, s.gaia_black_hole_candidate_id):
                if name.endswith(("-126", "-123", "-111")):
                    a.annotate(name.replace("Gaia-", ""), (xx, yy), xytext=(5, -2), textcoords="offset points", fontsize=6)
    a.set_yscale("log"); a.set_ylim(0.003, 4)
    a.set_xticks([0, 1, 2]); a.set_xticklabels([f"{g[1]}\n(N = {(r.confidence_level == g[0]).sum()})" for g in groups])
    a.set_xlim(-0.6, 2.6)
    a.set_ylabel(r"$K_{\rm fit}/K_{\rm pred}$ (dark companion)")
    a.text(-0.55, 1.4, "dark-consistent band", fontsize=6.5, color="C2", ha="left", va="center")
    a.text(0.02, 0.97, "(a)", transform=a.transAxes, va="top")

    inbh = m.in_bh.astype(bool)
    b.axhline(1, color="0.6", lw=0.7, ls=":")
    b.axvline(1, color="0.6", lw=0.7, ls=":")
    b.scatter(m.P_over_base[~inbh], m.ratio[~inbh], s=9, color="C3", lw=0, label="not in Gaia's BH table (92)")
    b.scatter(m.P_over_base[inbh], m.ratio[inbh], s=11, facecolors="none", edgecolors="k", lw=0.6,
              label="in Gaia's BH table (76)")
    b.set_xscale("log"); b.set_yscale("log")
    b.set_xlabel("orbital period / DR4 baseline")
    b.set_ylabel(r"$m_2$(published orbit) / $m_{2,\rm lower}$(nss\_masses)")
    from matplotlib.ticker import NullFormatter, FixedLocator
    b.yaxis.set_major_locator(FixedLocator([0.2, 0.3, 0.5, 1, 2, 3])); b.yaxis.set_minor_formatter(NullFormatter())
    b.set_yticklabels(["0.2", "0.3", "0.5", "1", "2", "3"])
    b.legend(loc="lower left", fontsize=6.5, frameon=False)
    med = np.nanmedian(m.ratio[~inbh & (m.P_over_base > 1)])
    b.text(0.97, 0.97, f"median for P > baseline,\nnot in table: {med:.2f}", transform=b.transAxes, ha="right",
           va="top", fontsize=6.5)
    b.text(0.02, 0.97, "(b)", transform=b.transAxes, va="top")
    fig.tight_layout(pad=0.4, w_pad=1.2)
    fig.savefig(Path(out) / "fig_dr4_tests.pdf")
    print("median ratio (P > baseline, not in table):", round(med, 3), "N =", int((~inbh & (m.P_over_base > 1)).sum()))


if __name__ == "__main__":
    main(*sys.argv[1:3])
