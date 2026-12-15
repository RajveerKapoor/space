"""Forest plot: distance network (O1, O2) vs ladder-free rulers and clocks vs CMB-LCDM. Static PNG (light mode)."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

C_LAD, C_FREE, C_CMB = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
A, eA, K = 0.959, 0.009, 977.792   # ladder-equivalent A_eff (REVIEW_U2)
rows = [  # label, H0, err, family, note
    ("O1: MW + LMC/SMC, Cepheids, SNe Ia, FP", 73.110, 0.920, "lad", ""),
    ("O2: NGC 4258, TRGB, SBF, HF masers", 73.451, 1.777, "lad", ""),
    ("Masers (5 MCP galaxies)", 71.6, 4.0, "free", ""),
    ("Time delays (TDCOSMO-2026 + lensed SNe)", 70.2, 1.8, "free", ""),
    ("GW sirens (GWTC-5.0)", 71.7, 8.5, "free", ""),
    ("SARM + kilonova EPM", 67.2, 3.4, "free", ""),
    ("Cosmic chronometers (stellar-library cov.)", 68.5, 6.1, "free", ""),
    ("SN II tailored EPM (sys = stat)", 74.9, 2.7, "free", "not in baseline"),
    ("Oldest stars: t0 ≥ 13.74 ± 0.37 Gyr", A * K / 13.74, None, "clock", ""),
]
fig, ax = plt.subplots(figsize=(8.2, 5.0), dpi=200)
y = np.arange(len(rows))[::-1].astype(float)
for (lab, h, e, fam, note), yy in zip(rows, y):
    col = C_LAD if fam == "lad" else C_FREE
    if fam == "clock":
        # one-sided: H0 <= A/t0 ; show the 1-sigma upper limit as a bound with an arrow to lower H0
        et = np.hypot(0.372 / 13.74, eA / A) * h
        ax.annotate("", xy=(h - 3.2, yy), xytext=(h + et, yy),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=2, mutation_scale=12))
        ax.plot([h + et], [yy], marker="|", ms=12, mew=2, color=col)
        ax.text(h + et + 0.3, yy, "upper bound (any FLRW model)", va="center", fontsize=7.5, color=INK2)
    else:
        mfc = col if not note else "white"
        ax.errorbar(h, yy, xerr=e, fmt="o", ms=8, mfc=mfc, mec=col, mew=2, color=col, elinewidth=2, capsize=0)
        if note:
            ax.text(h + e + 0.3, yy, note, va="center", fontsize=7.5, color=INK2)
bands = [(73.18, 0.82, C_LAD, "Distance network O1+O2: 73.18 ± 0.82"),
         (69.28, 1.17, C_FREE, "Ladder-free rulers + clocks: 69.3 ± 1.2 (neutral range 69.3–70.3)"),
         (68.25, 0.45, C_CMB, "CMB-ΛCDM fit: 68.25 ± 0.45 (comparison only)")]
for m, s, c, lab in bands:
    ax.axvspan(m - s, m + s, color=c, alpha=0.14, lw=0, label=lab)
    ax.axvline(m, color=c, lw=1.2, alpha=0.9)
ax.set_yticks(y); ax.set_yticklabels([r[0] for r in rows], fontsize=8.5, color=INK)
ax.set_xlim(60, 82); ax.set_xlabel("H0 (km/s/Mpc)", color=INK, fontsize=9)
ax.tick_params(axis="x", colors=INK2, labelsize=8); ax.tick_params(axis="y", length=0)
ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
for s in ("top", "right", "left"): ax.spines[s].set_visible(False)
ax.spines["bottom"].set_color(GRID)
ax.axhline(y[1] - 0.5, color=GRID, lw=1)
ax.legend(loc="upper left", fontsize=7.5, frameon=False, labelcolor=INK)
ax.set_title("The Hubble tension without the CMB: two families of direct measurements disagree at 2–3σ\n"
             "(no FLRW cosmology can remove this; the data do not say which family is biased)", fontsize=9.5, color=INK, loc="left")
fig.tight_layout()
fig.savefig("/home/user/space/rk-5/figures/absolute_scale_triangle.png")
print("saved")
