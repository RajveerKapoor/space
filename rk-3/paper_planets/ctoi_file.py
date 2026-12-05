"""ExoFOP bulk-upload file (planet-parameter format, flag = newctoi) for the nine habitable-zone candidates.

Format: https://exofop.ipac.caltech.edu/tess/templates/params_planet_YYYYMMDD_001.txt (pipe-delimited).
Every value is the median of the candidate's MCMC posterior (code/fit.py, TIC density prior) and every uncertainty
half its 16-84 % range. Depth is the model depth at mid-transit (quadratic limb darkening u = 0.25, 0.35), duration
the first-to-fourth-contact T14. TIC 30438054 uses a joint fit of all four QLP sectors, including the 2025 out-of-sample ones, for P and T0.

ExoFOP accepts new community candidates only after the paper that reports them is published in a refereed journal,
with the paper's URL in the `paper` column. TAG and PAPER_URL are placeholders for the account owner to fill in.
Nothing here is submitted.

Usage: python ctoi_file.py ../work/fit build/params_planet_TEMPLATE_001.txt
"""
import sys, json
from pathlib import Path
import numpy as np
import batman

G = 6.674e-8; DAY = 86400.0; RHO_SUN = 1.41
# name, TIC, FPP note (from Table 1 of hz_candidates.tex)
CANDS = [("GJ 3426", 252947361, "FPP 0.046 (0.014 with Gaia limits)"),
         ("LP 409-42", 306404119, "FPP 0.17 (0.12 with Gaia limits)"),
         ("", 30438054, "FPP 0.065; predicted transits recovered in S101-102"),
         ("", 52176526, "FPP 0.041"), ("", 219066321, "FPP 0.105"),
         ("", 257023960, "FPP 0.044 (0.033 with Gaia limits)"),
         ("", 4301086, "FPP 0.14; near-grazing, radius 3.6-9.8 Re"),
         ("", 444060135, "FPP 0.15; near-grazing"), ("", 198554292, "FPP 0.13; near-grazing")]
COLS = ("target|flag|disp|discovery|candname|period|period_unc|epoch|epoch_unc|depth|depth_unc|duration|duration_unc|"
        "inc|inc_unc|imp|imp_unc|r_planet|r_planet_err|ar_star|ar_star_err|radius|radius_unc|mass|mass_unc|temp|"
        "temp_unc|insol|insol_unc|dens|dens_unc|sma|sma_unc|ecc|ecc_unc|arg_peri|arg_peri_err|time_peri|"
        "time_peri_unc|vsa|vsa_unc|tag|group|prop_period|paper|notes").split("|")


def med_unc(x):
    lo, me, hi = np.percentile(x, [15.87, 50, 84.13])
    return me, 0.5 * (hi - lo)


def shape(P, k, b, rho):
    a = (G * rho * RHO_SUN * (P * DAY) ** 2 / (3 * np.pi)) ** (1 / 3)
    inc = np.degrees(np.arccos(b / a))
    sini = np.sqrt(1 - (b / a) ** 2)
    t14 = P / np.pi * np.arcsin(np.clip(np.sqrt(np.clip((1 + k) ** 2 - b ** 2, 0, None)) / (a * sini), 0, 1)) * 24
    p = batman.TransitParams()
    p.t0 = 0.0; p.per = P; p.rp = k; p.a = a; p.inc = inc; p.ecc = 0.0; p.w = 90.0
    p.limb_dark = "quadratic"; p.u = [0.25, 0.35]
    depth = (1 - batman.TransitModel(p, np.array([0.0])).light_curve(p)[0]) * 1e6
    return a, inc, t14, depth


def row(fitdir, name, tic, note):
    res = json.loads((Path(fitdir) / f"tic{tic}_rho.json").read_text())
    ch = np.load(Path(fitdir) / f"tic{tic}_rho_chain.npy")
    tref = res["t0_btjd"][1] - np.median(ch[:, 1])
    rng = np.random.default_rng(1)
    d = ch[rng.choice(len(ch), min(4000, len(ch)), replace=False)]
    sh = np.array([shape(P, k, b, rho) for P, _, k, b, rho, *_ in d])
    if tic == 30438054:    # joint four-sector ephemeris (see ephemerides.py)
        from ephemerides import samples
        Ps, Ts = samples(fitdir, tic); (P, sP), (T0, sT0) = med_unc(Ps), med_unc(Ts)
    else:
        (P, sP), (T0, sT0) = med_unc(ch[:, 0]), med_unc(ch[:, 1] + tref)
    vals = dict(target=f"TIC{tic}.01", flag="newctoi", disp="PC", discovery="", candname="",
                period=f"{P:.6f}", period_unc=f"{sP:.6f}", epoch=f"{T0 + 2457000:.5f}", epoch_unc=f"{sT0:.5f}")
    for key, col in (("depth", 3), ("duration", 2), ("inc", 1), ("ar_star", 0)):
        m, s = med_unc(sh[:, col])
        fmt = {"depth": "{:.0f}", "duration": "{:.3f}", "inc": "{:.3f}", "ar_star": "{:.2f}"}[key]
        vals[key] = fmt.format(m)
        vals[{"ar_star": "ar_star_err"}.get(key, key + "_unc")] = fmt.format(s)
    for key, unc, x, fmt in (("imp", "imp_unc", d[:, 3], "{:.3f}"), ("r_planet", "r_planet_err", d[:, 2], "{:.4f}"),
                             ("dens", "dens_unc", d[:, 4] * RHO_SUN, "{:.2f}")):
        m, s = med_unc(x); vals[key] = fmt.format(m); vals[unc] = fmt.format(s)
    rp = res["rp_rearth"]
    vals["radius"] = f"{rp[1]:.2f}"; vals["radius_unc"] = f"{0.5 * (rp[2] - rp[0]):.2f}"
    vals["insol"] = f"{res['insolation_searth'][1]:.2f}"
    vals.update(tag="TAG", group="", prop_period="0", paper="PAPER_URL")
    star = f"{name}; " if name else ""
    vals["notes"] = f"{star}HZ candidate, blind TESS-FFI search (Kapoor 2026); {note}"[:120]
    return "|".join(vals.get(c, "") for c in COLS)


def main(fitdir, out):
    lines = [f"\\ Draft ExoFOP upload for the RK-3 habitable-zone candidates (paper_planets/ctoi_file.py). NOT SUBMITTED.",
             "\\ Replace TAG and PAPER_URL, rename to params_planet_YYYYMMDD_001.txt, and check each TIC has no newer TOI/CTOI.",
             "|".join(COLS)]
    lines += [row(fitdir, *c) for c in CANDS]
    Path(out).write_text("\n".join(lines) + "\n")
    for l in lines[2:]:
        print(l[:170])


if __name__ == "__main__":
    main(*sys.argv[1:3])
