"""Reproduce Gaia DR4's Level-3 (paczynski3) Einstein radius from the epoch astrometry and Gaia's own Level-2
trajectory, to learn the catalogue's sign convention.

For each event: the linear AL model [x0, y0, pmra, pmdec, parallax, theta_E] is fitted with the physically signed
template of ulens.al_template (theta_E > 0 for a real dark-lens deflection), using Gaia's Level-2 (t0, u0, tE, piEN,
piEE), and also with u0 -> -u0. Errors: formal per-transit errors plus the AGIS source excess noise in quadrature.

usage: python gaia_l3_repro.py out.csv
"""
import sys

import numpy as np
import pandas as pd

import common as C
import ulens as U


def design(a, tmpl=None):
    s, c = np.sin(a["psi"]), np.cos(a["psi"])
    dt = (a["t"] - 2739.375) / 365.25  # J2017.5
    cols = [s, c, s * dt, c * dt, a["fal"]]
    if tmpl is not None:
        cols.append(tmpl)
    return np.vstack(cols).T


def wls(X, y, e):
    Xw = X / e[:, None]
    coef, *_ = np.linalg.lstsq(Xw, y / e, rcond=None)
    cov = np.linalg.inv(Xw.T @ Xw)
    chi2 = float((((y - X @ coef) / e) ** 2).sum())
    return coef, cov, chi2


def main(out):
    ml = C.ml_table()
    files = C.epoch_files()
    rows = []
    for sid, path in files.items():
        if sid not in ml.index:
            continue
        r = ml.loc[sid]
        try:
            a = U.load_astrometry(path)
        except Exception as ex:  # noqa: BLE001
            print(sid, "load error", ex)
            continue
        if len(a["t"]) < 10:
            continue
        e = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
        y = a["w"]
        ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
        t0par = r.t0par if np.isfinite(r.t0par) else r.paczynski2_tmax
        geo = U.Geometry(a["t"], ra, dec, t0par)
        c0, _, chi0 = wls(design(a), y, e)
        res = dict(source_id=sid, n=len(a["t"]), g=a["g_mag"], excess=a["excess"], chi2_5p=chi0,
                   plx5=c0[4], pmra5=c0[2], pmdec5=c0[3],
                   gaia_thetaE=r.paczynski3_einstein_radius, gaia_thetaE_err=r.paczynski3_einstein_radius_error,
                   gaia_flag_neg=r.paczynski3_flag_negative, gaia_plx=r.paczynski3_varpi_source,
                   gaia_pmra=r.paczynski3_pmra_source, gaia_pmdec=r.paczynski3_pmdec_source,
                   tE=r.paczynski2_te, u0=r.paczynski2_u0, piEN=r.paczynski2_parallax_north,
                   piEE=r.paczynski2_parallax_east)
        for tag, u0 in (("", r.paczynski2_u0), ("_flipu0", -r.paczynski2_u0)):
            p = (r.paczynski2_tmax, u0, r.paczynski2_te, r.paczynski2_parallax_north, r.paczynski2_parallax_east)
            if not np.all(np.isfinite(p)) or np.hypot(p[3], p[4]) == 0:
                continue
            tm = U.al_template(geo, p, a["psi"])
            c, cov, chi = wls(design(a, tm), y, e)
            res[f"thetaE{tag}"] = c[5]
            res[f"thetaE_err{tag}"] = np.sqrt(cov[5, 5])
            res[f"dchi2{tag}"] = chi0 - chi
        rows.append(res)
    d = pd.DataFrame(rows)
    d.to_csv(out, index=False)
    ok = d.thetaE.notna() & d.gaia_thetaE.notna() & (d.gaia_thetaE != 0)
    x, y1, y2 = d.gaia_thetaE[ok], d.thetaE[ok], d.thetaE_flipu0[ok]
    clip = (x.abs() < 20)
    print(f"{ok.sum()} events. corr(Gaia, mine) = {np.corrcoef(x[clip], y1[clip])[0,1]:+.3f}; "
          f"corr(Gaia, mine with -u0) = {np.corrcoef(x[clip], y2[clip])[0,1]:+.3f}")
    print(f"sign agreement: {np.mean(np.sign(x) == np.sign(y1)):.2f}; with -u0: {np.mean(np.sign(x) == np.sign(y2)):.2f}")
    print(f"parallax corr {np.corrcoef(d.plx5, d.gaia_plx)[0,1]:.3f}; pmra corr {np.corrcoef(d.pmra5, d.gaia_pmra)[0,1]:.3f}")
    print(d[ok][["source_id", "g", "gaia_thetaE", "gaia_thetaE_err", "thetaE", "thetaE_err", "thetaE_flipu0",
                 "gaia_flag_neg", "u0"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main(sys.argv[1])
