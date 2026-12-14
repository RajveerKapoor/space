"""Self-consistent luminous-lens test for GaiaDR3-ULENS-023: is the blend light the lens itself?

The diluted template used elsewhere assumes that the blend light sits at the source position (an unrelated star or a
companion of the source). If instead a fraction f_L of the baseline flux comes from the lens, the centroid of all the
light relative to its unlensed (linearly moving) position is, with u_SL the source position relative to the lens in
units of theta_E, f_s + f_L + f_b = 1 and A the magnification,

    delta = theta_E * u_SL * g(u),
    g(u) = [f_s A (u^2 + 3)/(u^2 + 2) + f_b] / (f_s A + f_L + f_b) - (f_s + f_b),

which reduces to the diluted template for f_L = 0. A luminous main-sequence lens of mass M fixes everything else:
theta_E = kappa M pi_E, pi_rel = theta_E pi_E, D_L = 1/(pi_rel + pi_S), and its flux fraction
f_L = 10^(-0.4 (G_L - G_base)) with G_L = M_G(M) + 5 log10(100 D_L) + A_L(D_L). For each M on a grid the astrometric
chi^2 of that fully specified model is compared with the best dark-lens fit (f_L = 0, theta_E free). Models whose f_L
exceeds the blend fraction are impossible and are marked.

usage: python luminous_lens_test.py out.json [source_id rundir piS piS_sd (field.csv | A_Gmax)]
(defaults: GaiaDR3-ULENS-023 with its field-star extinction profile)
"""
import json
import os
import sys

import numpy as np

import candidate_audit as CA
import common as C
import lens_light as LL
import ulens as U

SID = 6059816980526317568
PIS = (0.283, 0.070)
FIELD = "../data/ext/gaia_dr3_gspphot_6059816980526317568_6arcmin.csv"


def template(a, geo, p, fs, fl):
    tau, beta, ue, un = U.trajectory(geo, p)
    u2 = ue ** 2 + un ** 2
    A = U.magnification(np.sqrt(u2))
    fb = 1 - fs - fl
    g = (fs * A * (u2 + 3) / (u2 + 2) + fb) / (fs * A + fl + fb) - (fs + fb)
    # (ue, un) is the lens relative to the source; the source relative to the lens is its negative
    return -(ue * np.sin(a["psi"]) + un * np.cos(a["psi"])) * g


def chi2_fixed(a, tm, theta, e):
    X = CA.E.design(a)
    _, _, chi = CA.E.wls(X, a["w"] - theta * tm, e)
    return chi


def main(outpath, sid=SID, rundir="../results/xp_cal", pis=PIS, field=FIELD):
    SID_ = sid
    path = C.epoch_files()[SID_]
    a = U.load_astrometry(path)
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    s = json.load(open(f"{rundir}/{SID_}.json"))
    e_ast = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    _, _, chi5 = CA.E.wls(CA.E.design(a), a["w"], e_ast)
    CA.E.ERR_K = CA.E.calib_k(a["g_mag"])
    e_res = e_ast * np.sqrt(max(1.0, chi5 / (len(a["w"]) - 5))) * CA.E.ERR_K
    ml = C.ml_table()
    g_base = ml.loc[SID_].paczynski2_g0
    res = dict(source_id=SID_, G_base=float(g_base), piS=list(pis), extinction=str(field), branches={})
    for br in ("p", "m"):
        P = s[br]["phot"]
        p = np.array(P["pmap"])
        fs = min(P["fsG_map"], 1.0)
        geo = U.Geometry(a["t"], ra, dec, P["t0par"])
        pie = float(np.hypot(p[3], p[4]))
        # dark lens (blend at the source position): theta_E free
        tm0 = template(a, geo, p, fs, 0.0)
        c, cov, chi_dark = CA.E.wls(CA.E.design(a, [tm0]), a["w"], e_res)
        # all blend light from the lens: theta_E free (no main-sequence relation imposed)
        tm1 = template(a, geo, p, fs, 1 - fs)
        c1, cov1, chi_lum_free = CA.E.wls(CA.E.design(a, [tm1]), a["w"], e_res)
        out = dict(fs=fs, piE=pie, dark=dict(thetaE=float(c[5]), err=float(np.sqrt(cov[5, 5])), chi2=chi_dark),
                   all_blend_is_lens=dict(thetaE=float(c1[5]), err=float(np.sqrt(cov1[5, 5])), chi2=chi_lum_free,
                                          dchi2=chi_lum_free - chi_dark), ms_grid=[])
        for pct in (50, 84, 97.7):
            if isinstance(field, str):
                gx, gy = LL.field_extinction(field, pct)
            else:  # a constant upper limit: all the dust in front of the lens
                gx, gy = np.array([0.0, 100.0]), np.array([field, field])
            rows = []
            for M in np.arange(0.3, 2.61, 0.05):
                theta = U.KAPPA * M * pie
                dl = 1 / (theta * pie + pis[0])
                al = float(np.interp(dl, gx, gy))
                gl = float(np.interp(M, LL.MS_MASS, LL.MS_MG) + 5 * np.log10(100 * dl) + al)
                fl = 10 ** (-0.4 * (gl - g_base))
                possible = fl <= 1 - fs
                flc = min(fl, 1 - fs)
                chi = chi2_fixed(a, template(a, geo, p, fs, flc), theta, e_res)
                rows.append(dict(M=round(float(M), 2), thetaE=round(theta, 3), D_L=round(dl, 3), A_L=round(al, 2),
                                 G_L=round(gl, 2), f_L=round(fl, 3), possible=bool(possible),
                                 dchi2=round(chi - chi_dark, 2)))
            ok = [r for r in rows if r["possible"]]
            best = min(ok, key=lambda r: r["dchi2"]) if ok else None
            out["ms_grid"].append(dict(A_L_percentile=pct, best_possible=best, rows=rows))
        res["branches"][br] = out
        print(br, json.dumps({k: v for k, v in out.items() if k != "ms_grid"}), flush=True)
        for g in out["ms_grid"]:
            print("   A_L pct", g["A_L_percentile"], "best luminous MS lens:", g["best_possible"], flush=True)
    json.dump(res, open(outpath, "w"), indent=1)


if __name__ == "__main__":
    v = sys.argv[1:]
    if len(v) > 1:
        fld = v[5] if not v[5].replace(".", "").isdigit() else float(v[5])
        main(v[0], int(v[1]), v[2], (float(v[3]), float(v[4])), fld)
    else:
        main(v[0])
