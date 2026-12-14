"""Can a close neighbour leaking into the Gaia windows mimic the astrometric microlensing signal?

For a neighbour at a fixed offset (dE, dN) from the source, light leaking into the source's window biases the AL
centroid by roughly k * AL_nb / F_src(t), with AL_nb = dE sin(psi) + dN cos(psi) the neighbour's AL offset and
F_src(t) = f_s A(t) + 1 - f_s the flux in the window relative to baseline. The leaked fraction k depends on where the
neighbour falls relative to the window, i.e. on the scan angle; it is modelled as k0 + k1 cos 2psi + k2 sin 2psi (and,
in a second model, with cos 4psi and sin 4psi as well). Along the trajectories of the best joint posterior draws
(per-draw f_s, as in vet_posterior.py) this script fits theta_E

  (a) alone, (b) with the leak nuisance, (c) with the transits split by the neighbour's AL offset,

and reports where the transits that drive the signal lie relative to the neighbour, plus the transits flagged as
multi-peaked by the Gaia image parameter determination.

usage: python neighbour_test.py rundir source_id branch dE_mas dN_mas out.json [ztf.csv ...]   (GAIA_XP=1 as in the run)
"""
import json
import os
import sys

import h5py
import numpy as np

import candidate_audit as CA
import common as C
import joint_fit as J
import ulens as U


def main(rundir, sid, br, dE, dN, out, ztf, ntop=10):
    ml = C.ml_table()
    row = ml.loc[sid]
    path = C.epoch_files()[sid]
    a = U.load_astrometry(path)
    ph = U.load_photometry(path)
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    s = json.load(open(os.path.join(rundir, f"{sid}.json")))
    t0par = s[br]["phot"]["t0par"]
    sets = [J.DS("Gaia_G", ph["t"], ph["f"], ph["fe"], U.Geometry(ph["t"], ra, dec, t0par))]
    if os.environ.get("GAIA_XP"):
        for band in ("bp", "rp"):
            x = U.load_photometry_band(path, band)
            if len(x["t"]) >= 20:
                sets.append(J.DS(f"Gaia_{band.upper()}", x["t"], x["f"], x["fe"], U.Geometry(x["t"], ra, dec, t0par)))
    for z in ztf:
        sets += J.load_ztf(z, ra, dec, t0par)
    M = CA.Model(sets, 1 if br == "p" else -1)
    b = M.fit(row.paczynski2_tmax, max(row.paczynski2_te, 5))
    J.rescale_and_clip(sets, b.x)
    geo = U.Geometry(a["t"], ra, dec, t0par)
    e_ast = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    _, _, chi5 = CA.E.wls(CA.E.design(a), a["w"], e_ast)
    CA.E.ERR_K = CA.E.calib_k(a["g_mag"])
    e_res = e_ast * np.sqrt(max(1.0, chi5 / (len(a["w"]) - 5))) * CA.E.ERR_K
    ch = np.load(os.path.join(rundir, f"{sid}_chain_{br}.npy"))
    post, fsl = [], []
    for p in ch:
        c2 = 0.0
        for k, ds in enumerate(sets):
            r, fl = ds.resid_full(p)
            c2 += float(np.sum(r[ds.keep] ** 2))
            if k == 0:
                f_ = fl[0] / (fl[0] + fl[1])
        _, _, ca = CA.astro_fit(a, geo, p, min(f_, 1.0), e_res)
        post.append(-0.5 * (c2 + ca))
        fsl.append(f_)
    post, fsl = np.array(post), np.array(fsl)
    top = np.argsort(post)[::-1][:ntop]

    psi = a["psi"]
    al_nb = dE * np.sin(psi) + dN * np.cos(psi)
    ac_nb = dE * np.cos(psi) - dN * np.sin(psi)
    # transits flagged as multi-peaked (matched by transit_id)
    h = h5py.File(path)
    ea = h["timeseries/epoch_astrometry"]
    mp = dict(zip(ea["transit_id"][:], ea["multipeak"][:]))
    multipeak = np.array([bool(mp.get(t, False)) for t in a["transit_id"]])

    res = dict(source_id=sid, branch=br, neighbour_offset_mas=[dE, dN], n_transits=len(psi),
               al_nb_abs_quantiles=np.round(np.percentile(np.abs(al_nb), [0, 25, 50, 75, 100]), 0).tolist(),
               multipeak_times=a["t"][multipeak].round(1).tolist(), draws=[])
    for i in top:
        p, fs = ch[i], min(fsl[i], 1.0)
        tm, A = CA.E.lens_template(a, geo, p, fs)
        F = fs * A + 1 - fs
        X0 = CA.E.design(a, [tm])
        c0, cv0, chi0 = CA.E.wls(X0, a["w"], e_res)
        leak2 = [al_nb / F * f for f in (np.ones_like(psi), np.cos(2 * psi), np.sin(2 * psi))]
        leak4 = leak2 + [al_nb / F * f for f in (np.cos(4 * psi), np.sin(4 * psi))]
        c2_, cv2, chi2_ = CA.E.wls(CA.E.design(a, [tm] + leak2), a["w"], e_res)
        c4_, cv4, chi4_ = CA.E.wls(CA.E.design(a, [tm] + leak4), a["w"], e_res)
        # leak-only models (no lensing): how much of the signal can the leak absorb by itself?
        _, _, chi2_only = CA.E.wls(CA.E.design(a, leak2), a["w"], e_res)
        _, _, chi4_only = CA.E.wls(CA.E.design(a, leak4), a["w"], e_res)
        _, _, chi_none = CA.E.wls(CA.E.design(a), a["w"], e_res)
        d = dict(fs=round(float(fsl[i]), 3), tE=round(float(p[2]), 1),
                 thetaE=[round(float(c0[5]), 3), round(float(np.sqrt(cv0[5, 5])), 3)],
                 thetaE_leak2=[round(float(c2_[5]), 3), round(float(np.sqrt(cv2[5, 5])), 3)],
                 thetaE_leak4=[round(float(c4_[5]), 3), round(float(np.sqrt(cv4[5, 5])), 3)],
                 dchi2_lens=round(chi_none - chi0, 2), dchi2_leak2_only=round(chi_none - chi2_only, 2),
                 dchi2_leak4_only=round(chi_none - chi4_only, 2), dchi2_lens_given_leak4=round(chi4_only - chi4_, 2))
        # subsets by the neighbour's AL offset
        for name, m in (("al_nb_gt_700", np.abs(al_nb) > 700), ("al_nb_lt_700", np.abs(al_nb) <= 700),
                        ("no_multipeak", ~multipeak)):
            if m.sum() > 12:
                cs, cvs, _ = CA.E.wls(X0, a["w"], e_res, m)
                d[name] = [round(float(cs[5]), 3), round(float(np.sqrt(cvs[5, 5])), 3), int(m.sum())]
        # which transits carry the signal: contribution to the theta_E estimate (weight * template * residual)
        W = 1 / e_res ** 2
        r0 = a["w"] - CA.E.design(a) @ CA.E.wls(CA.E.design(a), a["w"], e_res)[0]
        contrib = W * tm * r0
        o = np.argsort(contrib)[::-1][:6]
        d["top_contributors"] = [dict(t=round(float(a["t"][j]), 1), A=round(float(A[j]), 3),
                                      al_nb=round(float(al_nb[j]), 0), ac_nb=round(float(ac_nb[j]), 0),
                                      multipeak=bool(multipeak[j]), share=round(float(contrib[j] / contrib.sum()), 3))
                                 for j in o]
        res["draws"].append(d)
    print(json.dumps(res, indent=1))
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    v = sys.argv[1:]
    main(v[0], int(v[1]), v[2], float(v[3]), float(v[4]), v[5], v[6:])
