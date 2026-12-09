"""How much does the astrometric Einstein radius of OGLE-2015-BLG-0142 depend on individual Gaia transits?

Prompted by KMTNet's review (S. Dong, via C.-U. Lee, Dec 2026): excluding the two Gaia transits near HJD 2458395.6
gives theta_E = 0.79 +- 0.65 mas, and those two transits are also outliers in the Gaia photometry.

This script repeats the dr4_ml_astro.py fit (5 astrometric parameters + theta_E along a fixed photometric
trajectory, per-transit AL positions, AGIS excess noise added in quadrature):
  1. with all transits, and without the transits near HJD 2458395.6;
  2. leaving out one scan at a time (a scan = the preceding- and following-FoV transits ~106.5 min apart);
  3. with a robust (Student-t, nu = 4) likelihood instead of dropping points;
and lists Gaia's own per-transit flags (blended, multipeak, processing flags, per-CCD G) for the suspect transits.

usage: python dr4_ml_astro_outliers.py epoch_astrometry_csv chain_csv epoch_photometry_csv [ndraw]
"""
import ast
import sys

import numpy as np
import pandas as pd

import dr4_ml_fit as M
import dr4_ml_astro as A

SID = 4042386316815947648
NS_PER_DAY = 86400e9
T_SUSPECT = 2458395.6 - 2455197.5          # Gaia days (TCB days since J2010.0)


def lit(s):
    return np.array(ast.literal_eval(str(s).replace("nan", "None").replace("NaN", "None").replace("true", "True")
                                     .replace("false", "False")), dtype=object)


def transit_flags(path):
    """Per-transit quality information, in the same order and with the same cuts as A.load_transits."""
    d = pd.read_csv(path); rows = []
    for _, r in d.iterrows():
        use = lit(r.used_by_agis_al); w = lit(r.centroid_pos_al); e = lit(r.centroid_pos_error_al)
        ok = np.array([u is True and w_ is not None and e_ is not None for u, w_, e_ in zip(use, w, e)])
        if ok.sum() < 3:
            continue
        ccdf = lit(r.ccd_proc_flags); gates = lit(r.gates)
        rows.append(dict(transit_id=int(r.transit_id), n_ccd=int(ok.sum()), g_transit=float(r.g_mag),
                         blended=bool(r.blended), multipeak=bool(r.multipeak), transit_proc_flags=int(r.transit_proc_flags),
                         transit_acq_flags=int(r.transit_acq_flags),
                         ccd_flags_nonzero=int(sum(1 for x in ccdf if x not in (None, 0))),
                         gated=int(sum(1 for x in gates if x not in (None, 0)))))
    return pd.DataFrame(rows)


def fit(tr, e, sel, p, conv, proto, robust=False):
    X = A.design(tr, A.shift_dir(tr, proto, p, conv))[sel]; y = tr.w.values[sel]; ee = e[sel]
    c, cov, chi = A.wls(X, y, ee)
    if robust:                                     # iteratively reweighted least squares, Student-t nu = 4
        for _ in range(50):
            r = (y - X @ c) / ee
            wgt = (4 + 1) / (4 + r ** 2)
            c, cov, chi = A.wls(X, y, ee / np.sqrt(wgt))
    return c, cov, chi, X


def main(astro_csv, chain_csv, phot_csv, ndraw=400):
    tr = A.load_transits(astro_csv)
    fl = transit_flags(astro_csv)
    tr = pd.concat([tr.reset_index(drop=True), fl.reset_index(drop=True)], axis=1)
    e = np.sqrt(tr.e.values ** 2 + tr.excess.values ** 2)
    ml = pd.read_csv(M.ML_TABLE).set_index("source_id"); row = ml.loc[SID]
    proto = lambda t: M.Event(SID, t, np.ones_like(t), np.ones_like(t), row.paczynski2_tmax, False)
    ch = pd.read_csv(chain_csv).values
    pbest = np.median(ch, axis=0)
    suspect = np.abs(tr.t.values - T_SUSPECT) < 1.0
    print(f"{len(tr)} transits; suspect (|t - {T_SUSPECT:.1f}| < 1 d): {suspect.sum()}  "
          f"(HJD {', '.join(f'{x + 2455197.5:.3f}' for x in tr.t.values[suspect])})")
    allsel = np.ones(len(tr), bool)

    # 1. all vs cleaned, every orientation convention
    print("\n1. theta_E (mas) at the median photometric trajectory, all four orientation conventions")
    res = {}
    for conv in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
        out = []
        for name, sel in (("all", allsel), ("without suspect", ~suspect)):
            c, cov, chi, X = fit(tr, e, sel, pbest, conv, proto)
            c0, _, chi0 = A.wls(A.design(tr)[sel], tr.w.values[sel], e[sel])
            out.append(f"{name}: {c[5]:+.2f} +- {np.sqrt(cov[5, 5]):.2f} (dchi2 vs none {chi0 - chi:4.1f}, chi2 {chi:5.1f}/{sel.sum() - 6})")
            res[(conv, name)] = (c[5], np.sqrt(cov[5, 5]), chi0 - chi)
        print(f"  conv {conv}:  " + " | ".join(out))
    conv = max(((1, 1), (1, -1), (-1, 1), (-1, -1)), key=lambda cv: res[(cv, "all")][2] if res[(cv, "all")][0] > 0 else -1e9)
    print(f"  convention adopted in the paper's sense (best with theta_E > 0, all transits): {conv}")

    # residuals of the suspect transits under the full fit
    c, cov, chi, X = fit(tr, e, allsel, pbest, conv, proto)
    r = (tr.w.values - X @ c) / e
    show = tr.assign(resid_sigma=r, resid_mas=tr.w.values - X @ c, err_mas=e, psi_deg=np.degrees(tr.psi.values) % 180,
                     hjd=tr.t.values + 2455197.5)
    cols = ["hjd", "psi_deg", "resid_mas", "err_mas", "resid_sigma", "n_ccd", "g_transit", "blended", "multipeak",
            "transit_proc_flags", "transit_acq_flags", "ccd_flags_nonzero", "gated"]
    pd.set_option("display.width", 250)
    print("\n   largest |residual| transits under the all-transit fit:")
    print(show.reindex(show.resid_sigma.abs().sort_values(ascending=False).index)[cols].head(8).round(3).to_string(index=False))

    # 2. leave one scan out
    scans = np.zeros(len(tr), int); k = 0; order = np.argsort(tr.t.values)
    for i, j in zip(order[:-1], order[1:]):
        if tr.t.values[j] - tr.t.values[i] > 0.2:
            k += 1
        scans[j] = k
    print(f"\n2. leave-one-scan-out ({scans.max() + 1} scans), convention {conv}:")
    jk = []
    for s in range(scans.max() + 1):
        sel = scans != s
        c, cov, chi, _ = fit(tr, e, sel, pbest, conv, proto)
        jk.append((s, tr.t.values[scans == s].mean() + 2455197.5, (scans == s).sum(), c[5], np.sqrt(cov[5, 5])))
    jk = pd.DataFrame(jk, columns=["scan", "hjd", "n", "theta_E", "sigma"])
    print(jk.sort_values("theta_E").round(3).to_string(index=False))

    # 3. robust likelihood on all transits
    c, cov, chi, _ = fit(tr, e, allsel, pbest, conv, proto, robust=True)
    print(f"\n3. Student-t (nu=4) fit, all transits: theta_E = {c[5]:+.2f} +- {np.sqrt(cov[5, 5]):.2f} mas")

    # 4. posterior over the photometric chain, cleaned data
    rng = np.random.default_rng(3); th = {}; piE = []
    for kk in rng.choice(len(ch), ndraw, replace=False):
        p = ch[kk]; piE.append(np.hypot(p[3], p[4]))
        for name, sel in (("all", allsel), ("clean", ~suspect)):
            cc, cv, chi, _ = fit(tr, e, sel, p, conv, proto)
            s = np.sqrt(cv[5, 5]) * np.sqrt(max(1.0, chi / (sel.sum() - 6)))
            th.setdefault(name, []).append(rng.normal(cc[5], s))
    piE = np.array(piE); q = lambda x: np.percentile(x, [2.3, 16, 50, 84, 97.7]).round(2)
    print("\n4. over the Gaia+KMTNet photometric chain:")
    for name in ("all", "clean"):
        t = np.array(th[name]); Mass = np.where(t > 0, t / (8.144 * piE), 0)
        print(f"  {name:6s}: theta_E {q(t)} mas; M {q(Mass)} Msun; P(M>3) = {np.mean(Mass > 3):.2f}, "
              f"P(theta_E > 0) = {np.mean(t > 0):.2f}")

    # photometry at the suspect epochs
    ph = pd.read_csv(phot_csv)
    tcol = [c for c in ph.columns if "time" in c.lower()][0]
    gcol = [c for c in ph.columns if c.lower() in ("g_mag", "mag", "g")][0]
    late = ph[(ph[tcol] > 2700) & (ph[tcol] < 3800)]
    near = ph[np.abs(ph[tcol] - T_SUSPECT) < 1.0]
    print(f"\nGaia G at the suspect epochs: {near[gcol].round(3).tolist()} vs median of 2017-2020 epochs "
          f"{late[gcol].median():.3f} (scatter {1.4826 * np.median(np.abs(late[gcol] - late[gcol].median())):.3f})")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 400)
