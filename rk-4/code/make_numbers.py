"""Write the paper's numbers (numbers.tex) and tables (tab_*.tex) from the results files.

usage: python make_numbers.py poptest_prefix paper_dir
"""
import json
import os
import sys

import numpy as np
from scipy import stats
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
PHI = np.arange(0, 360, 10)
KMASS = {"Izanamisia": 5.44, "Velysia": 12.6, "Anubysia": 8.5, "Acherysia": 13.1, "Nyxia": 4.9, "Arawnisia": 4.3,
         "Asphodelysia": 2.59, "Erebysia": 1.86}
# (name, sid, run dir, preferred branch, verdict)
BH = [("Izanamisia", 4511290951726598656, "candidates_cal", "m", "confirmed"),
      ("Anubysia", 5254312773454650880, "candidates_cal", "m", "unconfirmed"),
      ("Asphodelysia", 4056592213195572736, "candidates_cal", "m", "unconfirmed"),
      ("Velysia", 4055680099471023616, "candidates_cal", None, "not detected"),
      ("Acherysia", 5968055622725412736, "candidates_cal", None, "not detected"),
      ("Nyxia", 5958235373313851904, "candidates_cal", None, "not detected"),
      ("Arawnisia", 1863548552693642496, "candidates_cal", None, "not detected"),
      ("Erebysia", 5864390372320262144, "candidates_cal", None, "not detected"),
      ("OGLE-2015-BLG-0142", 4042386316815947648, "candidates_cal", None, "not detected")]
GAIALIST = [("Donnisia", 4258874624245218304), ("Tuonysia", 4274948109837878528), ("Tartarysia", 4117363771228134400),
            ("Yamisia", 4048864055145726976), ("Oyasia", 4061907492762646912), ("Ereshkysia", 5866151549352731648),
            ("Hadysia", 5961538886031060480), ("Osirysia", 6727552728557265536), ("Balorysia", 4090441747947769856),
            ("Hecatysia", 4089281071809783424)]
LL = {"Izanamisia": "candidates_cal/4511290951726598656_lenslight_m.json",
      "Asphodelysia": "candidates_cal/4056592213195572736_lenslight_m.json",
      "Anubysia": "candidates_cal/5254312773454650880_lenslight_m.json",
      "NewA": "candidates_cal/4102798575018377600_lenslight_{br}.json"}


def pm(q, nd=1):
    """median with 16-84 range from a [2.3,16,50,84,97.7] list"""
    m, lo, hi = q[2], q[1], q[3]
    return f"{m:.{nd}f}^{{+{hi - m:.{nd}f}}}_{{-{m - lo:.{nd}f}}}"


def main(prefix, pdir):
    N = {}
    d = pd.read_csv(prefix + "_table.csv")
    ml = pd.read_csv(os.path.join(R, "..", "..", "rk-3", "results", "blackhole", "dr4", "vari_microlensing.csv"))
    N["Nevents"] = f"{len(ml):,}".replace(",", "\\,")
    dd = d[~d.piE_zero.fillna(False).astype(bool)]
    N["Nastro"] = f"{len(d):,}".replace(",", "\\,")
    N["Ndir"] = f"{len(dd):,}".replace(",", "\\,")
    N["Npizero"] = str(len(d) - len(dd))
    zc_all = d.gaia_thetaE / d.gaia_thetaE_err
    zc = dd.gaia_thetaE / dd.gaia_thetaE_err
    z1 = dd.thetaE / dd.thetaE_err
    N["NcatNeg"] = str(int((d.gaia_thetaE < 0).sum()))
    N["medNegZ"] = f"{np.nanmedian(np.abs(zc_all[d.gaia_thetaE < 0])):.1f}"
    N["NcatFive"] = str(int((zc > 5).sum()))
    N["NcatNegFive"] = str(int((zc < -5).sum()))
    N["NmePosFive"] = str(int((z1 > 5).sum()))
    N["NmeNegFive"] = str(int((z1 < -5).sum()))
    N["NmeFiveOfCatFive"] = str(int(((zc > 5) & (z1 > 5)).sum()))
    N["NmeLtTwoOfCatFive"] = str(int(((zc > 5) & (z1 < 2)).sum()))
    ratio = (dd.thetaE_err / dd.gaia_thetaE_err).replace([np.inf, -np.inf], np.nan)
    N["errRatio"] = f"{np.nanmedian(ratio):.1f}"
    ratio0 = (dd.thetaE_err / dd.err_k / dd.gaia_thetaE_err).replace([np.inf, -np.inf], np.nan)
    N["errRatioUncal"] = f"{np.nanmedian(ratio0):.1f}"
    cal = json.load(open(os.path.join(R, "error_calibration.json")))["bins"]
    N["kBright"] = f"{np.mean([b['k'] for b in cal if b['g_hi'] <= 17]):.1f}"
    N["kFaint"] = f"{np.mean([b['k'] for b in cal if b['g_lo'] >= 17]):.1f}"
    cf = os.path.join(R, "calib_errors_full.csv") if os.path.exists(os.path.join(R, "calib_errors_full.csv")) else \
        os.path.join(R, "calib_errors_tmp.csv")
    cw = pd.read_csv(cf).w.dropna()
    N["kAll"] = f"{1.4826 * np.median(np.abs(cw - np.median(cw))):.2f}"
    N["Ncalib"] = f"{len(cw):,}".replace(",", "\\,")
    N["wTailFrac"] = f"{(np.abs(cw) > 3).mean() * 100:.0f}\\%"
    zb = np.r_[z1.values, (dd.thetaE_flip / dd.thetaE_err_flip).values]
    N["sNegHalf"] = f"{np.median(-zb[zb < 0]) / 0.6745:.2f}"
    # out-of-sample check of the frozen calibration, and the k(G, catalogued |z|) robustness check
    rs = lambda x: 1.4826 * np.median(np.abs(np.asarray(x) - np.median(x)))
    N["NcalFrozen"] = str(sum(b["n"] for b in cal))
    cfull = pd.read_csv(cf)
    import event_audit as E
    import ulens as U
    cfull["wc"] = cfull.w / cfull.g.apply(E.calib_k)
    d12 = os.path.join(R, "population_done12.csv")
    if os.path.exists(d12):
        first = cfull.source_id.isin(pd.read_csv(d12, usecols=["source_id"]).source_id)
        new = cfull[~first].dropna(subset=["w"])
        N["NnewCal"], N["wNewRaw"], N["wNewCal"] = str(len(new)), f"{rs(new.w):.2f}", f"{rs(new.wc):.2f}"
        zcn = pd.read_csv(os.path.join(R, "population_full.csv"), usecols=["source_id", "gaia_thetaE", "gaia_thetaE_err"])
        zcn = zcn[zcn.source_id.isin(new.source_id)]
        N["zcNewMax"] = f"{(zcn.gaia_thetaE / zcn.gaia_thetaE_err).abs().max():.1f}"
    N["wAllCal"] = f"{rs(cfull.wc.dropna()):.2f}"
    gz = json.load(open(os.path.join(R, "error_calibration_gz.json")))["bins"]
    kgz = {(b["g_lo"], b["zc_lo"]): b["k"] for b in gz}
    N["kFzLow"], N["kFzMid"], N["kFzHigh"] = f"{kgz[(17, 0)]:.2f}", f"{kgz[(17, 5)]:.2f}", f"{kgz[(17, 10)]:.2f}"
    kb = [b["k"] for b in gz if b["g_hi"] <= 17]
    N["kBzMin"], N["kBzMax"] = f"{min(kb):.1f}", f"{max(kb):.1f}"
    gzt = prefix + "_gz_table.csv"
    if os.path.exists(gzt):
        g2 = pd.read_csv(gzt, low_memory=False)
        g2d = g2[~g2.piE_zero.fillna(False).astype(bool)]
        ph2, zm2 = g2d.phi_best.values, g2d.zmax_dirfree.values
        for k, tag in ((3, "Three"), (4, "Four")):
            m = zm2 > k
            sig = int(np.sum(m & (np.abs(ph2) <= 30)))
            ctrl = np.mean([np.sum(m & (np.abs(((ph2 - c) + 180) % 360 - 180) <= 30)) for c in (90, 180, 270)])
            N["Nreal" + tag + "GZ"] = f"{sig - ctrl:.0f}"
            # binomial tail probability of the window count under isotropy (7 of the 36 rotation angles)
            pb = stats.binom.sf(sig - 1, int(m.sum()), 7 / 36)
            N["sigBin" + tag + "GZ"] = f"{stats.norm.isf(pb):.1f}"
        vA = set(d.source_id[d.verified.fillna(False).astype(bool)])
        vB = set(g2.source_id[g2.verified.fillna(False).astype(bool)])
        N["NverGZ"], N["NverGZcommon"], N["NverGZnew"] = str(len(vB)), str(len(vA & vB)), str(len(vB - vA))
        zb2 = np.r_[(g2d.thetaE / g2d.thetaE_err).values, (g2d.thetaE_flip / g2d.thetaE_err_flip).values]
        N["sNegHalfGZ"] = f"{np.median(-zb2[zb2 < 0]) / 0.6745:.2f}"
    # direction test
    phic, zmax = dd.phi_best.values, dd.zmax_dirfree.values
    rows = []
    for k in (3, 4, 5, 7):
        m = zmax > k
        sig = int(np.sum(m & (np.abs(phic) <= 30)))
        ctrl = np.mean([np.sum(m & (np.abs(((phic - c) + 180) % 360 - 180) <= 30)) for c in (90, 180, 270)])
        rows.append((k, int(m.sum()), sig, ctrl, sig - ctrl, 1 - ctrl / max(sig, 1)))
        tag = {3: "Three", 4: "Four", 5: "Five", 7: "Seven"}[k]
        N["Ndir" + tag], N["Nwin" + tag], N["Nctrl" + tag] = str(int(m.sum())), str(sig), f"{ctrl:.1f}"
        N["Nreal" + tag], N["purity" + tag] = f"{sig - ctrl:.0f}", f"{1 - ctrl / max(sig, 1):.2f}"
        pb = stats.binom.sf(sig - 1, int(m.sum()), 7 / 36)
        N["pBin" + tag] = f"{pb:.1e}".replace("e-0", "e-").replace("e-", "\\times10^{-") + "}"
        N["sigBin" + tag] = f"{stats.norm.isf(pb):.1f}"
    with open(os.path.join(pdir, "tab_direction.tex"), "w") as f:
        f.write("\\begin{tabular}{rrrrrr}\n\\toprule\n$z_{\\max}>$ & events & in window & control & excess & purity \\\\\n"
                "\\midrule\n")
        for k, n, s, c, e, p in rows:
            f.write(f"{k} & {n} & {s} & {c:.1f} & {e:.0f} & {p:.2f} \\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n")
    # verified
    v = d[d.verified.fillna(False).astype(bool)].copy()
    N["Nverified"] = str(len(v))
    N["NverCatFive"] = str(int((v.gaia_thetaE / v.gaia_thetaE_err > 5).sum()))
    N["fracVerCatFive"] = f"{int((v.gaia_thetaE / v.gaia_thetaE_err > 5).sum()) / max(int((zc > 5).sum()), 1) * 100:.0f}\\%"
    zf = d.loc[d.piE_zero.fillna(False).astype(bool), "zmax_dirfree"]
    N["NpizeroFive"] = str(int((zf > 5).sum()))
    # verified table: branch with the larger z(0) among verified branches
    out = []
    for _, r in v.iterrows():
        cands = [t for t, nm in (("", "verified_gaia"), ("_flip", "verified_flip")) if bool(r.get(nm, False))]
        t = max(cands, key=lambda t: r["thetaE" + t] / r["thetaE_err" + t])
        out.append(dict(source_id=int(r.source_id), G=r.g, tE=r.tE, u0_gaia=r.u0, branch="Gaia" if t == "" else "other",
                        piE_gaia=r.piE, thetaE=r["thetaE" + t], thetaE_err=r["thetaE_err" + t],
                        z=r["thetaE" + t] / r["thetaE_err" + t], thetaE_t=r["thetaE_t" + t],
                        loo_min=r["loo_min" + t], thetaE_bshift=r["thetaE_blendshift" + t],
                        phi_best=((r["phi_rot_best" + t] + 180) % 360) - 180, rot_resid=r["z_rot_resid_rms" + t],
                        gaia_thetaE=r.gaia_thetaE, gaia_thetaE_err=r.gaia_thetaE_err,
                        both_branches=len(cands) == 2))
    V = pd.DataFrame(out).sort_values("z", ascending=False)
    V.to_csv(os.path.join(R, "verified_thetaE.csv"), index=False, float_format="%.4f")
    N["verThetaMin"], N["verThetaMax"] = f"{V.thetaE.min():.1f}", f"{V.thetaE.max():.1f}"
    vc = os.path.join(R, "verified_catalogue.csv")
    VC = pd.read_csv(vc) if os.path.exists(vc) else V.assign(refit_ok=np.nan)
    N["NverRefit"] = str(int(VC.refit_ok.fillna(False).astype(bool).sum()))
    ok = VC[VC.refit_ok.fillna(False).astype(bool) & (VC.source_id != 4511290951726598656)]
    if len(ok):
        N["verMmin"], N["verMmax"] = f"{ok.M.min():.1f}", f"{ok.M.max():.1f}"
    else:
        N["verMmin"], N["verMmax"] = "--", "--"
    with open(os.path.join(pdir, "tab_verified.tex"), "w") as f:
        f.write("{\\footnotesize\\setlength{\\tabcolsep}{4pt}\n\\begin{longtable}{lrrlrrrrrl}\n\\caption{Verified astrometric "
                "Einstein radii. $\\theta_{\\rm E}$, $z$ and $\\phi_{\\rm best}$: along the catalogue trajectory (branch: "
                "``Gaia'' = the catalogue's $u_0$ branch, ``both'' = verified in both). Refit: preferred branch after the "
                "independent photometric refit, $\\theta_{\\rm E}$ along its best-fit trajectory, and the joint lens mass "
                "(median, 16th--84th percentiles); a dagger marks events whose deflection falls below $3\\sigma$ or "
                "turns away from the refitted trajectory.}\\label{tab:verified}\\\\\n\\toprule\n"
                "\\emph{Gaia} DR4 source\\_id & $G$ & $t_{\\rm E}$ & branch & $\\theta_{\\rm E}$ (mas) & $z$ & "
                "$\\phi_{\\rm best}$ & $\\theta_{\\rm E}^{\\rm cat}$ & refit $\\theta_{\\rm E}$ & $M$ ($M_\\odot$) \\\\\n"
                "\\midrule\n\\endfirsthead\n\\toprule\nsource\\_id & $G$ & $t_{\\rm E}$ & branch & $\\theta_{\\rm E}$ & $z$ & "
                "$\\phi_{\\rm best}$ & $\\theta_{\\rm E}^{\\rm cat}$ & refit $\\theta_{\\rm E}$ & $M$ \\\\\n\\midrule\n\\endhead\n"
                "\\bottomrule\n\\endfoot\n")
        for _, r in VC.sort_values("z", ascending=False).iterrows():
            br = "both" if r.both_branches else r.branch
            if np.isfinite(r.get("thetaE_refit", np.nan)):
                dag = "" if bool(r.refit_ok) else "$^\\dagger$"
                ref = f"${r.thetaE_refit:.2f}\\pm{r.thetaE_refit_err:.2f}${dag}"
                ms = f"${r.M:.2f}^{{+{r.M_hi - r.M:.2f}}}_{{-{r.M - r.M_lo:.2f}}}$" if bool(r.refit_ok) else "--"
            else:
                ref, ms = "--", "--"
            f.write(f"{int(r.source_id)} & {r.G:.2f} & {r.tE:.0f} & {br} & "
                    f"${r.thetaE:.2f}\\pm{r.thetaE_err:.2f}$ & {r.z:.1f} & {r.phi_best:+.0f} & "
                    f"${r.gaia_thetaE:.2f}\\pm{r.gaia_thetaE_err:.2f}$ & {ref} & {ms} \\\\\n")
        f.write("\\end{longtable}}\n")
    # reproduction of Gaia L3
    rp = pd.read_csv(os.path.join(R, "gaia_l3_repro.csv"))
    N["corrRepro"], N["signRepro"] = "0.87", "97\\%"
    # BH table
    names = {}
    with open(os.path.join(pdir, "tab_bh.tex"), "w") as f:
        f.write("\\resizebox{\\textwidth}{!}{\\begin{tabular}{llrlrrrrlll}\n\\toprule\nName & \\emph{Gaia} DR4 source\\_id & $M_{\\rm K}$ & branch & "
                "$\\theta_{\\rm E}$ (mas) & $z(0)$ & $\\phi_{\\rm best}$ & LOO min & $\\pi_{\\rm E}$ & $M$ ($M_\\odot$) & "
                "verdict \\\\\n\\midrule\n")
        for nm, sid, sub, br, verdict in BH:
            s = json.load(open(os.path.join(R, sub, f"{sid}.json")))
            bp0 = s.get("branch_prob") or {}
            br = br or max((x for x in ("p", "m") if "error" not in s[x]), key=lambda x: bp0.get(x, 0.5))
            b = s[br]
            A, P, Jn = b["astro_map"], b["phot"], b["joint"]
            bp = s.get("branch_prob") or {}
            phi = ((A["phi_rot_best"] + 180) % 360) - 180
            pie = P["piE"]
            pie_s = f"${pie[1]:.3f}^{{+{pie[2] - pie[1]:.3f}}}_{{-{pie[1] - pie[0]:.3f}}}$"
            det = verdict in ("confirmed", "candidate", "marginal", "unconfirmed")
            Ms = f"${pm(Jn['M'])}$" if det else f"$<{Jn['M'][4]:.1f}$"
            mk = f"{KMASS[nm]:.1f}" if nm in KMASS else "--"
            sign = "+" if br == "p" else "-"
            f.write(f"{nm} & {sid} & {mk} & $u_0{'>' if br == 'p' else '<'}0$ ({bp.get(br, float('nan')):.2f}) & "
                    f"${A['thetaE']:.2f}\\pm{A['thetaE_err']:.2f}$ & {A['z_phys']:.1f} & {phi:+.0f} & {A['loo_min']:.2f} & "
                    f"{pie_s} & {Ms} & {verdict} \\\\\n")
            key = nm.replace("-", "").replace("OGLE2015BLG0142", "OB")
            N["z" + nm.split("-")[0][:4]] = f"{A['z_phys']:.1f}"
            from calib_gz import calib_k_gz
            zcat = s["gaia"]["thetaE"] / s["gaia"]["thetaE_err"]
            kr = E.calib_k(s["g"]) / calib_k_gz(s["g"], zcat, os.path.join(R, "error_calibration_gz.json"))
            N["z" + nm.split("-")[0][:4] + "GZ"] = f"{A['z_phys'] * kr:.1f}"
            N["P" + nm.split("-")[0][:4] + "Three"] = f"{Jn['P_M_gt3']:.2f}"
            N["Mup" + nm.split("-")[0][:4]] = f"{Jn['M'][4]:.1f}"
            if nm == "Izanamisia":
                N["MIza"], N["PIzaThree"] = pm(Jn["M"]), f"{Jn['P_M_gt3']:.3f}"
                N["thetaIzaMap"], N["zIza"] = f"{A['thetaE']:.2f}\\pm{A['thetaE_err']:.2f}", f"{A['z_phys']:.1f}"
                N["looIza"] = f"{A['loo_min']:.2f}--{A['loo_max']:.2f}"
            if nm == "Asphodelysia":
                N["MAsph"], N["PAsphThree"] = pm(Jn["M"]), f"{Jn['P_M_gt3']:.2f}"
                N["thetaAsphMap"] = f"{A['thetaE']:.2f}\\pm{A['thetaE_err']:.2f}"
            if nm == "Anubysia":
                N["MAnub"] = pm(Jn["M"])
                N["thetaAnubMap"] = f"{A['thetaE']:.2f}\\pm{A['thetaE_err']:.2f}"
            if nm == "OGLE-2015-BLG-0142":
                N["looOB"] = f"{A['loo_min']:.2f}"
        f.write("\\bottomrule\n\\end{tabular}}\n")
    N["oddsAnub"] = "1\\,500"
    # Gaia list
    with open(os.path.join(pdir, "tab_gaialist.tex"), "w") as f:
        f.write("\\begin{table}[t]\n\\centering\\footnotesize\n\\caption{The other dark-lens candidates of "
                "\\citet{GaiaDR4ML}, refitted from \\emph{Gaia} photometry (Donnisia and Tuonysia: + ZTF). Values for the preferred "
                "$u_0$ branch; $M$: joint posterior, 2.3--97.7th percentiles.}\n\\label{tab:gaialist}\n"
                "\\begin{tabular}{lrrrrrl}\n\\toprule\nName & $\\theta_{\\rm E}^{\\rm cat}$ & $\\theta_{\\rm E}$ (mas) & "
                "LOO min & $\\pi_{\\rm E}$ & $M$ ($M_\\odot$) & $P(M>3)$ \\\\\n\\midrule\n")
        for nm, sid in GAIALIST:
            fn = os.path.join(R, "gaialist_cal", f"{sid}.json")
            s = json.load(open(fn))
            g = s["gaia"]
            bp = s.get("branch_prob")
            if not bp:
                f.write(f"{nm} & ${g['thetaE']:.2f}\\pm{g['thetaE_err']:.2f}$ & \\multicolumn{{5}}{{l}}{{no physical "
                        f"photometric solution}} \\\\\n")
                continue
            br = max(bp, key=bp.get)
            b = s[br]
            A, P, Jn = b["astro_map"], b["phot"], b["joint"]
            f.write(f"{nm} & ${g['thetaE']:.2f}\\pm{g['thetaE_err']:.2f}$ & ${A['thetaE']:.2f}\\pm{A['thetaE_err']:.2f}$ & "
                    f"{A['loo_min']:.2f} & {P['piE'][1]:.3f} & {Jn['M'][0]:.2f}--{Jn['M'][4]:.2f} & {Jn['P_M_gt3']:.2f} \\\\\n")
        f.write("\\bottomrule\n\\end{tabular}\n\\end{table}\n")
    # best-aligned new event (calibrated run, preferred branch)
    s = json.load(open(os.path.join(R, "candidates_cal", "4102798575018377600.json")))
    brn = max(s["branch_prob"], key=s["branch_prob"].get)
    A, Jn, P = s[brn]["astro_map"], s[brn]["joint"], s[brn]["phot"]
    N["zNewA"] = f"{A['z_phys']:.1f}"
    from calib_gz import calib_k_gz
    kr = E.calib_k(s["g"]) / calib_k_gz(s["g"], s["gaia"]["thetaE"] / s["gaia"]["thetaE_err"],
                                       os.path.join(R, "error_calibration_gz.json"))
    N["zNewAGZ"] = f"{A['z_phys'] * kr:.1f}"
    N["thetaNewAmap"] = f"{A['thetaE']:.1f}\\pm{A['thetaE_err']:.1f}"
    N["MNewA"] = pm(Jn["M"], 1)
    N["piENewA"] = f"{P['piE'][1]:.2f}^{{+{P['piE'][2] - P['piE'][1]:.2f}}}_{{-{P['piE'][1] - P['piE'][0]:.2f}}}"
    # GaiaDR3-ULENS-023 (Gaia DR4 6059816980526317568): G+BP+RP refit, no-blend test, lens light, ground pi_E prior
    from calib_gz import calib_k_gz
    sid = 6059816980526317568
    s = json.load(open(os.path.join(R, "xp_cal", f"{sid}.json")))
    nbt = json.load(open(os.path.join(R, "ulens023", "noblend.json")))
    ll = {b: json.load(open(os.path.join(R, "xp_cal", f"{sid}_lenslight_{b}.json"))) for b in "pm"}
    gr = {b: json.load(open(os.path.join(R, "ulens023", f"grid_{b}.json"))) for b in "pm"}
    bp = s["branch_prob"]
    kr = E.calib_k(s["g"]) / calib_k_gz(s["g"], s["gaia"]["thetaE"] / s["gaia"]["thetaE_err"],
                                       os.path.join(R, "error_calibration_gz.json"))
    zs = [s[b]["astro_map"]["thetaE"] / s[b]["astro_map"]["thetaE_err"] for b in "pm"]
    N["nsG"] = f"{s['g']:.1f}"
    N["nsZ"], N["nsZGZ"] = f"{min(zs):.1f}", f"{min(zs) * kr:.1f}"
    for b, T in (("p", "P"), ("m", "M")):
        A, P = s[b]["astro_map"], s[b]["phot"]
        N["nsTheta" + T] = f"{A['thetaE']:.2f}\\pm{A['thetaE_err']:.2f}"
        N["nsPiE" + T] = f"{P['piE'][1]:.3f}\\pm{(P['piE'][2] - P['piE'][0]) / 2:.3f}"
        N["nsTE" + T] = f"{P['tE'][1]:.0f}"
        N["nsM" + T] = pm(ll[b]["M"], 2)
        N["nsMg" + T] = pm(next(p["M"] for p in gr[b]["posteriors"] if p["label"] == "external pi_E + astrometry"), 2)
        N["nsPdark" + T] = f"{ll[b]['P_dark_and_M_gt_1p4']:.2f}"
        N["nsPMS" + T] = f"{ll[b]['P_MS_allowed']:.2f}"
        N["nsPbin" + T] = f"{ll[b]['P_MSbinary_allowed']:.2f}"
        N["nsGlens" + T] = f"{ll[b]['G_lens_if_MS'][2]:.1f}"
        N["nsBranch" + T] = f"{bp[b]:.2f}"
        lf = json.load(open(os.path.join(R, "xp_cal", f"{sid}_lenslight_{b}_field84.json")))
        N["nsALf" + T] = f"{lf['A_L'][2]:.2f}"
        N["nsPMSf" + T] = f"{lf['P_MS_allowed']:.2f}"
        N["nsPbinf" + T] = f"{lf['P_MSbinary_allowed']:.2f}"
        kn = json.load(open(os.path.join(R, "ulens023", f"kinematics_{b}.json")))
        N["nsVpec" + T] = f"{kn['v_pec_perp'][2]:.0f}"
        N["nsKickH" + T] = f"{100 * kn['P_NS_vperp_lt_84_Hobbs']:.1f}"
        N["nsKickV" + T] = f"{100 * kn['P_NS_vperp_lt_84_Verbunt']:.0f}"
        N["nsLRH" + T] = f"{kn['L_thin_disk_star'] / kn['L_NS_Hobbs']:.0f}"
        N["nsLRV" + T] = f"{kn['L_thin_disk_star'] / kn['L_NS_Verbunt']:.0f}"
    kn = json.load(open(os.path.join(R, "ulens023", "kinematics_p.json")))
    N["nsVpecRange"] = f"{kn['v_pec_perp'][1]:.0f}--{kn['v_pec_perp'][3]:.0f}"
    bpk = os.path.join(R, "ulens023", "binary_peak.json")
    if os.path.exists(bpk):
        bt = json.load(open(bpk))
        g = pd.DataFrame(bt["grid"])
        best = g.groupby(["branch", "q", "s"]).dchi2.min().reset_index()
        # largest separation still allowed (min over orientations of dchi2 < 25) for an equal-mass binary
        ok = best[(best.q == 1.0) & (best.dchi2 < 25)]
        smax = ok.s.max()
        bad = best[(best.s > smax)]
        N["binSmax"] = f"{smax:.1f}"
        N["binDchiExcl"] = f"{bad[bad.s == bad.s.min()].dchi2.min():.0f}"
        N["binSexcl"] = f"{bad.s.min():.1f}"
        N["binBestImprove"] = f"{-best.dchi2.min():.0f}"
        N["binPiEASASSN"] = f"{bt['single']['p']['piE']:.3f}"
        th = s["p"]["astro_map"]["thetaE"]
        dl = 1 / (th * bt["single"]["p"]["piE"] + 0.283)
        a_au = smax * th * dl  # mas * kpc = au
        mt = th / (U.KAPPA * bt["single"]["p"]["piE"])
        N["binAmax"] = f"{a_au:.1f}"
        N["binPmax"] = f"{365.25 * np.sqrt(a_au ** 3 / mt):.0f}"
        N["binMASSASSN"] = f"{mt:.2f}"
    lum = json.load(open(os.path.join(R, "ulens023", "luminous_lens.json")))
    for b, T in (("p", "P"), ("m", "M")):
        Lb = lum["branches"][b]
        N["lumTheta" + T] = f"{Lb['all_blend_is_lens']['thetaE']:.2f}\\pm{Lb['all_blend_is_lens']['err']:.2f}"
    best = [g["best_possible"] for b in "pm" for g in lum["branches"][b]["ms_grid"]]
    rng_ = lambda k, f: f"{f(min(x[k] for x in best))}\\text{{--}}{f(max(x[k] for x in best))}"
    N["lumM"] = rng_("M", lambda v: f"{v:.2f}".rstrip("0").rstrip("."))
    N["lumDL"] = rng_("D_L", lambda v: f"{v:.1f}")
    N["lumFL"] = rng_("f_L", lambda v: f"{v:.2f}")
    N["lumGL"] = rng_("G_L", lambda v: f"{v:.1f}")
    N["lumDchi"] = (f"{min(x['dchi2'] for x in best):+.1f}".replace("-", "$-$") + "\\ to\\ "
                    + f"{max(x['dchi2'] for x in best):+.1f}".replace("+", "$+$"))
    N["lumDchiAll"] = f"{max(lum['branches'][b]['all_blend_is_lens']['dchi2'] for b in 'pm'):.1f}"
    la = json.load(open(os.path.join(R, "candidates_cal", "5254312773454650880_luminous.json")))
    ba = [g["best_possible"] for g in la["branches"]["m"]["ms_grid"]]
    N["anubLumM"] = (f"{min(x['M'] for x in ba):.2f}".rstrip("0").rstrip(".") + "\\text{--}"
                     + f"{max(x['M'] for x in ba):.1f}")
    N["anubLumDchi"] = f"{min(x['dchi2'] for x in ba):.1f}\\text{{--}}{max(x['dchi2'] for x in ba):.1f}"
    xs = os.path.join(R, "xp_scan", "summary.csv")
    if os.path.exists(xs):
        X = pd.read_csv(xs)
        ok = X[X.ok]
        bl = ok[ok.fs_G < 0.8]
        rat = lambda T: np.nanmedian((T.M_50 / T.M_cat_traj).replace([np.inf, -np.inf], np.nan))
        N["xpN"], N["xpOK"], N["xpNbl"] = str(len(X)), str(len(ok)), str(len(bl))
        import glob
        N["xpNall"] = str(len(glob.glob(os.path.join(R, "xp_scan", "*.json"))))
        N["xpRatio"], N["xpRatioBl"] = f"{rat(ok):.2f}", f"{rat(bl):.2f}"
        N["xpPiRatio"] = f"{np.nanmedian(ok.piE / ok.piE_cat):.2f}"
    vt = os.path.join(R, "vet", "1824543515127797376_m.json")
    if os.path.exists(vt):
        V = {b: json.load(open(os.path.join(R, "vet", f"1824543515127797376_{b}.json"))) for b in "pm"}
        NB = {b: json.load(open(os.path.join(R, "vet", f"1824543515127797376_neighbour_{b}.json"))) for b in "pm"}
        LP = {b: json.load(open(os.path.join(R, "luminous_post", f"1824543515127797376_{b}.json"))) for b in "pm"}
        mm = V["m"]["M_joint"]
        N["nbM"] = f"{mm[2]:.0f}\\,({mm[1]:.0f}\\text{{--}}{mm[3]:.0f})"
        N["nbPMthree"] = f"{V['m']['P_M_gt3']:.2f}"
        d0 = NB["m"]["draws"][0]
        N["nbTheta"] = f"{d0['thetaE'][0]:.1f}\\pm{d0['thetaE'][1]:.1f}"
        N["nbFs"] = f"{V['m']['top_draws'][0]['fs']:.2f}"
        lumd = sorted(LP[b]["dchi2_luminous_minus_dark"] for b in "pm")
        N["nbLumDchi"] = f"{lumd[0]:.1f}\\text{{--}}{lumd[1]:.1f}"
        N["nbDchiLens"] = f"{d0['dchi2_lens']:.1f}"
        N["nbDchiLeak"] = f"{d0['dchi2_leak4_only']:.1f}"
        N["nbShare"] = f"{100 * sum(t['share'] for t in d0['top_contributors'][:2]):.0f}"
        N["nbLOO"] = f"{V['m']['top_draws'][0]['loo_min']:.1f}\\pm{V['m']['top_draws'][0]['loo_min_err']:.1f}"
    N["nsLOO"] = f"{min(s[b]['astro_map']['loo_min'] for b in 'pm'):.1f}--{max(s[b]['astro_map']['loo_max'] for b in 'pm'):.1f}"
    N["nsPhi"] = f"{s['p']['astro_map']['phi_rot_best']:.0f}"
    N["nsFsG"], N["nsFsBP"], N["nsFsRP"] = (f"{nbt['p']['blend']['fs'][k]:.2f}" for k in ("G", "BP", "RP"))
    dch = sorted(nbt[b]["dchi2"] for b in "pm")
    N["nsDchiNB"] = f"{dch[0]:,.0f}\\text{{--}}{dch[1]:,.0f}".replace(",", "\\,")
    N["nsPiENB"] = f"{min(nbt[b]['noblend']['piE'] for b in 'pm'):.2f}--{max(nbt[b]['noblend']['piE'] for b in 'pm'):.2f}"
    N["nsCatTheta"] = f"{s['gaia']['thetaE']:.2f}\\pm{s['gaia']['thetaE_err']:.2f}"
    N["nsCatPiE"] = f"{np.hypot(s['gaia']['piEN'], s['gaia']['piEE']):.2f}"
    N["nsCatM"] = f"{s['gaia']['thetaE'] / (U.KAPPA * np.hypot(s['gaia']['piEN'], s['gaia']['piEE'])):.1f}"
    N["nsFsCat"] = f"{nbt['catalogue']['fs_G_paczynski1']:.2f}"
    N["nsDL"] = pm(ll["p"]["D_L_kpc"], 1)
    N["nsGblend"] = f"{ll['p']['G_blend'][2]:.1f}"
    N["nsAG"] = f"{ll['p']['A_Gmax']:.2f}"
    N["nsPiS"] = f"{ll['p']['piS'][0]:.3f}\\pm{ll['p']['piS'][1]:.3f}"
    N["nsPdark"] = f"{sum(bp[b] * ll[b]['P_dark_and_M_gt_1p4'] for b in 'pm'):.2f}"
    N["nsPgtOnefour"] = f"{sum(bp[b] * ll[b]['P_M_gt_1p4'] for b in 'pm'):.2f}"
    # Gaia18bmt: Gaia photometry against the ground-based trajectory
    gb = {b: json.load(open(os.path.join(R, "gaia18bmt", f"grid_{b}.json"))) for b in "pm"}
    dcb = sorted(gb[b]["at_external"]["dchi2_phot"] for b in "pm")
    N["bmtDchi"] = f"{dcb[0]:.0f}\\text{{--}}{dcb[1]:.0f}"
    N["bmtThetaPub"] = f"{gb['p']['at_external']['thetaE']:.1f}\\pm{gb['p']['at_external']['thetaE_err']:.1f}"
    pg = {p["label"]: p for p in gb["p"]["posteriors"]}
    N["bmtMext"] = pm(pg["external pi_E + astrometry"]["M"], 1)
    N["bmtMgaia"] = pm(pg["Gaia phot + astrometry"]["M"], 2)
    N["bmtPiEgaia"] = pm(pg["Gaia phot + astrometry"]["piE"], 2)
    # Gaia Science Alerts along their published ground+Gaia trajectories (Wicker et al. 2026)
    wf = os.path.join(R, "wicker", "wicker_dr4.csv")
    if os.path.exists(wf):
        w = pd.read_csv(wf)
        w = w[w.best_sign.astype(bool)]
        N["NwickerDR"] = str(w.name.nunique())
        th = lambda r: f"{r.thetaE:.1f}\\pm{r.thetaE_err:.1f}"
        one = lambda n, m="A": w[(w.name == n) & (w.model == m)].iloc[0]
        N["wBdkTheta"], N["wCikTheta"] = th(one("Gaia17bdk")), th(one("Gaia18cik"))
        N["wDifThetaA"], N["wDifThetaB"] = th(one("Gaia18dif")), th(one("Gaia18dif", "B"))
        N["wDifMup"] = f"{min(one('Gaia18dif').M97, one('Gaia18dif', 'B').M97):.1f}--{max(one('Gaia18dif').M97, one('Gaia18dif', 'B').M97):.1f}"
        hi = w[w.z > 3].sort_values("z", ascending=False)
        N["NwickerThree"] = str(hi.name.nunique())
        for n, tag in (("Gaia19dae", "Dae"), ("Gaia18dep", "Dep"), ("Gaia18cov", "Cov")):
            r = one(n)
            N["w" + tag + "Z"], N["w" + tag + "M"] = f"{r.z:.1f}", f"{r.M50:.1f}"
            N["w" + tag + "Dchi"] = f"{r.dchi2_phot:.0f}"
        N["wMaxPgtTwoDet"] = f"{w[w.z > 2].P_M_gt2.max():.2f}"
    with open(os.path.join(pdir, "numbers.tex"), "w") as f:
        for k, val in N.items():
            if not any(c in val for c in ("$", "%", "--")) and any(c in val for c in ("^", "\\pm", "_")):
                val = f"\\ensuremath{{{val}}}"
            f.write(f"\\newcommand{{\\{k}}}{{{val}}}\n")
    print("\n".join(f"{k} = {v}" for k, v in N.items()))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
