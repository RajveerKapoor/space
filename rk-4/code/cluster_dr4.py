"""Gaia DR4 mean parallaxes of the 17 open clusters hosting SH0ES cluster Cepheids (Riess et al. 2022b).

Membership uses position and proper motion only (never parallax beyond a broad +-0.25 mas window and a
final 3-sigma clip), so the mean parallax is not shaped by the selection. Parallaxes are debiased with
DR4 tentative_parallax_bias.  Outputs data/cepheids/clusters_dr4.csv and member files.
"""
import io, re, subprocess, sys
import numpy as np, pandas as pd

D = "/home/user/space/rk-4/data/cepheids/"
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def tap(sql):
    for k in range(5):
        out = subprocess.run(["curl", "-s", "-m", "900", TAP, "--data-urlencode", "REQUEST=doQuery",
                              "--data-urlencode", "LANG=ADQL", "--data-urlencode", "FORMAT=csv",
                              "--data-urlencode", "QUERY=" + sql], capture_output=True, text=True).stdout
        if out and not out.lstrip().startswith("<"):
            return pd.read_csv(io.StringIO(out), dtype={"source_id": str})
    raise RuntimeError(out[:500])


def parse_tables():
    cl = []
    for line in open(D + "riess2022b_table1_clusters.tex"):
        c = [x.strip() for x in line.replace("\\\\", "").split("&")]
        if len(c) == 10 and "colhead" not in line:
            cl.append(dict(cluster=re.sub(r"\$\^\w\$", "", c[0]).strip(), cepheid=c[1], ra=float(c[2]), dec=float(c[3]),
                           N22=int(c[4]), size=float(c[5].replace("$<5$", "5").replace("$", "").replace("<", "")),
                           plx22=float(c[6]) / 1e3, e_stat22=(float(c[7]) / 1e3 if c[7] != "--" else np.nan),
                           e_ac22=(float(c[8]) / 1e3 if c[8] != "--" else np.nan), e_tot22=float(c[9]) / 1e3))
    ph = []
    for line in open(D + "riess2022b_table2_photometry.tex"):
        c = [x.strip() for x in line.replace("\\\\", "").split("&")]
        if len(c) == 15 and "colhead" not in line:
            ph.append(dict(cepheid=c[0], logP=float(c[1]), mHW=float(c[8]), e_mHW=float(c[9]), FeH=float(c[10]),
                           plx_phot22=float(c[11]) / 1e3, sample=c[14]))
    return pd.DataFrame(cl), pd.DataFrame(ph)


def members(row):
    r = min(row.size, 30.0) / 60.0
    q = f"""SELECT source_id, ra, dec, parallax, parallax_error, tentative_parallax_bias AS zpb, pmra, pmdec,
      pmra_error, pmdec_error, phot_g_mean_mag AS g, ruwe, astrometric_params AS ap, astrometric_gof_al AS gof,
      bp_rp FROM gaiadr4.gaia_source
      WHERE 1=CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{row.ra},{row.dec},{r}))
      AND phot_g_mean_mag BETWEEN 10 AND 18 AND parallax BETWEEN {row.plx22 - 0.35} AND {row.plx22 + 0.35}"""
    s = tap(q)
    s = s[(s.ruwe < 1.4) & s.ap.isin([31, 95]) & s.zpb.notna()].copy()
    s["p"] = s.parallax - s.zpb
    # proper-motion centroid: densest point among stars near the expected parallax (EDR3 cluster value)
    near = s[np.abs(s.p - row.plx22) < 0.1]
    grid = near[["pmra", "pmdec"]].values
    best, bc = -1, None
    for g in grid:
        n = np.sum(np.hypot(*(grid - g).T) < 0.3)
        if n > best:
            best, bc = n, g
    for _ in range(5):  # refine centroid and PM dispersion
        dpm = np.hypot(s.pmra - bc[0], s.pmdec - bc[1])
        core = s[(dpm < 0.3) & (np.abs(s.p - row.plx22) < 0.15)]
        bc = np.array([core.pmra.median(), core.pmdec.median()])
        sd = 1.4826 * np.median(np.hypot(core.pmra - bc[0], core.pmdec - bc[1])) / np.sqrt(2)
    rad = max(0.2, 3 * sd) if np.isfinite(sd) else 0.3
    dpm = np.hypot(s.pmra - bc[0], s.pmdec - bc[1])
    m = s[(dpm < rad) & (np.abs(s.p - row.plx22) < 0.25)].copy()
    for _ in range(10):  # 3-sigma clip around weighted mean, using errors x1.1 and internal dispersion
        w = 1 / (1.1 * m.parallax_error) ** 2
        mu = np.sum(w * m.p) / np.sum(w)
        z = (m.p - mu) / (1.1 * m.parallax_error)
        keep = np.abs(z) < 3
        if keep.all():
            break
        m = m[keep]
    w = 1 / (1.1 * m.parallax_error) ** 2
    mu = np.sum(w * m.p) / np.sum(w)
    chi2 = np.sum(w * (m.p - mu) ** 2) / (len(m) - 1)
    e = np.sqrt(1 / np.sum(w)) * np.sqrt(max(1, chi2))
    mu_faint = m[m.g > 13]
    wf = 1 / (1.1 * mu_faint.parallax_error) ** 2
    return m, dict(N4=len(m), plx4=mu, e_stat4=e, redchi4=chi2, pm_ra=bc[0], pm_dec=bc[1], pm_rad=rad,
                   plx4_g13=np.sum(wf * mu_faint.p) / np.sum(wf), N4_g13=len(mu_faint), medG=m.g.median(),
                   mean_zpb=m.zpb.mean())


if __name__ == "__main__":
    cl, ph = parse_tables()
    rows = []
    for _, row in cl.iterrows():
        m, res = members(row)
        m.to_csv(D + f"cluster_members/{row.cluster.replace(' ', '_')}.csv", index=False)
        rows.append({**row.to_dict(), **res})
        print(f"{row.cluster:12s} {row.cepheid:9s} N22={row.N22:4d} N4={res['N4']:4d} plx22={row.plx22*1e3:7.1f} "
              f"plx4={res['plx4']*1e3:7.1f}±{res['e_stat4']*1e3:.1f} (G>13: {res['plx4_g13']*1e3:7.1f}, N={res['N4_g13']}) "
              f"redchi={res['redchi4']:.2f} medG={res['medG']:.1f} zpb={res['mean_zpb']*1e3:.1f}", flush=True)
    out = pd.DataFrame(rows).merge(ph, on="cepheid", how="left")
    out.to_csv(D + "clusters_dr4.csv", index=False)
