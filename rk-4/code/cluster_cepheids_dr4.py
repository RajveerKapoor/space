"""DR4 parallaxes of the 17 cluster Cepheids themselves; bright-vs-faint parallax offset test.

Delta_i = pi_Cepheid(DR4, debiased) - pi_cluster(DR4, debiased, G~15-17 members).
A residual bright-star offset in DR4 tentative_parallax_bias shows up as mean(Delta) != 0,
independent of any period-luminosity relation.
"""
import re, subprocess, urllib.parse, io
import numpy as np, pandas as pd
from cluster_dr4 import tap, D

cl = pd.read_csv(D + "clusters_dr4.csv")
rows = []
for _, r in cl.iterrows():
    a, b = re.match(r"^(V?\d*[A-Z]*)-?(\w+)$", r.cepheid.replace("V340-NOR", "V340-NOR")).groups() if False else (None, None)
    nm = r.cepheid
    m = re.match(r"^V(\d+)-(\w+)$", nm)
    sname = f"V* V{m.group(1)} {m.group(2).capitalize()}" if m else "V* " + nm.split("-")[0] + " " + nm.split("-")[1].capitalize()
    url = "https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/SNV?" + urllib.parse.quote(sname)
    out = subprocess.run(["curl", "-s", "-L", "-m", "40", url], capture_output=True, text=True).stdout
    mm = re.search(r"%J\s+([\d.]+)\s+([+-][\d.]+)", out)
    gid = re.search(r"%I Gaia DR3 (\d+)", out)
    ra, de = float(mm.group(1)), float(mm.group(2))
    q = f"""SELECT source_id, parallax, parallax_error, tentative_parallax_bias AS zpb, phot_g_mean_mag AS g, ruwe,
        astrometric_params AS ap, astrometric_gof_al AS gof, astrometry_origin AS origin, pmra, pmdec,
        DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{ra},{de}))*3600 AS sep
        FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{3/3600}))
        AND phot_g_mean_mag < 13"""
    s = tap(q).sort_values("g").head(1)
    s = s.iloc[0] if len(s) else None
    dr3 = gid.group(1) if gid else None
    row = dict(cepheid=nm, simbad=sname, dr3_id=dr3)
    if s is not None:
        same = (dr3 is not None) and (str(s.source_id) == dr3)
        row.update(dr4_id=str(s.source_id), same_id=same, g=s.g, sep=s.sep, plx=s.parallax, eplx=s.parallax_error,
                   zpb=s.zpb, ruwe=s.ruwe, ap=s.ap, gof=s.gof, origin=s.origin, pmra=s.pmra, pmdec=s.pmdec)
    rows.append(row)
    print(row, flush=True)
cc = pd.DataFrame(rows)
cc.to_csv(D + "cluster_cepheids_dr4.csv", index=False)
