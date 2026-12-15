"""Resolve the Riess+2021 MW Cepheids by name (Sesame, CfA mirror), find their Gaia DR3 source by cone,
then their Gaia DR4 counterparts via gaiadr4.dr3_neighbourhood; pull DR4 gaia_source and
bright_source_astrometry rows.  Output: data/cepheids/mw_cepheids_gaia.csv
"""
import re, subprocess, sys, time, urllib.parse
import numpy as np, pandas as pd
from dr4_tap import query

D = "../data/cepheids/"
cep = pd.read_csv(D + "riess2021_mw_cepheids.csv")

def simbad_name(n):
    m = re.match(r"^V0*(\d+)-(\w+)$", n) or re.match(r"^V-(\d+)-(\w+)$", n)
    if m:
        return f"V{int(m.group(1))} {m.group(2).capitalize()}"
    a, b = n.split("-")
    return f"{a} {b.capitalize()}"

def sesame(name):
    url = "https://vizier.cfa.harvard.edu/viz-bin/nph-sesame/-oI/SNV?" + urllib.parse.quote(name)
    for k in range(4):
        out = subprocess.run(["curl", "-s", "-L", "-m", "40", url], capture_output=True, text=True).stdout
        m = re.search(r"%J\s+([\d.]+)\s+([+-][\d.]+)", out)
        if m:
            gid = re.search(r"%I Gaia DR3 (\d+)", out)
            return float(m.group(1)), float(m.group(2)), (int(gid.group(1)) if gid else None)
        time.sleep(2)
    return np.nan, np.nan, None

rows = []
for n in cep.name:
    sn = "V* " + simbad_name(n)
    ra, de, gid = sesame(sn)
    rows.append(dict(name=n, simbad=sn, ra2000=ra, dec2000=de, dr3_id_simbad=gid))
    print(n, sn, ra, de, gid, flush=True)
pos = pd.DataFrame(rows)
pos.to_csv(D + "mw_cepheids_positions.csv", index=False)
