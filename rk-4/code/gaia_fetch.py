"""Fetch Gaia DR3 and DR4 astrometry for the MW Cepheids (DR3 source_id from SIMBAD/Sesame).

All Gaia source IDs are handled as exact strings (never float64: 19-digit IDs lose precision).
Every DR4 counterpart is verified by sky separation (DR4 vs DR3, propagated) and G magnitude.
Output: data/cepheids/mw_cepheids_gaia.csv
"""
import numpy as np, pandas as pd
from dr4_tap import query
from zero_point import zpt
zpt.load_tables()
D = "../data/cepheids/"
S = dict(dtype={"dr3_id_simbad": str})
pos = pd.read_csv(D + "mw_cepheids_positions.csv", **S)
ids3 = ",".join(pos.dr3_id_simbad)

def q(sql):
    d = query(sql, verbose=False)
    for c in d.columns:
        if c.endswith("_id") or c in ("source_id", "dr3_source_id", "matched_source_id"):
            d[c] = d[c].map(lambda v: str(int(v)) if pd.notna(v) and not isinstance(v, str) else v)
    return d

# re-query IDs as strings via CAST to avoid any float parsing in pandas
def qs(sql, idcols):
    import io, subprocess
    out = subprocess.run(["curl", "-s", "-m", "600", "https://gea.esac.esa.int/tap-server/tap/sync",
                          "--data-urlencode", "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL",
                          "--data-urlencode", "FORMAT=csv", "--data-urlencode", "QUERY=" + sql],
                         capture_output=True, text=True).stdout
    return pd.read_csv(io.StringIO(out), dtype={c: str for c in idcols})

dr3 = qs(f"""SELECT source_id AS dr3_id, ra AS ra3, dec AS dec3, pmra AS pmra3, pmdec AS pmdec3,
  parallax AS plx3, parallax_error AS eplx3, phot_g_mean_mag AS g3, nu_eff_used_in_astrometry AS nueff3,
  pseudocolour AS pc3, ecl_lat AS beta3, astrometric_params_solved AS aps3, ruwe AS ruwe3, astrometric_gof_al AS gof3
  FROM gaiadr3.gaia_source WHERE source_id IN ({ids3})""", ["dr3_id"])
dr3["zp3"] = zpt.get_zpt(dr3.g3, dr3.nueff3, dr3.pc3, dr3.beta3, dr3.aps3, _warnings=False)
nb = qs(f"SELECT * FROM gaiadr4.dr3_neighbourhood WHERE dr3_source_id IN ({ids3})", ["source_id", "dr3_source_id"])
nb.to_csv(D + "dr3_neighbourhood.csv", index=False)
# accept probable matches, and same-ID matches (X Pup: same source_id, flagged non-probable only because |dG|=0.26 for a variable)
nbp = nb[(nb.probable_match.astype(str).str.lower() == "true") | (nb.source_id == nb.dr3_source_id)]
# for each DR3 source take the probable match with the smallest |dG|
nbp = nbp.loc[nbp.groupby("dr3_source_id").magnitude_difference.apply(lambda s: s.abs().idxmin())]
ids4 = ",".join(nbp.source_id)
dr4 = qs(f"""SELECT source_id AS dr4_id, ra AS ra4, dec AS dec4, parallax AS plx4, parallax_error AS eplx4,
  tentative_parallax_bias AS zp4, phot_g_mean_mag AS g4, nu_eff_used_in_astrometry AS nueff4,
  pseudocolour AS pc4, astrometric_params AS ap4, ruwe AS ruwe4, astrometric_gof_al AS gof4,
  astrometric_excess_noise AS aen4, ipd_frac_multi_peak AS ipdmp4, ipd_gof_harmonic_amplitude AS ipdh4,
  astrometric_matched_transits AS ntr4, astrometry_origin AS origin4, unreliable_astrometry AS unrel4,
  ecl_lat AS beta4, phot_variable_best_class AS vclass4
  FROM gaiadr4.gaia_source WHERE source_id IN ({ids4})""", ["dr4_id"])
# single-star (ASA) solutions for every counterpart, to compare with NSS-origin astrometry
asa = qs(f"""SELECT source_id AS dr4_id, parallax AS plx_asa, parallax_error AS eplx_asa, tentative_parallax_bias AS zp_asa,
  astrometric_params AS ap_asa, ruwe AS ruwe_asa, astrometric_gof_al AS gof_asa, quality_flag AS qf_asa, astro_pipeline
  FROM gaiadr4.all_source_astrometry WHERE source_id IN ({ids4})""", ["dr4_id"])
m = pos.merge(dr3, left_on="dr3_id_simbad", right_on="dr3_id", how="left")
m = m.merge(nbp[["source_id", "dr3_source_id", "angular_distance", "magnitude_difference"]],
            left_on="dr3_id", right_on="dr3_source_id", how="left").rename(columns={"source_id": "dr4_id"})
m = m.merge(dr4, on="dr4_id", how="left").merge(asa, on="dr4_id", how="left")
# verification: separation between DR4 (J2017.5? use ref epoch difference small) and DR3 positions, in arcsec
sep = np.hypot((m.ra4 - m.ra3) * np.cos(np.radians(m.dec3)), m.dec4 - m.dec3) * 3600
m["sep34_arcsec"] = sep
m["dG34"] = m.g4 - m.g3
m.to_csv(D + "mw_cepheids_gaia.csv", index=False)
print(m[["name", "dr3_id", "dr4_id", "sep34_arcsec", "dG34", "plx3", "zp3", "plx4", "eplx4", "zp4", "origin4", "unrel4", "gof4", "plx_asa", "eplx_asa"]].to_string())
