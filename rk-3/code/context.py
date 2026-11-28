"""Catalogue context for candidate hosts: TIC row (MAST), Gaia DR3 match, RUWE, variability class,
Gaia DR3 eclipsing-binary entry, and neighbours within 2 arcmin brighter than G_target + 6.
Usage: python context.py TIC [TIC ...] > out.json"""
import io, sys, json, time
import numpy as np
import pandas as pd
import requests

MAST = "https://mast.stsci.edu/api/v0/invoke"
ARI = "https://gaia.ari.uni-heidelberg.de/tap/sync"


def mast(req):
    for a in range(4):
        try:
            return requests.post(MAST, data={"request": json.dumps(req)}, timeout=120).json()
        except Exception:
            time.sleep(5 * (a + 1))


def tap(q):
    r = requests.post(ARI, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=120)
    return pd.read_csv(io.StringIO(r.text))


def tic_row(tic):
    d = mast({"service": "Mast.Catalogs.Filtered.Tic", "format": "json", "params": {
        "columns": "ID,ra,dec,pmRA,pmDEC,Tmag,Teff,rad,mass,d,contratio,GAIA,objType,lumclass,disposition,duplicate_id,logg,rho,lum,plx,e_plx,Jmag,Kmag",
        "filters": [{"paramName": "ID", "values": [str(tic)]}]}})
    return d["data"][0] if d and d.get("data") else {}


def main():
    out = {}
    for tic in map(int, sys.argv[1:]):
        r = tic_row(tic); info = {"tic": r}
        try:
            g = tap(f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, parallax, ruwe, phot_variable_flag, non_single_star, "
                    f"radial_velocity, rv_amplitude_robust FROM gaiadr3.gaia_source WHERE "
                    f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {r['ra']}, {r['dec']}, {120/3600}))")
            g["sep"] = np.hypot((g.ra - r["ra"]) * np.cos(np.radians(r["dec"])), g.dec - r["dec"]) * 3600
            g = g.sort_values("sep")
            # target: brightest within 5 arcsec (positions differ by proper motion since J2000)
            near = g[g.sep < 6]
            tgt = near.sort_values("phot_g_mean_mag").iloc[0] if len(near) else None
            info["gaia_target"] = tgt.to_dict() if tgt is not None else None
            if tgt is not None:
                g0 = tgt.phot_g_mean_mag
                nb = g[(g.source_id != tgt.source_id) & (g.phot_g_mean_mag < g0 + 6)]
                info["neighbours"] = nb[["source_id", "sep", "phot_g_mean_mag", "bp_rp", "parallax", "ruwe"]].head(15).to_dict("records")
                ids = ",".join(str(x) for x in g.source_id)
                eb = tap(f"SELECT source_id, frequency, global_ranking, model_type FROM gaiadr3.vari_eclipsing_binary WHERE source_id IN ({ids})")
                info["gaia_eb_within_2arcmin"] = eb.to_dict("records")
                vc = tap(f"SELECT source_id, best_class_name, best_class_score FROM gaiadr3.vari_classifier_result WHERE source_id IN ({ids})")
                info["gaia_vari_class_within_2arcmin"] = vc.to_dict("records")
                ap = tap(f"SELECT source_id, teff_gspphot, logg_gspphot, mh_gspphot, mass_flame, radius_flame FROM gaiadr3.astrophysical_parameters WHERE source_id = {tgt.source_id}")
                info["gaia_ap"] = ap.to_dict("records")
        except Exception as exc:
            info["gaia_error"] = repr(exc)
        out[tic] = info
    print(json.dumps(out, indent=1, default=lambda x: None if isinstance(x, float) and np.isnan(x) else str(x)))


if __name__ == "__main__":
    main()
