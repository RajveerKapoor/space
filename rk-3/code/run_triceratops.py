"""Statistical validation with TRICERATOPS (Giacalone et al. 2021) for one candidate.

Apertures: the TESS-SPOC FFI photometric apertures of each transit sector (CCD column/row).
Light curve: the detrended 30-minute TESS-SPOC data used by the search, within 3 durations of each transit.
No high-resolution imaging exists, so no contrast curve is supplied (bound-companion scenarios stay open).
Usage: python run_triceratops.py TIC P T0 DUR_H DEPTH OUT_PREFIX NRUNS SECTOR [SECTOR ...]"""
import sys, json, warnings
from pathlib import Path
import numpy as np
from astropy.io import fits
import pyarrow.parquet as pq
warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).parent))
from pixvet import tp_file
from search import prepare, clean
from rk3lib import t14_central, mass_from_radius, hz_periods
import triceratops.triceratops as tr
import io, requests
from astropy.table import Table
import astroquery.gaia


class _AriJob:
    """Stand-in for an astroquery Gaia job: the ESA archive was down for maintenance on 2026-11-28, so the
    Gaia DR3 field-star query is sent to the ARI Heidelberg mirror of the same table."""
    def __init__(self, q):
        r = requests.post("https://gaia.ari.uni-heidelberg.de/tap/sync", timeout=300,
                          data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=500000, QUERY=q))
        r.raise_for_status()
        self.tbl = Table.read(io.StringIO(r.text), format="csv")

    def get_results(self):
        return self.tbl


astroquery.gaia.Gaia.launch_job = lambda q, verbose=False, **k: _AriJob(q)
astroquery.gaia.Gaia.launch_job_async = lambda q, verbose=False, **k: _AriJob(q)

tic, P, T0, dur_h, depth, out, nruns = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6], int(sys.argv[7])
sectors = [int(s) for s in sys.argv[8:] if s.isdigit()]
dur = dur_h / 24
aps = []
for s in sectors:
    with fits.open(tp_file(tic, s)) as h:
        ap = h[2].data; c0, r0 = h[2].header["CRVAL1P"], h[2].header["CRVAL2P"]
    jj, ii = np.nonzero((ap & 2) > 0)
    aps.append(np.array([[c0 + i, r0 + j] for j, i in zip(jj, ii)]))
args = sys.argv
clear = [a.split("=")[1] for a in args if a.startswith("--clear=")]           # TIC IDs excluded by pixel-level localisation
cc = next((a.split("=")[1] for a in args if a.startswith("--cc=")), None)      # contrast-curve file (arcsec, dmag)
use2min = "--lc2min" in args
sectors = [s for s in sectors if True]
drop = [int(a.split("=")[1]) for a in args if a.startswith("--drop=")]   # sectors whose transits are artefacts
rows = pq.read_table(Path(__file__).resolve().parent.parent / "work" / "shards" / f"shard{tic % 64:02d}.parquet",
                     filters=[("tic_id", "=", tic)]).to_pylist()
meta = rows[0]; rad = meta["radius"]; mass = float(mass_from_radius(rad)); hz = hz_periods(meta["teff"], rad, mass)
t, f, e, sec = prepare(rows)
if drop:
    keep_ = ~np.isin(sec, drop); t, f, e, sec = t[keep_], f[keep_], e[keep_], sec[keep_]
    print("light curve without sectors", drop)
window = float(np.clip(3 * t14_central(1.25 * hz["early_mars"], rad, mass), 0.5, 1.0))
t, y, w, sec = clean(t, f, e, sec, window)
ph = ((t - T0 + P / 2) % P) - P / 2
m = np.abs(ph) < 3 * dur
time, flux, err = ph[m], 1 + y[m], float(np.median(1 / np.sqrt(w[m])))
exptime = 1 / 48
if use2min:   # SPOC two-minute PDCSAP transit windows, each normalised by a line fitted out of transit
    from astropy.io import fits as _f
    T, F, E = [], [], []
    for fn in sorted((Path(__file__).resolve().parent.parent / "work" / "independent_cache").glob(f"tess*-{tic:016d}-*-s_lc.fits")):
        if drop and int(fn.name.split("-s")[1][:4]) in drop:
            continue
        d = _f.open(fn)[1].data
        tt = d["TIME"].astype(float); ff = d["PDCSAP_FLUX"].astype(float); ee = d["PDCSAP_FLUX_ERR"].astype(float)
        ok = np.isfinite(tt) & np.isfinite(ff) & np.isfinite(ee) & (d["QUALITY"] == 0)
        tt, ee, ff = tt[ok], ee[ok] / np.nanmedian(ff[ok]), ff[ok] / np.nanmedian(ff[ok])
        dt = ((tt - T0 + P / 2) % P) - P / 2; nn = np.round((tt - T0) / P)
        for k in np.unique(nn[np.abs(dt) < dur / 2]):
            w_ = (nn == k) & (np.abs(dt) < 3 * dur); oot = w_ & (np.abs(dt) > 0.8 * dur)
            if oot.sum() < 30:
                continue
            c = np.polyfit(dt[oot], ff[oot], 1)
            T.append(dt[w_]); F.append(ff[w_] / np.polyval(c, dt[w_])); E.append(ee[w_])
    time, flux = np.concatenate(T), np.concatenate(F); err = float(np.median(np.concatenate(E)))
    exptime = 2 / 1440
    print("two-minute points:", time.size)
target = tr.target(ID=tic, sectors=np.array(sectors), search_radius=10)
target.calc_depths(tdepth=depth, all_ap_pixels=aps)
plx_arg = next((float(a.split("=")[1]) for a in args if a.startswith("--plx=")), None)
if plx_arg is not None:   # the TIC has no parallax for some binaries; TRICERATOPS needs one for its priors
    target.update_star(tic, "plx", plx_arg)
    print("target parallax set to", plx_arg)
for c_ in clear:   # stars excluded as the source by the difference-image localisation (code/locate.py)
    target.stars.loc[target.stars.ID.astype(str) == c_, "tdepth"] = 0.0
    print("cleared by pixel-level localisation:", c_)
print(target.stars[["ID", "Tmag", "ra", "dec", "mass", "rad", "Teff", "plx", "sep (arcsec)", "tdepth"]].head(12).to_string())
res = []
for k in range(nruns):
    target.calc_probs(time=time, flux_0=flux, flux_err_0=err, P_orb=P, N=1000000, parallel=False,
                      exptime=exptime, nsamples=20, verbose=0, contrast_curve_file=cc, filt="Vis")
    res.append(dict(run=k, FPP=float(target.FPP), NFPP=float(target.NFPP)))
    print(res[-1], flush=True)
    if k == 0:
        target.probs.to_csv(out + "_scenarios.csv", index=False)
fpp = np.array([r["FPP"] for r in res]); nfpp = np.array([r["NFPP"] for r in res])
summary = dict(tic=tic, runs=res, FPP_mean=float(fpp.mean()), FPP_std=float(fpp.std()), NFPP_mean=float(nfpp.mean()),
               NFPP_std=float(nfpp.std()), sectors=sectors, dropped_lc_sectors=drop, depth=depth, period=P, lc="two-minute" if use2min else "30-min FFI",
               cleared=clear, contrast_curve=cc, plx=plx_arg)
Path(out + ".json").write_text(json.dumps(summary, indent=1))
print(json.dumps({k: v for k, v in summary.items() if k != "runs"}))
