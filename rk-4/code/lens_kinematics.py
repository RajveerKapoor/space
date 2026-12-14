"""Transverse velocity of the lens from the microlensing posterior, for the neutron-star kick test.

For joint-posterior draws (photometric chain weighted by the astrometric likelihood, theta_E >= 0, exactly as in
lens_light.py):
  mu_rel,geo = (theta_E / t_E) * unit(pi_EN, pi_EE)                   (lens relative to source, geocentric)
  mu_rel,hel = mu_rel,geo + pi_rel * v_earth,perp(t0) / AU            (Gould 2004)
  mu_L       = mu_S + mu_rel,hel                                       (mu_S: DR4 gaia_source proper motion)
The lens peculiar transverse velocity is mu_L minus the proper motion of a circular orbit at (l, b, D_L)
(flat rotation curve, astropy Galactocentric defaults), times 4.74 D_L. It is compared with neutron-star birth
kicks projected on the sky: a 3D Maxwellian with sigma = 265 km/s (Hobbs et al. 2005), and the two-component
Maxwellian of Verbunt et al. (2017; 42% with 75 km/s, 58% with 316 km/s).

usage: python lens_kinematics.py rundir source_id branch piS_mean piS_sd out.json
"""
import json
import os
import sys

import h5py
import numpy as np
from scipy import stats
import astropy.units as u
from astropy.coordinates import SkyCoord, Galactocentric, CartesianDifferential, CartesianRepresentation, ICRS

import candidate_audit as CA
import common as C
import joint_fit as J
import ulens as U


def posterior_draws(rundir, sid, br, pis_m, pis_s, n=20000):
    ml = C.ml_table()
    row = ml.loc[sid]
    path = C.epoch_files()[sid]
    a = U.load_astrometry(path)
    ph = U.load_photometry(path)
    ra, dec = np.radians(a["ra0"]), np.radians(a["dec0"])
    s = json.load(open(os.path.join(rundir, f"{sid}.json")))
    t0par = s[br]["phot"]["t0par"]
    geo = U.Geometry(a["t"], ra, dec, t0par)
    e_ast = np.sqrt(a["e"] ** 2 + a["excess"] ** 2)
    _, _, chi5 = CA.E.wls(CA.E.design(a), a["w"], e_ast)
    if os.environ.get("CALIB"):
        CA.E.ERR_K = CA.E.calib_k(a["g_mag"])
    e_res = e_ast * np.sqrt(max(1.0, chi5 / (len(a["w"]) - 5))) * CA.E.ERR_K
    ch = np.load(os.path.join(rundir, f"{sid}_chain_{br}.npy"))
    fsG_map = min(s[br]["phot"]["fsG_map"], 1.0)
    th, sth, chi_a = map(np.array, zip(*[CA.astro_fit(a, geo, p, fsG_map, e_res) for p in ch]))
    logw = -0.5 * chi_a + np.log(sth) + stats.norm.logcdf(th / sth)
    w = np.exp(logw - logw.max())
    w /= w.sum()
    rng = np.random.default_rng(12)
    idx = rng.choice(len(ch), n, p=w)
    lo = stats.norm.cdf(-th[idx] / sth[idx])
    uu = lo + rng.uniform(0, 1, n) * (1 - lo)
    thj = th[idx] + sth[idx] * stats.norm.ppf(np.clip(uu, 1e-12, 1 - 1e-12))
    p = ch[idx]
    pis = np.clip(rng.normal(pis_m, pis_s, n), 0.02, None)
    with h5py.File(path, "r") as f:
        g = f["gaia_source"]
        mus = (float(g["pmra"][0]), float(g["pmdec"][0]))
    return dict(t0=p[:, 0], tE=p[:, 2], pn=p[:, 3], pe=p[:, 4], thetaE=thj, piS=pis, ra=a["ra0"], dec=a["dec0"],
                t0par=t0par, mu_S=mus, rng=rng)


def v_earth_perp(t, ra, dec):
    """Earth's velocity projected on the sky (east, north) in AU/yr at time t (days since J2010)."""
    tt = np.array([t - 1, t + 1])
    se, sn = U.sun_from_observer(tt, ra, dec, 1.0)
    # the Sun seen from the Earth moves opposite to the Earth
    return -(se[1] - se[0]) / 2 * 365.25, -(sn[1] - sn[0]) / 2 * 365.25


def main(rundir, sid, br, pis_m, pis_s, out):
    d = posterior_draws(rundir, sid, br, pis_m, pis_s)
    ra, dec = np.radians(d["ra"]), np.radians(d["dec"])
    pie = np.hypot(d["pn"], d["pe"])
    mu_rel = d["thetaE"] / (d["tE"] / 365.25)  # mas/yr
    ve, vn = v_earth_perp(np.median(d["t0"]), ra, dec)
    pirel = d["thetaE"] * pie
    mre = mu_rel * d["pe"] / pie + pirel * ve
    mrn = mu_rel * d["pn"] / pie + pirel * vn
    mle, mln = d["mu_S"][0] + mre, d["mu_S"][1] + mrn
    dl = 1.0 / (pirel + d["piS"])
    # proper motion of a circular orbit at the lens position and distance
    gc = Galactocentric()
    sk = SkyCoord(ra=np.full(len(dl), d["ra"]) * u.deg, dec=np.full(len(dl), d["dec"]) * u.deg, distance=dl * u.kpc)
    g = sk.transform_to(gc)
    x, y, z = g.x.to_value(u.kpc), g.y.to_value(u.kpc), g.z.to_value(u.kpc)
    R = np.hypot(x, y)
    vc = 233.0  # km/s, flat rotation curve (astropy's default solar motion is relative to this frame)
    vx, vy = vc * y / R, -vc * x / R  # rotation in the sense of the Sun's (v_y > 0 at x < 0)
    rep = CartesianRepresentation(x * u.kpc, y * u.kpc, z * u.kpc,
                                  differentials=CartesianDifferential(vx * u.km / u.s, vy * u.km / u.s,
                                                                      np.zeros_like(vx) * u.km / u.s))
    circ = SkyCoord(rep, frame=gc).transform_to(ICRS())
    me0, mn0 = circ.pm_ra_cosdec.to_value(u.mas / u.yr), circ.pm_dec.to_value(u.mas / u.yr)
    vpec = 4.74047 * np.hypot(mle - me0, mln - mn0) * dl
    vhel = 4.74047 * np.hypot(mle, mln) * dl
    q = lambda v: np.round(np.percentile(v, [2.3, 16, 50, 84, 97.7]), 2).tolist()
    # probability that a neutron star born with these kicks has a projected speed this low (or lower)
    rayleigh = lambda v, s: 1 - np.exp(-v ** 2 / (2 * s ** 2))
    v50 = float(np.median(vpec))
    v84 = float(np.percentile(vpec, 84))
    res = dict(source_id=sid, branch=br, mu_S=d["mu_S"], v_earth_perp_AU_yr=[float(ve), float(vn)],
               mu_rel_geo=q(mu_rel), mu_L_east=q(mle), mu_L_north=q(mln), mu_circ=[float(np.median(me0)),
                                                                                  float(np.median(mn0))],
               D_L=q(dl), v_hel_perp=q(vhel), v_pec_perp=q(vpec),
               P_NS_vperp_lt_median_Hobbs=float(rayleigh(v50, 265.0)),
               P_NS_vperp_lt_median_Verbunt=float(0.42 * rayleigh(v50, 75.0) + 0.58 * rayleigh(v50, 316.0)),
               P_NS_vperp_lt_84_Hobbs=float(rayleigh(v84, 265.0)),
               P_NS_vperp_lt_84_Verbunt=float(0.42 * rayleigh(v84, 75.0) + 0.58 * rayleigh(v84, 316.0)),
               # likelihood of the observed v_pec (posterior-averaged density) under each model
               L_NS_Hobbs=float(np.mean(stats.rayleigh.pdf(vpec, scale=265.0))),
               L_NS_Verbunt=float(np.mean(0.42 * stats.rayleigh.pdf(vpec, scale=75.0)
                                          + 0.58 * stats.rayleigh.pdf(vpec, scale=316.0))),
               L_thin_disk_star=float(np.mean(stats.rayleigh.pdf(vpec, scale=30.0))))
    print(json.dumps(res, indent=1))
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    v = sys.argv[1:]
    main(v[0], int(v[1]), v[2], float(v[3]), float(v[4]), v[5])
