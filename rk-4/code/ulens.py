"""Shared tools for the Gaia DR4 astrometric-microlensing audit.

Conventions (each one is tested in validate_conventions.py):
- Times: days since J2010.0 (JD 2455197.5, TCB), as in the Gaia DR4 epoch tables.
- Sky offsets are (east, north) = (dRA*, dDec) in mas.
- Along-scan (AL) abscissa for scan position angle psi: w = dRA* sin(psi) + dDec cos(psi).
- Microlensing trajectory (geocentric, Gould 2004): tau = (t - t0)/tE + piE . ds, beta = u0 + piE x ds, with ds the
  Sun's position seen from the observer, minus its value and its time derivative at t0par, projected on the sky.
- The lens-source vector is u_LS = tau m + beta n, with m = piE/|piE| (direction of the lens motion relative to the
  source) and n = m rotated by -90 deg in the (east, north) plane. A dark lens shifts the source's light centroid by
  theta_E * u_SL / (u^2 + 2), u_SL = -u_LS (away from the lens). So with this sign, a physical theta_E is positive.
"""
import h5py
import numpy as np
from astropy.coordinates import get_body_barycentric
from astropy.time import Time

JD0 = 2455197.5
NS_PER_DAY = 86400e9
KAPPA = 8.144  # mas / Msun
L2_SCALE = 1.01  # Gaia orbits the Sun-Earth L2 point, ~1.01 AU from the Sun


def unit_vectors(ra, dec):
    """East and north unit vectors (ICRS cartesian) at (ra, dec) in radians."""
    e = np.array([-np.sin(ra), np.cos(ra), 0.0])
    n = np.array([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)])
    return e, n


def observer_bary(t, scale=L2_SCALE):
    """Barycentric position (AU) of the observer: Gaia (scale = 1.01, the Earth-Moon barycentre scaled to L2) or a
    ground-based telescope (scale = 1.0)."""
    tt = Time(np.atleast_1d(t) + JD0, format="jd", scale="tcb")
    emb = get_body_barycentric("earth-moon-barycenter", tt).xyz.to_value("AU")
    sun = get_body_barycentric("sun", tt).xyz.to_value("AU")
    return sun + (emb - sun) * scale, sun


def sun_from_observer(t, ra, dec, scale=L2_SCALE):
    """Sun's position seen from the observer, projected on the sky: (east, north) in AU."""
    obs, sun = observer_bary(t, scale)
    v = sun - obs
    e, n = unit_vectors(ra, dec)
    return e @ v, n @ v


class Geometry:
    """Parallax offsets ds (east, north) of the Sun relative to its uniform motion at t0par (geocentric frame)."""

    def __init__(self, t, ra, dec, t0par, scale=L2_SCALE):
        """The geocentric frame is defined by the Earth (scale 1.0) at t0par for every observer, so that ground and
        Gaia data share one set of parameters; scale sets the observer (1.01 = Gaia at L2, 1.0 = ground)."""
        t = np.asarray(t, float)
        se, sn = sun_from_observer(t, ra, dec, scale)
        tg = np.array([t0par - 1, t0par, t0par + 1])
        ge, gn = sun_from_observer(tg, ra, dec, 1.0)
        de, dn = (ge[2] - ge[0]) / 2, (gn[2] - gn[0]) / 2
        self.t, self.t0par = t, t0par
        self.dse = se - ge[1] - (t - t0par) * de
        self.dsn = sn - gn[1] - (t - t0par) * dn


def trajectory(geo, p):
    """(tau, beta, u_LS east, u_LS north) for p = (t0, u0, tE, piEN, piEE)."""
    t0, u0, tE, pn, pe = p
    tau = (geo.t - t0) / tE + pn * geo.dsn + pe * geo.dse
    beta = u0 + pn * geo.dse - pe * geo.dsn
    pi = np.hypot(pn, pe)
    me, mn = pe / pi, pn / pi       # unit vector of the lens motion relative to the source, (east, north)
    ne, nn = mn, -me                # m rotated by -90 deg
    return tau, beta, tau * me + beta * ne, tau * mn + beta * nn


def magnification(u):
    return (u ** 2 + 2) / (u * np.sqrt(u ** 2 + 4))


def al_template(geo, p, psi):
    """AL centroid shift per unit theta_E (mas per mas) for a dark lens, physical sign."""
    tau, beta, ue, un = trajectory(geo, p)
    u2 = ue ** 2 + un ** 2
    return -(ue * np.sin(psi) + un * np.cos(psi)) / (u2 + 2)


# ---------------------------------------------------------------- Gaia DR4 epoch data (Bhumi HDF5)

def load_astrometry(path, min_ccd=3):
    """Per-transit AL positions: CCD-level centroids used by AGIS, inverse-variance averaged.

    Returns a dict of arrays: t (TCB days since J2010, barycentric), w (mas), e (mas, formal), psi (rad), fal, fac,
    n (number of CCDs), excess (AGIS source excess noise, mas), transit_id, chi2_ccd (scatter of the CCD values about
    their mean, in units of their formal errors), ra0, dec0 (deg), g_mag."""
    with h5py.File(path, "r") as f:
        a = f["timeseries/epoch_astrometry"]
        t = a["obs_time_tcb"][:].astype(float)
        bc = a["obs_time_bary_corr"][:].astype(float)
        w = a["centroid_pos_al"][:]
        e = a["centroid_pos_error_al"][:].astype(float)
        use = a["used_by_agis_al"][:]
        psi = a["scan_pos_angle"][:]
        out = dict(t=[], w=[], e=[], psi=[], fal=[], fac=[], n=[], chi2_ccd=[], transit_id=[])
        for i in range(len(t)):
            ok = use[i] & np.isfinite(w[i]) & np.isfinite(e[i]) & (e[i] > 0) & (e[i] < 1e3) & (t[i] > 0)
            if ok.sum() < min_ccd:
                continue
            wt = 1 / e[i][ok] ** 2
            wm = (wt * w[i][ok]).sum() / wt.sum()
            out["t"].append((t[i][ok].mean() + bc[i]) / NS_PER_DAY)
            out["w"].append(wm)
            out["e"].append(1 / np.sqrt(wt.sum()))
            out["psi"].append(np.radians(np.nanmean(psi[i][ok])))
            out["fal"].append(a["parallax_factor_al"][i])
            out["fac"].append(a["parallax_factor_ac"][i])
            out["n"].append(ok.sum())
            out["chi2_ccd"].append(float((wt * (w[i][ok] - wm) ** 2).sum()) / max(1, ok.sum() - 1))
            out["transit_id"].append(int(a["transit_id"][i]))
        out = {k: np.array(v) for k, v in out.items()}
        out["excess"] = float(np.nanmedian(a["agis_source_excess_noise"][:])) if len(t) else np.nan
        out["ra0"], out["dec0"] = float(a["ra0"][0]), float(a["dec0"][0])
        out["g_mag"] = float(np.nanmedian(a["g_mag"][:])) if len(t) else np.nan
    return out


def load_photometry(path):
    """G-band epoch photometry: t, flux, flux error, transit_id (rows with valid positive flux only)."""
    with h5py.File(path, "r") as f:
        p = f["timeseries/epoch_photometry"]
        t = p["g_obs_time"][:].astype(float)
        fl = p["g_flux"][:].astype(float)
        fe = p["g_flux_error"][:].astype(float)
        tid = p["transit_id"][:]
    ok = np.isfinite(t) & np.isfinite(fl) & np.isfinite(fe) & (fl > 0) & (fe > 0)
    return dict(t=t[ok], f=fl[ok], fe=fe[ok], transit_id=tid[ok])


def load_photometry_band(path, band):
    """BP or RP epoch photometry (band = 'bp' or 'rp'): t, flux, flux error (valid positive fluxes only)."""
    with h5py.File(path, "r") as f:
        p = f["timeseries/epoch_photometry"]
        t = p[f"{band}_obs_time"][:].astype(float)
        fl = p[f"{band}_flux"][:].astype(float)
        fe = p[f"{band}_flux_error"][:].astype(float)
    ok = np.isfinite(t) & np.isfinite(fl) & np.isfinite(fe) & (fl > 0) & (fe > 0)
    return dict(t=t[ok], f=fl[ok], fe=fe[ok])


def scan_groups(t, gap=0.5):
    """Group transits into scans: the preceding/following fields of view of one scan are ~0.07 d apart."""
    order = np.argsort(t)
    g = np.zeros(len(t), int)
    k = 0
    for j in range(1, len(order)):
        if t[order[j]] - t[order[j - 1]] > gap:
            k += 1
        g[order[j]] = k
    return g
