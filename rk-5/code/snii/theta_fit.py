"""Synthetic BVI photometry of TARDIS SN II models and photospheric angular size Theta.

Theta (radians) = R_ph / D from f_obs = Theta^2 * S_model, S = L_lambda / (4 pi R_ph^2), R_ph = v_ph * t.
Reported as Theta [1e8 km/Mpc] and Theta/v [d/Mpc] (= t/D), as in Csornyei+23 / Vogl+20.
"""
import json
import numpy as np
from astropy.io import fits

KM_PER_MPC = 3.0856775814913673e19
VEGA_FILE = "/tmp/claude-0/s/917648213917/scratchpad/osc/alpha_lyr.fits"
VEGA_MAG = {"B": 0.03, "V": 0.03, "I": 0.03}     # Bessell & Murphy 2012-style zero points (Vega ~0.03)


def filters(bands="BVI"):
    import speclite.filters as sf
    out = {}
    for b in bands:
        f = sf.load_filter(f"bessell-{b}")
        out[b] = (np.asarray(f.wavelength, float), np.asarray(f.response, float))
    return out


def vega():
    h = fits.open(VEGA_FILE)[1].data
    return np.asarray(h["WAVELENGTH"], float), np.asarray(h["FLUX"], float)


def ccm89(lam_AA, Rv=3.1):
    """Cardiff, Clayton & Mathis 1989 A_lambda/A_V (optical/IR)."""
    x = 1e4 / np.asarray(lam_AA, float)
    a = np.zeros_like(x); b = np.zeros_like(x)
    ir = x < 1.1
    a[ir] = 0.574 * x[ir] ** 1.61; b[ir] = -0.527 * x[ir] ** 1.61
    op = (x >= 1.1) & (x < 3.3)
    y = x[op] - 1.82
    a[op] = 1 + 0.17699*y - 0.50447*y**2 - 0.02427*y**3 + 0.72085*y**4 + 0.01979*y**5 - 0.77530*y**6 + 0.32999*y**7
    b[op] = 1.41338*y + 2.28305*y**2 + 1.07233*y**3 - 5.38434*y**4 - 0.62251*y**5 + 5.30260*y**6 - 2.09002*y**7
    uv = x >= 3.3
    a[uv] = 1.752 - 0.316*x[uv] - 0.104/((x[uv]-4.67)**2 + 0.341)
    b[uv] = -3.090 + 1.825*x[uv] + 1.206/((x[uv]-4.62)**2 + 0.263)
    return a + b / Rv


def synmag(lam, flam, band, F=None, V=None):
    F = F or filters(); V = V or vega()
    wl, R = F[band]
    def photon(l, f):
        fi = np.interp(wl, l, f, left=0, right=0)
        return np.trapezoid(fi * R * wl, wl)
    return -2.5 * np.log10(photon(lam, flam) / photon(*V)) + VEGA_MAG[band]


def model_surface_mags(lam, Llam, v_ph_kms, t_d, z=0.0, ebv=0.0, Rv=3.1, bands="BVI"):
    """Apparent magnitudes of the model for Theta = 1 rad (i.e. flux = surface brightness S)."""
    R = v_ph_kms * 1e5 * t_d * 86400.0
    o = np.argsort(lam)                      # TARDIS returns wavelengths in decreasing order
    lam, Llam = np.asarray(lam)[o], np.asarray(Llam)[o]
    S = Llam / (4 * np.pi * R ** 2)
    lo = lam * (1 + z); So = S / (1 + z)
    So = So * 10 ** (-0.4 * ebv * Rv * ccm89(lo, Rv))
    F = filters(bands); Vg = vega()
    return {b: synmag(lo, So, b, F, Vg) for b in bands}


def theta_from_mags(m_model, m_obs, bands="BVI"):
    """least-squares log Theta over bands (equal weights) -> Theta in rad, plus per-band values"""
    lt = {b: (m_model[b] - m_obs[b]) / 5.0 for b in bands}
    return 10 ** np.mean(list(lt.values())), {b: 10 ** v for b, v in lt.items()}


def theta_units(theta_rad, v_kms):
    th = theta_rad * KM_PER_MPC              # km/Mpc
    return th / 1e8, th / v_kms / 86400.0    # [1e8 km/Mpc], [d/Mpc]


def interp_phot(osc_json, name, t0_mjd, epoch, band, src_key="10", win=3.0):
    """local weighted quadratic fit of OSC photometry (sources containing src_key) at t0+epoch."""
    d = json.load(open(osc_json))[name]
    pts = []
    for p in d["photometry"]:
        if p.get("band") != band or "magnitude" not in p or p.get("upperlimit"):
            continue
        if src_key not in p["source"].split(","):
            continue
        t = float(p["time"]) - t0_mjd
        if abs(t - epoch) <= win:
            e = float(p.get("e_magnitude", 0.05) or 0.05)
            pts.append((t, float(p["magnitude"]), max(e, 0.01)))
    pts = np.array(pts)
    if len(pts) < 3:
        return np.nan, np.nan, len(pts)
    x = pts[:, 0] - epoch; w = 1 / pts[:, 2] ** 2
    deg = 2 if len(pts) >= 4 else 1
    A = np.vander(x, deg + 1)
    W = np.diag(w)
    cov = np.linalg.inv(A.T @ W @ A)
    c = cov @ A.T @ W @ pts[:, 1]
    res = pts[:, 1] - A @ c
    chi2 = np.sum(res ** 2 * w); dof = max(len(pts) - deg - 1, 1)
    err = np.sqrt(cov[-1, -1] * max(1.0, chi2 / dof))
    return c[-1], err, len(pts)
