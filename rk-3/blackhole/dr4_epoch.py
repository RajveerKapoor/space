"""Gaia DR4 epoch radial velocities (DataLink) and an independent orbit fitter.

fetch_rvs(ids)   -> per-transit RVs from DataLink retrieval type EPOCH_PARAMETERS_RVS_SINGLE,
                    cached per source under work/gaia/dr4_epoch_rv/
fit_orbit(t, v, e, pmin, pmax) -> best circular-orbit period from a weighted sine periodogram,
                    then a full Keplerian least-squares refinement; returns a dict with P, K, e,
                    gamma, chi2 values, the improvement over a constant and the runner-up alias.
mass_function(P, K, e) in solar masses; m2_min(m1, f) solves f = m2^3 / (m1 + m2)^2.

Times are Gaia barycentric days (obs_time_rv: TCB days since J2010.0, JD 2455197.5).
"""
import io
import os
import subprocess
import time
import zipfile

import numpy as np
import pandas as pd
from scipy.optimize import brentq, least_squares

DL = "https://gea.esac.esa.int/data-server/data"
CACHE = os.environ.get("DR4_RV_CACHE", os.path.join(os.path.dirname(__file__), "..", "work", "gaia", "dr4_epoch_rv"))
G = 6.674e-11
MSUN = 1.989e30


def _get(ids, rt="EPOCH_PARAMETERS_RVS_SINGLE", tries=6):
    idstr = ",".join(f"Gaia DR4 {i}" for i in ids)
    last = ""
    for k in range(tries):
        r = subprocess.run(["curl", "-s", "-m", "600", DL,
                            "--data-urlencode", f"RETRIEVAL_TYPE={rt}",
                            "--data-urlencode", "ID=" + idstr,
                            "--data-urlencode", "FORMAT=csv",
                            "--data-urlencode", "DATA_STRUCTURE=DATAMODEL_STANDARD",
                            "--data-urlencode", "VALID_DATA=false"], capture_output=True)
        b = r.stdout
        if b[:2] == b"PK":  # zipped bundle
            z = zipfile.ZipFile(io.BytesIO(b))
            parts = [pd.read_csv(z.open(n)) for n in z.namelist() if n.endswith(".csv")]
            return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
        if b and not b.lstrip().startswith(b"<"):
            try:
                return pd.read_csv(io.BytesIO(b))
            except Exception as e:
                last = str(e)
        else:
            last = b[-400:].decode(errors="ignore")
        time.sleep(5 * (k + 1))
    raise RuntimeError("DataLink failed: " + last)


def _fetch_chunk(sub):
    try:
        d = _get(sub)
    except Exception as e:  # noqa: BLE001  (leave uncached; a later call retries)
        print("[dr4_epoch] chunk failed:", str(e)[-200:], flush=True)
        return
    for i in sub:
        d[d.source_id == i].to_csv(os.path.join(CACHE, f"{i}.csv"), index=False)


def fetch_rvs(ids, chunk=5, workers=4):
    """Per-transit DR4 RVs for `ids`, cached per source; downloads run `workers` requests at a time."""
    from concurrent.futures import ThreadPoolExecutor
    os.makedirs(CACHE, exist_ok=True)
    ids = [int(i) for i in ids]
    todo = [i for i in ids if not os.path.exists(os.path.join(CACHE, f"{i}.csv"))]
    chunks = [todo[k:k + chunk] for k in range(0, len(todo), chunk)]
    with ThreadPoolExecutor(max_workers=workers) as ex:
        list(ex.map(_fetch_chunk, chunks))
    ids = [i for i in ids if os.path.exists(os.path.join(CACHE, f"{i}.csv"))]
    out = [pd.read_csv(os.path.join(CACHE, f"{i}.csv")) for i in ids]
    out = [o for o in out if len(o)]
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def clean(d, lenient=False):
    """Valid epochs with finite RV and error.

    lenient=True also keeps epochs flagged invalid with rv_invalid_reason 8 (seen on G_RVS ~7.5 stars whose every
    epoch carries it, with 0.6 km/s errors and a clean orbit) or 512 (median |residual| 2.5 sigma vs 1.6 sigma for valid
    epochs on Gaia BH4), inflating the 512 errors by 1.6x."""
    d = d.copy()
    ok = d.radial_velocity.notna() & d.radial_velocity_error.notna() & (d.radial_velocity_error > 0)
    valid = d.rv_validity_flag.astype(str).str.lower().eq("true") if "rv_validity_flag" in d else ok
    keep = ok & valid
    if lenient and "rv_invalid_reason" in d:
        extra = ok & ~valid & d.rv_invalid_reason.isin([8, 512])
        d.loc[extra & (d.rv_invalid_reason == 512), "radial_velocity_error"] *= 1.6
        keep = keep | extra
    return d[keep].sort_values("obs_time_rv")


def _kepler_E(M, e):
    E = M.copy()
    for _ in range(50):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def rv_model(t, P, K, e, w, tp, g):
    M = 2 * np.pi * (t - tp) / P
    E = _kepler_E(np.mod(M, 2 * np.pi), e)
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return g + K * (np.cos(nu + w) + e * np.cos(w))


def sine_periodogram(t, v, err, freqs, chunk=4000):
    """Weighted least-squares fit of c0 + a cos(2 pi f t) + b sin(2 pi f t) at every frequency.

    Vectorised over frequency chunks by solving the 3x3 normal equations in closed form.
    Returns (chi2 of a constant, chi2 at each frequency)."""
    w = 1 / err ** 2
    W = w.sum()
    vbar = (w * v).sum() / W
    chi0 = (w * (v - vbar) ** 2).sum()
    y = v - vbar
    out = np.empty(len(freqs))
    for k in range(0, len(freqs), chunk):
        f = freqs[k:k + chunk][:, None]
        ph = 2 * np.pi * f * t[None, :]
        c, s_ = np.cos(ph), np.sin(ph)
        # centre the basis functions on their weighted means (absorbs the constant term)
        c = c - (c * w).sum(1, keepdims=True) / W
        s_ = s_ - (s_ * w).sum(1, keepdims=True) / W
        cc = (w * c * c).sum(1); ss = (w * s_ * s_).sum(1); cs = (w * c * s_).sum(1)
        yc = (w * y * c).sum(1); ys = (w * y * s_).sum(1)
        det = cc * ss - cs ** 2
        det = np.where(np.abs(det) < 1e-300, np.inf, det)
        a = (yc * ss - ys * cs) / det
        b = (ys * cc - yc * cs) / det
        out[k:k + chunk] = chi0 - (a * yc + b * ys)
    return chi0, out


def fit_orbit(t, v, err, pmin=0.2, pmax=3000.0, jitter=0.0, nfreq=None):
    t, v, err = map(np.asarray, (t, v, err))
    err = np.sqrt(err ** 2 + jitter ** 2)
    T = t.max() - t.min()
    fmin, fmax = 1 / pmax, 1 / pmin
    if nfreq is None:
        nfreq = int(min(400000, max(5000, 10 * T * (fmax - fmin))))
    freqs = np.linspace(fmin, fmax, nfreq)
    chi0, chi = sine_periodogram(t, v, err, freqs)
    order = np.argsort(chi)
    best = order[0]
    # runner-up peak at a clearly different frequency (> 3 / T away)
    alt = next((j for j in order[1:] if abs(freqs[j] - freqs[best]) > 3 / T), None)
    P0 = 1 / freqs[best]
    ph = 2 * np.pi * t / P0
    A = np.vstack([np.ones_like(t), np.cos(ph), np.sin(ph)]).T
    coef, *_ = np.linalg.lstsq(A / err[:, None], v / err, rcond=None)
    K0 = np.hypot(coef[1], coef[2])
    phi0 = np.arctan2(-coef[2], coef[1])
    tp0 = -phi0 / (2 * np.pi) * P0
    best_fit = None
    for e0 in (0.01, 0.3, 0.6):
        for w0 in (0.0, np.pi / 2, np.pi, 3 * np.pi / 2):
            x0 = [P0, K0, e0, w0, tp0, coef[0]]
            lo = [P0 * 0.98, 0, 0, -10, tp0 - 2 * P0, -1000]
            hi = [P0 * 1.02, 2000, 0.95, 10, tp0 + 2 * P0, 1000]
            try:
                r = least_squares(lambda x: (rv_model(t, *x) - v) / err, x0, bounds=(lo, hi))
            except Exception:
                continue
            c = (r.fun ** 2).sum()
            if best_fit is None or c < best_fit[0]:
                best_fit = (c, r)
    c, r = best_fit
    P, K, e, w, tp, g = r.x
    n = len(t)
    return dict(n=n, T=T, P=P, K=abs(K), e=e, w=w, tp=tp, gamma=g, chi2_const=chi0, chi2_sine=chi[best],
                chi2_kep=c, red_chi2=c / max(1, n - 6), dchi2=chi0 - c,
                P_alt=(1 / freqs[alt]) if alt is not None else np.nan,
                chi2_alt=chi[alt] if alt is not None else np.nan,
                rms=np.sqrt(np.mean((rv_model(t, *r.x) - v) ** 2)))


def mass_function(P, K, e):
    return P * 86400 * (K * 1e3) ** 3 * (1 - e ** 2) ** 1.5 / (2 * np.pi * G) / MSUN


def m2_min(m1, f):
    return brentq(lambda m2: m2 ** 3 / (m1 + m2) ** 2 - f, 1e-4, 1e4)
