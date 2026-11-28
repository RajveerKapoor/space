"""MCMC transit fit of a candidate (batman + emcee) on the detrended 30-minute FFI bins.

Free parameters: P, T0, Rp/R*, impact parameter b, stellar density rho* [solar], ln(jitter).
Quadratic limb darkening fixed at (0.25, 0.35), typical for early/mid M dwarfs in the TESS band.
Each 30-minute bin is integrated with 9 sub-samples.  A circular orbit is assumed.
Usage: python fit.py SHARD_DIR TIC P T0 DUR_H OUT_PREFIX [--rho-prior]
"""
import sys, json
from pathlib import Path
import numpy as np
import batman, emcee
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from vet import load
from search import prepare, clean
from rk3lib import t14_central, mass_from_radius, hz_periods, insolation, lum

G = 6.674e-8; RSUN = 6.957e10; MSUN = 1.989e33; DAY = 86400.0


def main():
    shard_dir, tic, P0, T00, dur_h, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
    rows = load(shard_dir, tic); meta = rows[0]
    teff, rad = meta["teff"], meta["radius"]; mass = float(mass_from_radius(rad)); hz = hz_periods(teff, rad, mass)
    rho_star = mass / rad**3
    t, f, e, sec = prepare(rows)
    window = float(np.clip(3 * t14_central(1.25 * hz["early_mars"], rad, mass), 0.5, 1.0))
    t, y, w, sec = clean(t, f, e, sec, window)
    dur = dur_h / 24
    near = np.abs(((t - T00 + P0 / 2) % P0) - P0 / 2) < 3 * dur
    t, y, sig = t[near], y[near] + 1, 1 / np.sqrt(w[near])
    # reference epoch near the middle of the data to decorrelate P and T0
    nmid = np.round((np.median(t) - T00) / P0); Tref0 = T00 + nmid * P0
    params = batman.TransitParams()
    params.t0 = 0.0; params.per = P0; params.rp = 0.03; params.a = 30.0; params.inc = 89.5
    params.ecc = 0.0; params.w = 90.0; params.limb_dark = "quadratic"; params.u = [0.25, 0.35]

    def model(theta, tt):
        P, T0, k, b, rho, lns = theta
        a = (G * rho * 1.41 * P**2 * DAY**2 / (3 * np.pi)) ** (1 / 3)   # rho in solar units (1.41 g/cc)
        if b >= a:
            return None
        params.per = P; params.t0 = T0; params.rp = k; params.a = a; params.inc = np.degrees(np.arccos(b / a))
        m = batman.TransitModel(params, tt, supersample_factor=9, exp_time=1 / 48)
        return m.light_curve(params)

    def lnprob(theta):
        P, T0, k, b, rho, lns = theta
        if not (0.002 < k < 0.4 and 0 <= b < 1 + k and 0.05 < rho < 200 and -12 < lns < -3 and abs(P - P0) < 0.01 * P0):
            return -np.inf
        mdl = model(theta, t - Tref0)
        if mdl is None:
            return -np.inf
        s2 = sig**2 + np.exp(2 * lns)
        lp = -0.5 * np.sum((y - mdl) ** 2 / s2 + np.log(s2))
        if "--rho-prior" in sys.argv:
            lp += -0.5 * ((rho - rho_star) / (0.3 * rho_star)) ** 2
        return lp

    k0 = np.sqrt(max(1e-4, 1 - np.median(y[np.abs(((t - T00 + P0 / 2) % P0) - P0 / 2) < dur / 3])))
    p0 = np.array([P0, 0.0, k0, 0.3, rho_star, -8])
    nw, nd = 32, 6
    pos = p0 + np.array([1e-4 * P0 / 30, 2e-3, 0.1 * k0, 0.1, 0.1 * rho_star, 0.3]) * np.random.default_rng(1).normal(size=(nw, nd))
    pos[:, 3] = np.abs(pos[:, 3])
    sampler = emcee.EnsembleSampler(nw, nd, lnprob)
    sampler.run_mcmc(pos, 6000, progress=False)
    ch = sampler.get_chain(discard=2000, thin=10, flat=True)
    lnp = sampler.get_log_prob(discard=2000, thin=10, flat=True)
    q = lambda x: np.percentile(x, [16, 50, 84])
    P, T0, k, b, rho = ch[:, 0], ch[:, 1] + Tref0, ch[:, 2], ch[:, 3], ch[:, 4]
    rp = k * rad * 109.08
    a_au = (G * rho * 1.41 * (P * DAY) ** 2 / (3 * np.pi)) ** (1 / 3) * rad * RSUN / 1.496e13
    res = {name: list(map(float, q(v))) for name, v in
           (("period", P), ("t0_btjd", T0), ("rp_rs", k), ("b", b), ("rho_star_solar", rho), ("rp_rearth", rp))}
    res["rho_star_tic"] = rho_star
    res["insolation_searth"] = list(map(float, q(lum(teff, rad) / ((mass * (P / 365.25) ** 2) ** (2 / 3)))))
    res["acceptance"] = float(np.mean(sampler.acceptance_fraction))
    try:
        res["autocorr"] = list(map(float, sampler.get_autocorr_time(discard=2000, quiet=True)))
    except Exception:
        pass
    best = ch[np.argmax(lnp)]
    Path(out + ".json").write_text(json.dumps(res, indent=1))
    np.save(out + "_chain.npy", ch)
    # plot
    ph = ((t - (best[1] + Tref0) + best[0] / 2) % best[0]) - best[0] / 2
    o = np.argsort(ph); tm = np.linspace(-3 * dur, 3 * dur, 600)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    ax.plot(ph * 24, (y - 1) * 1e3, ".", ms=2, color="0.7")
    bins = np.linspace(-3 * dur * 24, 3 * dur * 24, 37); ii = np.digitize(ph * 24, bins)
    ax.errorbar([(ph * 24)[ii == i].mean() for i in range(1, 37) if np.sum(ii == i) > 3],
                [np.average(y[ii == i] - 1, weights=1 / sig[ii == i] ** 2) * 1e3 for i in range(1, 37) if np.sum(ii == i) > 3],
                yerr=[1e3 / np.sqrt(np.sum(1 / sig[ii == i] ** 2)) for i in range(1, 37) if np.sum(ii == i) > 3], fmt="o", color="k")
    bt = best.copy(); bt[1] = 0
    ax.plot(tm * 24, (model(bt, tm) - 1) * 1e3, color="C3")
    ax.set_xlabel("hours from mid-transit"); ax.set_ylabel("relative flux - 1 [ppt]")
    ax.set_title(f"TIC {tic}: Rp = {np.median(rp):.2f} R_earth, P = {np.median(P):.5f} d")
    lo = np.percentile((y - 1) * 1e3, 1); ax.set_ylim(min(lo, -2.5 * k0**2 * 1e3), -lo)
    fig.tight_layout(); fig.savefig(out + ".png", dpi=110)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
