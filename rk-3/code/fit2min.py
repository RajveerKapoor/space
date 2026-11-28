"""Transit fit of SPOC two-minute PDCSAP light curves (batman + emcee), free stellar density.
Data: every cached SPOC *_s_lc.fits of the TIC; each transit window (+-3 durations) is normalised by a
straight line fitted to its out-of-transit part.  Usage: python fit2min.py TIC P T0 DUR_H OUT_PREFIX"""
import sys, json, glob
from pathlib import Path
import numpy as np
from astropy.io import fits
import batman, emcee
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

tic, P0, T00, dur_h, out = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
dur = dur_h / 24
cache = Path(__file__).resolve().parent.parent / "work" / "independent_cache"
T, F, E = [], [], []
for fn in sorted(cache.glob(f"tess*-{tic:016d}-*-s_lc.fits")):
    d = fits.open(fn)[1].data
    t = d["TIME"].astype(float); f = d["PDCSAP_FLUX"].astype(float); e = d["PDCSAP_FLUX_ERR"].astype(float)
    ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (d["QUALITY"] == 0)
    t, f, e = t[ok], f[ok] / np.nanmedian(f[ok]), e[ok] / np.nanmedian(f[ok])
    n = np.round((t - T00) / P0)
    for k in np.unique(n):
        dt = t - (T00 + k * P0); w = np.abs(dt) < 3 * dur
        oot = w & (np.abs(dt) > 0.8 * dur); intr = w & (np.abs(dt) < 0.5 * dur)
        if oot.sum() < 30 or intr.sum() < 10:
            continue
        c = np.polyfit(dt[oot], f[oot], 1)
        T.append(t[w]); F.append(f[w] / np.polyval(c, dt[w])); E.append(e[w])
t, f, e = map(np.concatenate, (T, F, E))
print("two-minute points in transit windows:", t.size, "from", len(T), "transits")
nmid = np.round((np.median(t) - T00) / P0); Tref = T00 + nmid * P0
G = 6.674e-8; DAY = 86400.0
pr = batman.TransitParams(); pr.t0 = 0; pr.per = P0; pr.rp = 0.04; pr.a = 40; pr.inc = 89.5; pr.ecc = 0; pr.w = 90
pr.limb_dark = "quadratic"; pr.u = [0.25, 0.35]
mdl_cache = {}


def model(th, tt):
    P, t0, k, b, rho, lns = th
    a = (G * rho * 1.41 * (P * DAY) ** 2 / (3 * np.pi)) ** (1 / 3)
    if b >= a:
        return None
    pr.per, pr.t0, pr.rp, pr.a, pr.inc = P, t0, k, a, np.degrees(np.arccos(b / a))
    return batman.TransitModel(pr, tt, supersample_factor=3, exp_time=2 / 1440).light_curve(pr)


def lnp(th):
    P, t0, k, b, rho, lns = th
    if not (0.005 < k < 0.3 and 0 <= b < 1 + k and 0.1 < rho < 100 and -12 < lns < -4 and abs(P - P0) < 0.01):
        return -np.inf
    m = model(th, t - Tref)
    if m is None:
        return -np.inf
    s2 = e**2 + np.exp(2 * lns)
    return -0.5 * np.sum((f - m) ** 2 / s2 + np.log(s2))


p0 = np.array([P0, 0.0, 0.045, 0.4, 5.0, -8])
pos = p0 + np.array([1e-5, 1e-3, 3e-3, 0.1, 0.5, 0.3]) * np.random.default_rng(3).normal(size=(32, 6)); pos[:, 3] = np.abs(pos[:, 3])
sam = emcee.EnsembleSampler(32, 6, lnp); sam.run_mcmc(pos, 5000, progress=False)
ch = sam.get_chain(discard=1500, thin=10, flat=True)
q = lambda x: [float(v) for v in np.percentile(x, [16, 50, 84])]
# compare a box-shaped (planet, flat bottom) vs V-shaped (grazing, b > 1 - k) fraction of the posterior
k, b = ch[:, 2], ch[:, 3]
res = dict(n_points=int(t.size), n_transits=len(T), period=q(ch[:, 0]), t0=q(ch[:, 1] + Tref), rp_rs=q(k), b=q(b),
           rho_star=q(ch[:, 4]), frac_grazing=float(np.mean(b > 1 - k)),
           t14_hours=q(ch[:, 0] / np.pi * np.arcsin(np.sqrt((1 + k) ** 2 - b**2) /
                       ((G * ch[:, 4] * 1.41 * (ch[:, 0] * DAY) ** 2 / (3 * np.pi)) ** (1 / 3))) * 24))
Path(out + ".json").write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
best = ch[np.argmax(sam.get_log_prob(discard=1500, thin=10, flat=True))]
ph = ((t - (best[1] + Tref) + best[0] / 2) % best[0]) - best[0] / 2
fig, ax = plt.subplots(figsize=(8, 4.5))
bins = np.linspace(-3 * dur, 3 * dur, 61); ii = np.digitize(ph, bins)
ax.plot(ph * 24, (f - 1) * 1e3, ".", ms=1, color="0.8")
ax.errorbar([ph[ii == i].mean() * 24 for i in range(1, 61) if np.sum(ii == i) > 5],
            [(f[ii == i].mean() - 1) * 1e3 for i in range(1, 61) if np.sum(ii == i) > 5],
            yerr=[f[ii == i].std() / np.sqrt(np.sum(ii == i)) * 1e3 for i in range(1, 61) if np.sum(ii == i) > 5], fmt="o", color="k", ms=3)
tm = np.linspace(-3 * dur, 3 * dur, 800); bb = best.copy(); bb[1] = 0
ax.plot(tm * 24, (model(bb, tm) - 1) * 1e3, color="C3")
ax.set_ylim(-6, 3); ax.set_xlabel("hours from mid-transit"); ax.set_ylabel("ppt")
ax.set_title(f"TIC {tic}: SPOC two-minute data, {len(T)} transits")
fig.tight_layout(); fig.savefig(out + ".png", dpi=110)
