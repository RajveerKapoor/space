"""Extract OSC spectra and measure absorption-minimum velocities (Fe II 5169, H beta)."""
import json, sys
import numpy as np
from scipy.ndimage import gaussian_filter1d

C = 2.99792458e5


def spectra(osc_json, name, t0, tmin=5, tmax=35, calibrated_only=True):
    d = json.load(open(osc_json))[name]
    out = []
    for s in d["spectra"]:
        if "time" not in s:
            continue
        t = float(s["time"]) - t0
        if not (tmin <= t <= tmax):
            continue
        if calibrated_only and s.get("u_fluxes", "") == "Uncalibrated":
            continue
        a = np.array([[float(x[0]), float(x[1])] for x in s["data"] if len(x) >= 2], float)
        if a[:, 0].min() > 4900 or a[:, 0].max() < 5500:
            continue
        out.append(dict(t=t, src=s["source"], lam=a[:, 0], f=a[:, 1]))
    return out


def vmin(lam, f, z, rest, vlo=2000, vhi=12000, smooth_kms=300):
    lr = lam / (1 + z)
    v = (rest - lr) / rest * C            # positive = blueshift
    m = (v > vlo - 2000) & (v < vhi + 2000)
    if m.sum() < 10:
        return np.nan
    vv, ff = v[m], f[m]
    o = np.argsort(vv); vv, ff = vv[o], ff[o]
    dv = np.median(np.diff(vv))
    fs = gaussian_filter1d(ff, max(smooth_kms / dv, 1))
    k = (vv > vlo) & (vv < vhi)
    # remove linear pseudo-continuum
    i = np.argmin(fs[k] - np.polyval(np.polyfit(vv[k], fs[k], 1), vv[k]))
    return vv[k][i]


if __name__ == "__main__":
    osc, name, t0, z = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
    for s in spectra(osc, name, t0):
        print(f"t={s['t']:5.1f} src={s['src']:6s} range={s['lam'].min():.0f}-{s['lam'].max():.0f} "
              f"v(FeII5169)={vmin(s['lam'], s['f'], z, 5169.0, 2500, 9000):6.0f} "
              f"v(Hb)={vmin(s['lam'], s['f'], z, 4861.3, 3000, 12000):6.0f}")
