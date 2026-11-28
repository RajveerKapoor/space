"""Rotation-alias test: remove the star's spot modulation, then re-measure the transit.

For each sector, the strongest Lomb-Scargle period within 20% of the global rotation period is fitted with a
sinusoid and two harmonics (on the raw flux, with the transit windows masked) and subtracted; the result is
detrended and cleaned as in the search, and the box SNR at the candidate ephemeris is recomputed.
Usage: python prewhiten.py SHARD_DIR TIC P T0 DUR_H PROT"""
import sys
from pathlib import Path
import numpy as np
import pyarrow.parquet as pq
from astropy.timeseries import LombScargle

sys.path.insert(0, str(Path(__file__).parent))
from search import prepare, clean
from rk3lib import t14_central, mass_from_radius, hz_periods


def box(t, y, w, P, T0, dur):
    ep = np.round((t - T0) / P); m = np.abs(t - (T0 + ep * P)) < dur / 2
    return -np.sum(w[m] * y[m]) / np.sqrt(np.sum(w[m])), -np.sum(w[m] * y[m]) / np.sum(w[m])


def main():
    shard, tic, P, T0, dur_h, prot = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6])
    dur = dur_h / 24
    rows = pq.read_table(Path(shard) / f"shard{tic % 64:02d}.parquet", filters=[("tic_id", "=", tic)]).to_pylist()
    meta = rows[0]; rad = meta["radius"]; mass = float(mass_from_radius(rad)); hz = hz_periods(meta["teff"], rad, mass)
    window = float(np.clip(3 * t14_central(1.25 * hz["early_mars"], rad, mass), 0.5, 1.0))
    t, f, e, sec = prepare(rows)
    t1, y1, w1, s1 = clean(t, f.copy(), e, sec, window)
    snr0, d0 = box(t1, y1, w1, P, T0, dur)
    f2 = f.copy()
    ep = np.round((t - T0) / P); intr = np.abs(t - (T0 + ep * P)) < 0.75 * dur
    for s in np.unique(sec):
        m = sec == s
        fr = np.linspace(1 / (1.2 * prot), 1 / (0.8 * prot), 4000)
        ok = m & ~intr
        pw = LombScargle(t[ok], f[ok]).power(fr); p_s = 1 / fr[np.argmax(pw)]
        X = lambda tt: np.vstack([np.ones(tt.size)] + [g(2 * np.pi * k * tt / p_s) for k in (1, 2, 3) for g in (np.sin, np.cos)]).T
        c, *_ = np.linalg.lstsq(X(t[ok]), f[ok], rcond=None)
        f2[m] = f[m] - X(t[m]) @ c + c[0]
    t2, y2, w2, s2 = clean(t, f2, e, sec, window)
    snr1, d1 = box(t2, y2, w2, P, T0, dur)
    print(f"TIC {tic}: P/Prot = {P/prot:.3f}; box SNR {snr0:.2f} (depth {d0*1e6:.0f} ppm) -> after removing the "
          f"rotation signal {snr1:.2f} (depth {d1*1e6:.0f} ppm)")


if __name__ == "__main__":
    main()
