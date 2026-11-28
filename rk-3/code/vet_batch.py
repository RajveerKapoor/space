"""Automated vetting metrics for screened detections.

For each detection the star's light curve is re-built exactly as in the search and these are measured:
  depth_local   : in-transit mean relative to flanking windows 1-3 durations either side
  flank_ppm     : flanking mean relative to the global baseline (non-zero = broad variability)
  sec_sigma     : phase-0.5 box (either sign; a hump is the signature of quasi-sinusoidal variability)
  oe_sigma      : odd/even depth difference
  chi2_red      : per-transit depth scatter relative to errors
  half_snr_a/b  : SNR in the first and second half of the transits (a real planet appears in both)
  prot, prot_amp: strongest Lomb-Scargle period (0.1-30 d) of the un-detrended, sector-normalised flux
  rot_alias     : detection period within 1% of an integer multiple (or divisor) of one of the three strongest
                  LS periods
Usage: python vet_batch.py SHARD_DIR screened.csv OUT.csv"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from astropy.timeseries import LombScargle

sys.path.insert(0, str(Path(__file__).parent))
from search import prepare, clean
from rk3lib import t14_central, mass_from_radius, hz_periods


def metrics(rows, P, T0, dur):
    meta = rows[0]; teff, rad = meta["teff"], meta["radius"]
    mass = float(mass_from_radius(rad)); hz = hz_periods(teff, rad, mass)
    t0_, f0, e0, s0 = prepare(rows)
    window = float(np.clip(3 * t14_central(1.25 * hz["early_mars"], rad, mass), 0.5, 1.0))
    t, y, w, sec = clean(t0_, f0, e0, s0, window)
    ep = np.round((t - T0) / P); dt = t - (T0 + ep * P)
    intr = np.abs(dt) < dur / 2
    flank = (np.abs(dt) > dur) & (np.abs(dt) < 3 * dur)
    wm = lambda m: (np.sum(w[m] * y[m]) / np.sum(w[m]), 1 / np.sqrt(np.sum(w[m]))) if m.any() else (np.nan, np.nan)
    di, de = wm(intr); fl, fe = wm(flank)
    ph = ((t - T0) / P) % 1
    secm = np.abs(ph - 0.5) < (dur / P) / 2; sv, se = wm(secm)
    o, oe = wm(intr & (ep % 2 == 1)); ev, eve = wm(intr & (ep % 2 == 0))
    eps = np.unique(ep[intr]); dk, ek = [], []
    for k in eps:
        m = intr & (ep == k); a, b = wm(m); dk.append(-a); ek.append(b)
    dk, ek = np.array(dk), np.array(ek)
    mean = np.sum(dk / ek**2) / np.sum(1 / ek**2)
    chi2 = np.sum(((dk - mean) / ek) ** 2) / max(len(dk) - 1, 1)
    half = len(eps) // 2
    def snr_of(sel):
        m = intr & np.isin(ep, sel)
        return -np.sum(w[m] * y[m]) / np.sqrt(np.sum(w[m])) if m.any() else np.nan
    # rotation from un-detrended flux (sector-normalised already)
    ok = np.isfinite(f0)
    tt, ff = t0_[ok], f0[ok]
    for s in np.unique(s0):
        m = s0[ok] == s; ff[m] = ff[m] / np.median(ff[m]) - 1
    clip = np.abs(ff - np.median(ff)) < 5 * 1.4826 * np.median(np.abs(ff - np.median(ff)))
    freq = np.linspace(1 / 30, 10, 60000)
    pw = LombScargle(tt[clip], ff[clip]).power(freq)
    top = []
    for i in np.argsort(pw)[::-1]:
        if all(abs(freq[i] - freq[j]) > 0.01 for j in top):
            top.append(i)
        if len(top) == 3:
            break
    prots = 1 / freq[top]
    amp = np.sqrt(4 * pw[top[0]] * np.var(ff[clip]) / 2)
    alias = False
    for pr in prots:
        r = P / pr
        n = np.round(r) if r >= 1 else np.round(1 / r)
        if n >= 1 and n <= 40 and abs((r if r >= 1 else 1 / r) / n - 1) < 0.01:
            alias = True
    return dict(depth_local_ppm=(fl - di) * 1e6, depth_local_err=np.hypot(de, fe) * 1e6, flank_ppm=-fl * 1e6,
                flank_sigma=-fl / fe, sec_sigma_v=-sv / se, oe_sigma_v=abs(o - ev) / np.hypot(oe, eve),
                chi2_red=chi2, n_tr=len(eps), half_snr_a=snr_of(eps[:half]), half_snr_b=snr_of(eps[half:]),
                prot=prots[0], prot2=prots[1], prot3=prots[2], prot_power=pw[top[0]], prot_amp_ppm=amp * 1e6,
                rot_alias=alias)


def main():
    shard_dir, inp, out = Path(sys.argv[1]), sys.argv[2], sys.argv[3]
    c = pd.read_csv(inp)
    res = []
    for sh, g in c.groupby(c.tic % 64):
        tab = pq.read_table(shard_dir / f"shard{sh:02d}.parquet", filters=[("tic_id", "in", list(map(int, g.tic.unique())))])
        rows_by = {}
        for r in tab.to_pylist():
            rows_by.setdefault(r["tic_id"], []).append(r)
        for i, r in g.iterrows():
            try:
                m = metrics(rows_by[int(r.tic)], r.period, r.epoch, r.duration_h / 24)
            except Exception as exc:
                m = dict(vet_error=repr(exc))
            m["idx"] = i; res.append(m)
    v = pd.DataFrame(res).set_index("idx")
    c.join(v).to_csv(out, index=False)


if __name__ == "__main__":
    main()
