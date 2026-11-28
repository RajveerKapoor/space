"""Automated vetting metrics for screened detections.

For each detection the star's light curve is re-built exactly as in the search and these are measured:
  depth_local   : in-transit mean relative to flanking windows 1-3 durations either side
  flank_ppm     : flanking mean relative to the global baseline (non-zero = broad variability)
  sec_sigma     : phase-0.5 box (either sign; a hump is the signature of quasi-sinusoidal variability)
  oe_sigma      : odd/even depth difference
  chi2_red      : per-transit depth scatter relative to errors
  half_snr_a/b  : SNR in the first and second half of the transits (a real planet appears in both)
  prot, prot_amp: strongest Lomb-Scargle period (0.1-30 d) of the un-detrended, sector-normalised flux
  rot_alias     : detection period within 0.03 of an integer multiple of one of the three strongest LS periods
                  whose amplitude is >= 30% of the transit depth
  n_edge, snr_nonedge: transits within max(0.3 d, duration) of a data gap or segment end, and the SNR without them
  sec_scan_sigma: strongest box dip at any phase more than 3 durations from the primary (eccentric EBs)
  snr_prewhitened: box SNR after removing the spot modulation when the rotation period is < 5 d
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
    # edge events: transit centre within max(0.3 d, duration) of a data gap > 0.5 d or a segment end
    gaps = np.flatnonzero(np.diff(t) > 0.5)
    edges = np.concatenate([[t[0]], t[gaps], t[gaps + 1], [t[-1]]])
    edge_tol = max(0.3, dur)
    is_edge = np.array([np.min(np.abs(edges - (T0 + k * P))) < edge_tol for k in eps])
    ne = eps[~is_edge]
    m_ne = intr & np.isin(ep, ne)
    snr_ne = -np.sum(w[m_ne] * y[m_ne]) / np.sqrt(np.sum(w[m_ne])) if m_ne.any() else 0.0
    # secondary-eclipse scan over all phases away from the primary (eccentric orbits shift the secondary)
    phd = (((t - T0) / P + 0.5) % 1 - 0.5) * P          # days from primary
    qd = dur
    grid = np.arange(-P / 2 + qd, P / 2 - qd, qd / 3)
    grid = grid[np.abs(grid) > 3 * dur]
    best_sec, best_ph = 0.0, np.nan
    if grid.size:
        order = np.argsort(phd); ps, ws_, ys = phd[order], w[order], y[order]
        cw = np.concatenate([[0], np.cumsum(ws_)]); cwy = np.concatenate([[0], np.cumsum(ws_ * ys)])
        lo = np.searchsorted(ps, grid - qd / 2); hi = np.searchsorted(ps, grid + qd / 2)
        sw = cw[hi] - cw[lo]; swy = cwy[hi] - cwy[lo]
        ok_ = sw > 0
        sn = np.where(ok_, -swy / np.sqrt(np.where(ok_, sw, 1)), 0)
        j = int(np.argmax(sn)); best_sec, best_ph = float(sn[j]), float(grid[j] / P)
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
    # alias if P is within 0.03 (absolute) of an integer multiple of a strong periodicity whose amplitude is at
    # least 30% of the transit depth (a weak periodicity cannot produce the dip)
    alias = False
    pw_top = pw[top]
    for pr, p_ in zip(prots, pw_top):
        a_ = np.sqrt(4 * p_ * np.var(ff[clip]) / 2)
        r = P / pr
        n = np.round(r)
        if 1 <= n <= 300 and abs(r - n) < 0.03 and a_ > 0.3 * max(-di, 1e-6):
            alias = True
    # prewhitening test: remove the spot modulation (sinusoid + 2 harmonics per sector at the sector's own peak
    # within 20% of the global rotation period, transit windows masked) and re-measure the box SNR
    snr_pw = np.nan
    if prots[0] < 5.0:
        f2 = f0.copy(); t_all = t0_
        ep0 = np.round((t_all - T0) / P); intr0 = np.abs(t_all - (T0 + ep0 * P)) < 0.75 * dur
        for s in np.unique(s0):
            m = s0 == s; ok = m & ~intr0 & np.isfinite(f0)
            if ok.sum() < 50:
                continue
            fr = np.linspace(1 / (1.2 * prots[0]), 1 / (0.8 * prots[0]), 3000)
            p_s = 1 / fr[np.argmax(LombScargle(t_all[ok], f0[ok]).power(fr))]
            X = lambda tt: np.vstack([np.ones(tt.size)] + [g(2 * np.pi * k * tt / p_s) for k in (1, 2, 3) for g in (np.sin, np.cos)]).T
            c_, *_ = np.linalg.lstsq(X(t_all[ok]), f0[ok], rcond=None)
            f2[m] = f0[m] - X(t_all[m]) @ c_ + c_[0]
        t2, y2, w2, s2 = clean(t0_, f2, e0, s0, window)
        e2 = np.round((t2 - T0) / P); m2 = np.abs(t2 - (T0 + e2 * P)) < dur / 2
        snr_pw = -np.sum(w2[m2] * y2[m2]) / np.sqrt(np.sum(w2[m2])) if m2.any() else np.nan
    snr_now = -np.sum(w[intr] * y[intr]) / np.sqrt(np.sum(w[intr]))
    return dict(snr_box=snr_now, snr_prewhitened=snr_pw, depth_local_ppm=(fl - di) * 1e6, depth_local_err=np.hypot(de, fe) * 1e6, flank_ppm=-fl * 1e6,
                flank_sigma=-fl / fe, sec_sigma_v=-sv / se, oe_sigma_v=abs(o - ev) / np.hypot(oe, eve),
                chi2_red=chi2, n_tr=len(eps), half_snr_a=snr_of(eps[:half]), half_snr_b=snr_of(eps[half:]),
                prot=prots[0], prot2=prots[1], prot3=prots[2], prot_power=pw[top[0]], prot_amp_ppm=amp * 1e6,
                rot_alias=alias, n_edge=int(is_edge.sum()), n_nonedge=int(len(ne)), snr_nonedge=float(snr_ne),
                sec_scan_sigma=best_sec, sec_scan_phase=best_ph)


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
