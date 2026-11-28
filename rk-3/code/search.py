"""RK-3 search: stitch all Sector 1-81 TESS-SPOC FFI bins of each cool dwarf,
detrend, and run a weighted box search from 1 d to 1.25x the early-Mars
habitable-zone period (capped at 150 d and half the baseline).  Two passes per
star: the strongest signal is masked and the search repeated.

Usage: python search.py SHARD_DIR OUT_DIR [shard ...]     (all shards if none given)
       python search.py --tic TIC LC_DIR                    (one star, verbose)
"""
import sys, time, json
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

sys.path.insert(0, str(Path(__file__).parent))
from rk3lib import (bls_snr, freq_grid, t14_central, hz_periods, mass_from_radius, insolation, detrend)

PMIN = 1.0
NDUR = 4
SNR_NEXT_PASS = 7.0   # a further pass is only useful if the previous one found something


def prepare(rows):
    """rows: list of dicts with time, flux, flux_err, sector -> cleaned, detrended arrays."""
    ts, ys, ws, secs = [], [], [], []
    for r in rows:
        t = np.asarray(r["time"], float); f = np.asarray(r["flux"], float); e = np.asarray(r["flux_err"], float)
        ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0)
        t, f, e = t[ok], f[ok], e[ok]
        if t.size < 100:
            continue
        o = np.argsort(t); t, f, e = t[o], f[o], e[o]
        # drop 0.25 d after every gap > 0.5 d (thermal / pointing ramps), and at sector start
        gap_start = np.concatenate([[t[0]], t[1:][np.diff(t) > 0.5]])
        keep = np.ones(t.size, bool)
        for g in gap_start:
            keep &= ~((t >= g) & (t < g + 0.25))
        t, f, e = t[keep], f[keep], e[keep]
        if t.size < 100:
            continue
        ts.append(t); ys.append(f); ws.append(e); secs.append(np.full(t.size, r["sector"], np.int16))
    if not ts:
        return None
    return np.concatenate(ts), np.concatenate(ys), np.concatenate(ws), np.concatenate(secs)


def clean(t, f, e, sec, window):
    y = detrend(t, f, e, window)
    ok = np.isfinite(y)
    t, y, e, sec = t[ok], y[ok], e[ok], sec[ok]
    w = np.empty_like(y)
    keep = np.ones(y.size, bool)
    for s in np.unique(sec):
        m = sec == s
        sig = 1.4826 * np.median(np.abs(y[m] - np.median(y[m])))
        # flares: upward outliers > 3 sigma plus the following two bins
        up = np.flatnonzero(m & (y > 3 * sig))
        for k in (0, 1, 2):
            keep[np.clip(up + k, 0, y.size - 1)] = False
        keep &= ~(m & (y < -25 * sig))  # isolated extreme negative points (cosmic/systematic)
        w[m] = 1.0 / max(sig, 1e-5) ** 2
    # Re-centre each sector on its own mean after clipping.  Without this, skewed noise (flares, faint
    # stars) leaves the mean above zero and every box depth is measured against the wrong baseline
    # (found in the first shard: phase-0.5 "eclipses" of -5 sigma on active stars).
    for s in np.unique(sec):
        m = (sec == s) & keep
        if m.any():
            y[sec == s] -= np.mean(y[m])
    return t[keep], y[keep], w[keep], sec[keep]


def search_star(t, y, w, rad, mass, pmin, pmax):
    tbase = t.max() - t.min()
    pmax = min(pmax, 150.0, tbase / 2.0)
    if pmax <= pmin * 1.05:
        return None
    freqs = freq_grid(pmin, pmax, tbase, rad, mass, oversample=1.0)
    per = 1 / freqs
    t0 = t14_central(per, rad, mass)
    durs = np.outer(t0, np.geomspace(0.35, 1.4, NDUR)) * freqs[:, None]  # phase units
    durs = np.maximum(durs, 0.75 * (1 / 48) * freqs[:, None])  # at least ~0.75 bin of 30 min
    tt = t - t.min()
    snr, dep, ph, q = bls_snr(tt, y, w, freqs, durs, 64)
    return dict(freqs=freqs, snr=snr, dep=dep, ph=ph, q=q, tref=t.min())


def box_snr(t, y, w, P, tmid, dur):
    ph = np.abs(((t - tmid + P / 2) % P) - P / 2)
    m = ph < dur / 2
    return -np.sum(w[m] * y[m]) / np.sqrt(np.sum(w[m])) if m.any() else 0.0


def refine_harmonic(t, y, w, P, tmid, dur):
    """Return the sub-harmonic P/k (k = 1, 2, 3) with the highest box SNR at the same epoch."""
    best = (box_snr(t, y, w, P, tmid, dur), 1)
    for k in (2, 3):
        s = box_snr(t, y, w, P / k, tmid, dur)
        if s > 1.1 * best[0]:
            best = (s, k)
    return best[1]


def peak_summary(res, t, y, w, rad, mass, k=None):
    snr = res["snr"]
    i = int(np.argmax(snr)) if k is None else k
    f = res["freqs"][i]; P = 1 / f
    dur = res["q"][i] * P
    tmid = res["tref"] + (res["ph"][i] + res["q"][i] / 2) * P
    harm = refine_harmonic(t, y, w, P, tmid, dur)
    P = P / harm
    # move epoch to first transit after data start
    n0 = np.floor((t.min() - tmid) / P) + 1
    tmid = tmid + n0 * P
    med = np.median(snr); mad = 1.4826 * np.median(np.abs(snr - med))
    # per-transit statistics
    ep = np.round((t - tmid) / P)
    intr = np.abs(t - (tmid + ep * P)) < dur / 2
    epochs = np.unique(ep[intr])
    per_snr = []
    for e_ in epochs:
        m = intr & (ep == e_)
        per_snr.append(-np.sum(w[m] * y[m]) / np.sqrt(np.sum(w[m])))
    per_snr = np.array(per_snr) if per_snr else np.array([0.0])
    tot = -np.sum(w[intr] * y[intr]) / np.sqrt(np.sum(w[intr])) if intr.any() else 0
    # odd/even
    odd = intr & (ep % 2 == 1); even = intr & (ep % 2 == 0)
    def depth(m):
        return (-np.sum(w[m] * y[m]) / np.sum(w[m]), 1 / np.sqrt(np.sum(w[m]))) if m.any() else (np.nan, np.nan)
    do, eo = depth(odd); de, ee = depth(even)
    # secondary at phase 0.5
    ph = ((t - tmid) / P) % 1
    sec = np.abs(ph - 0.5) < (dur / P) / 2
    ds, es = depth(sec)
    return dict(period=P, harmonic=harm, epoch=tmid, duration_h=dur * 24, depth_ppm=res["dep"][i] * 1e6, snr=snr[i],
                sde=(snr[i] - med) / mad if mad > 0 else np.nan, n_transits=len(epochs),
                max_single_frac=float(per_snr.max() ** 2 / max(np.sum(per_snr ** 2), 1e-9)) if len(epochs) else 1.0,
                snr_without_max=float(np.sqrt(max(np.sum(per_snr ** 2) - per_snr.max() ** 2, 0))) * np.sign(tot),
                oe_sigma=float(abs(do - de) / np.hypot(eo, ee)) if np.isfinite(do + de) else np.nan,
                sec_depth_ppm=ds * 1e6, sec_snr=ds / es if np.isfinite(ds) else np.nan,
                t14_expected_h=float(t14_central(P, rad, mass) * 24),
                insol=np.nan)


def run_star(tic, rows, verbose=False):
    meta = rows[0]
    teff, rad, tmag = meta["teff"], meta["radius"], meta["tmag"]
    if not (np.isfinite(teff) and np.isfinite(rad)):
        return []
    mass = float(mass_from_radius(rad))
    hz = hz_periods(teff, rad, mass)
    prep = prepare(rows)
    if prep is None:
        return []
    t, f, e, sec = prep
    window = float(np.clip(3 * t14_central(1.25 * hz["early_mars"], rad, mass), 0.5, 1.0))
    t, y, w, sec = clean(t, f, e, sec, window)
    if t.size < 300:
        return []
    out = []
    # at least three transits must be expected on average: P <= observed time / 3
    tobs = t.size / 48.0
    pmax = min(1.25 * hz["early_mars"], tobs / 3.0)
    pmin = max(PMIN, 0.8 * hz["recent_venus"])
    for npass in (1, 2, 3):
        if npass > 1 and out[-1]["snr"] < SNR_NEXT_PASS:
            break
        res = search_star(t, y, w, rad, mass, pmin, pmax)
        if res is None:
            if npass == 1:
                out.append(dict(tic=tic, pass_=0, tmag=tmag, teff=teff, radius=rad, n_sectors=len(np.unique(sec)),
                                n_points=t.size, tbase=t.max() - t.min(), pmin=pmin, pmax=pmax, snr=np.nan,
                                skipped="HZ period range cannot hold 3 transits"))
            break
        s = peak_summary(res, t, y, w, rad, mass)
        s.update(tic=tic, pass_=npass, tmag=tmag, teff=teff, radius=rad, mass=mass, n_sectors=len(np.unique(sec)),
                 n_points=t.size, tbase=t.max() - t.min(), window=window,
                 p_hz_rv=hz["recent_venus"], p_hz_rg=hz["runaway_gh"], p_hz_mg=hz["max_gh"], p_hz_em=hz["early_mars"],
                 sectors=",".join(map(str, np.unique(sec))), nfreq=res["freqs"].size, pmin=pmin,
                 pmax=min(pmax, 150.0, (t.max() - t.min()) / 2), tobs=tobs, skipped="")
        s["insol"] = float(insolation(s["period"], teff, rad, mass))
        s["rp_rearth"] = float(np.sqrt(max(s["depth_ppm"], 0) * 1e-6) * rad * 109.1)
        out.append(s)
        if verbose:
            print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in s.items()}))
        # mask this signal before the next pass
        P, tm, d = s["period"], s["epoch"], s["duration_h"] / 24
        ph = np.abs(((t - tm + P / 2) % P) - P / 2)
        m = ph > 0.75 * d
        t, y, w, sec = t[m], y[m], w[m], sec[m]
    return out


def load_star_rows(lcdir, tic):
    rows = []
    for fpath in sorted(Path(lcdir).glob("s*.parquet")):
        tab = pq.read_table(fpath, filters=[("tic_id", "=", tic)])
        rows += tab.to_pylist()
    return rows


if __name__ == "__main__":
    if sys.argv[1] == "--tic":
        tic = int(sys.argv[2]); rows = load_star_rows(sys.argv[3], tic)
        t0 = time.time(); run_star(tic, rows, verbose=True); print("time", time.time() - t0)
        sys.exit()
    shard_dir, out_dir = Path(sys.argv[1]), Path(sys.argv[2]); out_dir.mkdir(parents=True, exist_ok=True)
    args = sys.argv[3:]
    nmin, nmax = 1, 999
    if args and args[0] == "--nsec":
        nmin, nmax = int(args[1]), int(args[2]); args = args[3:]
    shards = args or sorted(p.stem for p in shard_dir.glob("shard*.parquet"))
    for sh in shards:
        target = out_dir / f"{sh}_n{nmin}-{nmax}.csv"
        if target.exists():
            continue
        t0 = time.time()
        tab = pq.read_table(shard_dir / f"{sh}.parquet").to_pandas()
        nsec = tab.groupby("tic_id").sector.nunique()
        keep = nsec[(nsec >= nmin) & (nsec <= nmax)].index
        tab = tab[tab.tic_id.isin(keep)]
        res = []
        for tic, g in tab.groupby("tic_id"):
            try:
                res += run_star(int(tic), g.to_dict("records"))
            except Exception as exc:
                print("fail", tic, repr(exc), flush=True)
        pd.DataFrame(res).to_csv(str(target) + ".tmp", index=False)
        Path(str(target) + ".tmp").rename(target)
        print(f"{sh} n{nmin}-{nmax}: {tab.tic_id.nunique()} stars, {len(res)} rows, {time.time()-t0:.0f}s", flush=True)
