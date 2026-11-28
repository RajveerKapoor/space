"""Diagnostics for one candidate: python vet.py SHARD_DIR TIC PERIOD EPOCH DUR_H OUT_PREFIX [--centroids]

Writes OUT_PREFIX.png and OUT_PREFIX.json with per-transit depths, per-sector depths, odd/even,
secondary, centroid and background statistics.
"""
import sys, json
from pathlib import Path
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent))
from search import prepare, clean
from rk3lib import t14_central, mass_from_radius, hz_periods, insolation

REPO = "datasets/nyu-planet-finders/tess-spoc-ffi-binned"


def load(shard_dir, tic):
    f = Path(shard_dir) / f"shard{tic % 64:02d}.parquet"
    return pq.read_table(f, filters=[("tic_id", "=", tic)]).to_pylist()


def fetch_aux(rows):
    from huggingface_hub import HfFileSystem
    fs = HfFileSystem(); aux = {}
    for r in rows:
        p = pq.ParquetFile(fs.open(f"{REPO}/s{r['sector']:04d}.parquet", "rb", block_size=8 * 2**20))
        tab = p.read_row_group(r["rg"], columns=["tic_id", "time", "centr_x", "centr_y", "bkg"]).slice(r["row"], 1)
        d = tab.to_pylist()[0]
        assert d["tic_id"] == r["tic_id"]
        aux[r["sector"]] = {k: np.asarray(d[k], float) for k in ("time", "centr_x", "centr_y", "bkg")}
    return aux


def wmean(y, w):
    return (np.sum(w * y) / np.sum(w), 1 / np.sqrt(np.sum(w))) if len(y) else (np.nan, np.nan)


def main():
    shard_dir, tic, P, T0, dur_h, out = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
    want_aux = "--centroids" in sys.argv
    rows = load(shard_dir, tic)
    meta = rows[0]; teff, rad, tmag = meta["teff"], meta["radius"], meta["tmag"]
    mass = float(mass_from_radius(rad)); hz = hz_periods(teff, rad, mass)
    t, f, e, sec = prepare(rows)
    window = float(np.clip(3 * t14_central(1.25 * hz["early_mars"], rad, mass), 0.5, 1.0))
    t, y, w, sec = clean(t, f, e, sec, window)
    dur = dur_h / 24
    ep = np.round((t - T0) / P); dt = t - (T0 + ep * P)
    intr = np.abs(dt) < dur / 2
    res = dict(tic=tic, period=P, epoch=T0, duration_h=dur_h, tmag=tmag, teff=teff, radius=rad, mass=mass,
               insol=float(insolation(P, teff, rad, mass)), hz=hz)
    d, de = wmean(-y[intr], w[intr]); res["depth_ppm"] = d * 1e6; res["depth_err_ppm"] = de * 1e6
    # per transit
    per = []
    for k in np.unique(ep[intr]):
        m = intr & (ep == k)
        dk, ek = wmean(-y[m], w[m])
        per.append(dict(epoch=int(k), tmid=float(T0 + k * P), sector=int(np.median(sec[m])), n=int(m.sum()),
                        depth_ppm=dk * 1e6, err_ppm=ek * 1e6))
    res["transits"] = per
    dk = np.array([p["depth_ppm"] for p in per]); ek = np.array([p["err_ppm"] for p in per])
    res["chi2_transits"] = float(np.sum(((dk - res["depth_ppm"]) / ek) ** 2)); res["dof_transits"] = len(per) - 1
    # per sector
    res["sectors"] = {int(s): dict(zip(("depth_ppm", "err_ppm"), [v * 1e6 for v in wmean(-y[intr & (sec == s)], w[intr & (sec == s)])]))
                      for s in np.unique(sec[intr])}
    odd = intr & (ep % 2 == 1); even = intr & (ep % 2 == 0)
    o, oe = wmean(-y[odd], w[odd]); ev, eve = wmean(-y[even], w[even])
    res["odd_ppm"], res["even_ppm"], res["oe_sigma"] = o * 1e6, ev * 1e6, float(abs(o - ev) / np.hypot(oe, eve))
    ph = ((t - T0) / P) % 1
    secm = np.abs(ph - 0.5) < (dur / P) / 2
    s_, se_ = wmean(-y[secm], w[secm]); res["secondary_ppm"], res["secondary_sigma"] = s_ * 1e6, float(s_ / se_)
    # local out-of-transit noise in transit-length windows
    oot = (np.abs(dt) > dur) & (np.abs(dt) < 4 * dur)
    res["oot_mean_ppm"] = float(wmean(-y[oot], w[oot])[0] * 1e6)

    fig = plt.figure(figsize=(15, 11))
    gs = fig.add_gridspec(4, 4, hspace=0.45, wspace=0.3)
    ax = fig.add_subplot(gs[0, :])
    ax.plot(t, y * 1e3, ",", color="0.4")
    for p in per:
        ax.axvline(p["tmid"], color="r", alpha=0.3, lw=0.8)
    ax.set_xlabel("BTJD"); ax.set_ylabel("flux - 1 [ppt]")
    ax.set_title(f"TIC {tic}  Tmag {tmag:.2f}  Teff {teff:.0f} K  R {rad:.3f}  |  P = {P:.5f} d  T0 = {T0:.4f}  "
                 f"dur {dur_h:.2f} h  depth {res['depth_ppm']:.0f}±{res['depth_err_ppm']:.0f} ppm  S = {res['insol']:.2f} S_earth")
    lo, hi = np.percentile(y * 1e3, [0.2, 99.8]); ax.set_ylim(lo * 1.5, hi * 1.5)
    # phase fold
    ax = fig.add_subplot(gs[1, :2])
    xx = dt * 24; m = np.abs(xx) < 5 * dur_h
    ax.plot(xx[m], y[m] * 1e3, ".", ms=2, color="0.6")
    bins = np.linspace(-5 * dur_h, 5 * dur_h, 41); idx = np.digitize(xx[m], bins)
    bx = [xx[m][idx == i].mean() for i in range(1, len(bins)) if np.sum(idx == i) > 3]
    by = [np.average(y[m][idx == i], weights=w[m][idx == i]) * 1e3 for i in range(1, len(bins)) if np.sum(idx == i) > 3]
    ax.plot(bx, by, "o-", color="C3"); ax.axvspan(-dur_h / 2, dur_h / 2, color="C3", alpha=0.1)
    ax.set_xlabel("hours from mid-transit"); ax.set_ylabel("ppt"); ax.set_title("phase-folded")
    ax.set_ylim(np.nanmin(by) - 3 * np.std(by), np.nanmax(by) + 3 * np.std(by))
    # odd / even / secondary
    ax = fig.add_subplot(gs[1, 2])
    for lab, mm, c in (("odd", ep % 2 == 1, "C0"), ("even", ep % 2 == 0, "C1")):
        sel = m & mm; ii = np.digitize(xx[sel], bins)
        ax.plot([xx[sel][ii == i].mean() for i in range(1, len(bins)) if np.sum(ii == i) > 3],
                [np.average(y[sel][ii == i], weights=w[sel][ii == i]) * 1e3 for i in range(1, len(bins)) if np.sum(ii == i) > 3],
                "o-", ms=3, color=c, label=lab)
    ax.legend(); ax.set_title(f"odd/even  {res['oe_sigma']:.1f} sigma"); ax.set_xlabel("h")
    ax = fig.add_subplot(gs[1, 3])
    ds = (ph - 0.5) * P * 24; ms_ = np.abs(ds) < 5 * dur_h; ii = np.digitize(ds[ms_], bins)
    ax.plot(ds[ms_], y[ms_] * 1e3, ".", ms=2, color="0.7")
    ax.plot([ds[ms_][ii == i].mean() for i in range(1, len(bins)) if np.sum(ii == i) > 3],
            [np.average(y[ms_][ii == i], weights=w[ms_][ii == i]) * 1e3 for i in range(1, len(bins)) if np.sum(ii == i) > 3], "o-", color="C2")
    ax.set_title(f"phase 0.5: {res['secondary_ppm']:.0f} ppm ({res['secondary_sigma']:.1f} sigma)"); ax.set_xlabel("h")
    ax.set_ylim(np.nanmin(by) - 3 * np.std(by), np.nanmax(by) + 3 * np.std(by))
    # individual transits (up to 8 strongest coverage)
    order = sorted(per, key=lambda p: -p["n"])[:8]
    for j, p in enumerate(sorted(order, key=lambda p: p["tmid"])):
        ax = fig.add_subplot(gs[2 + j // 4, j % 4])
        mm = np.abs(t - p["tmid"]) < 4 * dur
        ax.plot((t[mm] - p["tmid"]) * 24, y[mm] * 1e3, "o-", ms=3, color="k", lw=0.5)
        ax.axvspan(-dur_h / 2, dur_h / 2, color="C3", alpha=0.15)
        ax.set_title(f"S{p['sector']} BTJD {p['tmid']:.2f}  {p['depth_ppm']:.0f}±{p['err_ppm']:.0f}", fontsize=9)
    if want_aux:
        aux = fetch_aux(rows)
        cx, cy, bk, tt = [], [], [], []
        for s, a in aux.items():
            ok = np.isfinite(a["centr_x"]) & np.isfinite(a["bkg"])
            tt.append(a["time"][ok]); cx.append(a["centr_x"][ok] - np.median(a["centr_x"][ok]))
            cy.append(a["centr_y"][ok] - np.median(a["centr_y"][ok])); bk.append(a["bkg"][ok] - np.median(a["bkg"][ok]))
        tt, cx, cy, bk = map(np.concatenate, (tt, cx, cy, bk))
        e2 = np.round((tt - T0) / P); d2 = tt - (T0 + e2 * P)
        i2 = np.abs(d2) < dur / 2; o2 = (np.abs(d2) > dur) & (np.abs(d2) < 4 * dur)
        for name, v in (("centr_x", cx), ("centr_y", cy), ("bkg", bk)):
            diff = np.mean(v[i2]) - np.mean(v[o2])
            err = np.std(v[o2]) * np.sqrt(1 / max(i2.sum(), 1) + 1 / max(o2.sum(), 1))
            res[f"{name}_shift"] = float(diff); res[f"{name}_sigma"] = float(diff / err) if err > 0 else np.nan
    fig.savefig(out + ".png", dpi=90, bbox_inches="tight")
    Path(out + ".json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({k: v for k, v in res.items() if k not in ("transits", "sectors")}, default=float))


if __name__ == "__main__":
    main()
