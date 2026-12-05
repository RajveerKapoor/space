"""False-alarm calibration: write flux-inverted copies of search shards.

Each sector's light curve is first cleaned of flares in its true orientation (points > 3 sigma above a 1-day running
median, plus the two following bins, are dropped), then inverted about its median: f -> 2 median(f) - f. Real
transits become bumps, which the box search ignores, so any "transit" the unchanged pipeline finds in the inverted
data is a false alarm made by noise or systematics.

Usage: python inverted_shards.py SHARD_DIR OUT_DIR shard00 [shard01 ...]
Then run search.py on OUT_DIR, apply rank.py's cuts and vet_batch.py exactly as for the real data
(see false_alarm.py).
"""
import sys
from pathlib import Path
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.ndimage import median_filter


def invert_row(r):
    t = np.asarray(r["time"], float); f = np.asarray(r["flux"], float); e = np.asarray(r["flux_err"], float)
    ok = np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0)
    t, f, e = t[ok], f[ok], e[ok]
    if t.size < 100:
        return None
    trend = median_filter(f, size=49, mode="nearest")            # ~1 day of 30-min bins
    res = f - trend
    sig = 1.4826 * np.median(np.abs(res - np.median(res)))
    bad = res > 3 * sig
    bad[1:] |= bad[:-1].copy(); bad[1:] |= bad[:-1].copy()      # flag the two following bins too
    t, f, e = t[~bad], f[~bad], e[~bad]
    med = np.median(f)
    r = dict(r); r["time"] = t.tolist(); r["flux"] = (2 * med - f).astype(np.float32).tolist(); r["flux_err"] = e.astype(np.float32).tolist()
    return r


def main():
    src, dst = Path(sys.argv[1]), Path(sys.argv[2]); dst.mkdir(parents=True, exist_ok=True)
    for sh in sys.argv[3:]:
        tab = pq.read_table(src / f"{sh}.parquet")
        rows = [x for x in (invert_row(r) for r in tab.to_pylist()) if x is not None]
        out = pa.Table.from_pylist(rows, schema=tab.schema)
        pq.write_table(out, dst / f"{sh}.parquet", row_group_size=2000)
        print(sh, tab.num_rows, "->", out.num_rows, flush=True)


if __name__ == "__main__":
    main()
