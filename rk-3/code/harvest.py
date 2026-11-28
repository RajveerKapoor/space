"""Harvest cool-dwarf TESS-SPOC FFI light curves (Sectors 1-81) from the
nyu-planet-finders/tess-spoc-ffi-binned Parquet mirror on Hugging Face.

Only the rows of stars with Teff <= 4000 K and R <= 0.65 R_sun (TIC values
stored in the light-curve headers) are kept.  Only the time, flux and
flux_err columns are downloaded; the row-group index of every kept row is
recorded so that centroid and background columns can be fetched later for
candidates.

Usage: python harvest.py OUTDIR [first_sector last_sector]
"""
import sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from huggingface_hub import HfFileSystem

REPO = "datasets/nyu-planet-finders/tess-spoc-ffi-binned"
TEFF_MAX, RAD_MAX, TMAG_MAX = 4000.0, 0.65, 16.5
META = ["tic_id", "tmag", "teff", "radius"]
LC = ["tic_id", "time", "flux", "flux_err"]


def open_file(fs, sector):
    return pq.ParquetFile(fs.open(f"{REPO}/s{sector:04d}.parquet", "rb", block_size=8 * 2**20))


def harvest(sector, out):
    target = out / f"s{sector:04d}.parquet"
    if target.exists():
        return
    t0 = time.time()
    fs = HfFileSystem()
    nrg = open_file(fs, sector).metadata.num_row_groups

    def meta(i):
        p = open_file(HfFileSystem(), sector)
        return i, p.read_row_group(i, columns=META).to_pandas()

    with ThreadPoolExecutor(8) as pool:
        metas = dict(pool.map(meta, range(nrg)))
    wanted = {}
    for i, m in metas.items():
        sel = (m.teff <= TEFF_MAX) & (m.radius <= RAD_MAX) & (m.tmag <= TMAG_MAX)
        if sel.any():
            wanted[i] = np.flatnonzero(sel.to_numpy())

    def lc(i):
        p = open_file(HfFileSystem(), sector)
        tab = p.read_row_group(i, columns=LC).take(pa.array(wanted[i]))
        m = metas[i].iloc[wanted[i]].reset_index(drop=True)
        tab = tab.append_column("tmag", pa.array(m.tmag.to_numpy()))
        tab = tab.append_column("teff", pa.array(m.teff.to_numpy()))
        tab = tab.append_column("radius", pa.array(m.radius.to_numpy()))
        tab = tab.append_column("rg", pa.array(np.full(len(m), i, dtype=np.int16)))
        tab = tab.append_column("row", pa.array(wanted[i].astype(np.int32)))
        return tab

    with ThreadPoolExecutor(8) as pool:
        tabs = list(pool.map(lc, sorted(wanted)))
    tab = pa.concat_tables(tabs)
    tab = tab.append_column("sector", pa.array(np.full(len(tab), sector, dtype=np.int16)))
    pq.write_table(tab, str(target) + ".tmp", compression="zstd")
    Path(str(target) + ".tmp").rename(target)
    ntot = sum(len(m) for m in metas.values())
    print(f"sector {sector}: {len(tab)} cool dwarfs of {ntot} stars, {len(wanted)}/{nrg} row groups, "
          f"{time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    out = Path(sys.argv[1]); out.mkdir(parents=True, exist_ok=True)
    a, b = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (1, 81)
    for s in range(a, b + 1):
        for attempt in range(4):
            try:
                harvest(s, out); break
            except Exception as exc:  # network hiccups: retry with backoff
                print(f"sector {s} attempt {attempt}: {exc!r}", flush=True)
                time.sleep(10 * (attempt + 1))
