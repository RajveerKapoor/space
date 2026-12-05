"""Regroup the per-sector cool-dwarf files into NSHARD files keyed by TIC modulo NSHARD,
so that each shard holds every sector of its stars.  Usage: python reshard.py LC_DIR SHARD_DIR"""
import sys
from pathlib import Path
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

NSHARD = 64
lc, out = Path(sys.argv[1]), Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
files = sorted(lc.glob("s*.parquet"))
writers = {}
schema = None
for f in files:
    tab = pq.read_table(f)
    if schema is None:
        schema = tab.schema
    tab = tab.select(schema.names).cast(schema)
    key = pc.bit_wise_and(tab["tic_id"], pa.scalar(NSHARD - 1, pa.int64())).to_numpy()
    for k in range(NSHARD):
        idx = np.flatnonzero(key == k)
        if idx.size == 0:
            continue
        if k not in writers:
            writers[k] = pq.ParquetWriter(out / f"shard{k:02d}.parquet", schema, compression="zstd")
        writers[k].write_table(tab.take(pa.array(idx)))
    print(f.name, len(tab), flush=True)
for w in writers.values():
    w.close()
