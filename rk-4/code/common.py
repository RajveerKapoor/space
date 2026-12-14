"""File discovery and the Gaia DR4 microlensing table."""
import glob
import os
import re

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
ML_TABLE = os.path.join(ROOT, "rk-3", "results", "blackhole", "dr4", "vari_microlensing.csv")
DIRS = [os.path.join(ROOT, "rk-4", "data", "epoch"), os.path.join(ROOT, "gaia-dr4-epoch"),
        os.path.join(ROOT, "gaia-dr4-epoch", "sample")]
T0PAR_OFFSET = 5197.5  # paczynski2_t0_parallax is JD - 2450000; epoch times are JD - 2455197.5


def ml_table():
    d = pd.read_csv(ML_TABLE)
    d["source_id"] = d.source_id.astype("int64")
    d["t0par"] = d.paczynski2_t0_parallax - T0PAR_OFFSET
    return d.set_index("source_id")


def epoch_files():
    """source_id -> HDF5 path (first found)."""
    out = {}
    for d in DIRS:
        for p in glob.glob(os.path.join(d, "*.h5")):
            m = re.search(r"(\d{15,20})\.h5$", os.path.basename(p))
            if m:
                out.setdefault(int(m.group(1)), p)
    return out
