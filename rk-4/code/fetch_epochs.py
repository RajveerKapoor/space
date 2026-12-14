"""Download Gaia DR4 epoch astrometry + photometry (Bhumi / Flatiron mirror) for every source in
gaiadr4.vari_microlensing (1,360 events). One HDF5 per source, skipped if already present.

usage: python fetch_epochs.py <vari_microlensing.csv> <outdir> [nthreads]
"""
import concurrent.futures as cf
import hashlib
import os
import sys
import time
import urllib.request

import pandas as pd

URL = "https://bhumi.flatironinstitute.org/dr4/api/download/{sid}"


def fetch(sid, outdir, tries=5):
    out = os.path.join(outdir, f"{sid}.h5")
    if os.path.exists(out) and os.path.getsize(out) > 1000:
        return sid, "cached"
    for k in range(tries):
        try:
            req = urllib.request.Request(URL.format(sid=sid), headers={"User-Agent": "gaia-dr4-ulens-audit/1.0"})
            with urllib.request.urlopen(req, timeout=120) as r:
                data = r.read()
            if len(data) < 1000 or data[:4] != b"\x89HDF":
                raise IOError(f"not HDF5 ({len(data)} bytes)")
            with open(out + ".part", "wb") as f:
                f.write(data)
            os.replace(out + ".part", out)
            return sid, hashlib.sha256(data).hexdigest()[:16]
        except Exception as e:  # noqa: BLE001
            err = str(e)
            time.sleep(2 * (k + 1))
    return sid, "FAILED " + err


def main(csv, outdir, nthreads=4):
    ids = pd.read_csv(csv).source_id.astype("int64").tolist()
    os.makedirs(outdir, exist_ok=True)
    done = fail = 0
    with cf.ThreadPoolExecutor(nthreads) as ex:
        for sid, status in ex.map(lambda s: fetch(s, outdir), ids):
            if status.startswith("FAILED"):
                fail += 1
                print(sid, status, flush=True)
            else:
                done += 1
            if (done + fail) % 100 == 0:
                print(f"{done + fail}/{len(ids)} ({fail} failed)", flush=True)
    print(f"finished: {done} ok, {fail} failed")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 4)
