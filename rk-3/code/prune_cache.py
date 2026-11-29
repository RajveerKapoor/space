"""Keep the TESScut cutout cache bounded: delete cutouts more than 2 arcmin from every star in KEEP (TIC IDs:
candidates, controls, and the shortlist entries not yet tested), and any truncated cached FITS file.
The cache filled the session's disk once (LOG.md, Section 29.1). Usage: python prune_cache.py TIC [TIC ...]"""
import sys, json, glob, math, os
import requests
from astropy.io import fits

keep = [str(int(x)) for x in sys.argv[1:]]
req = {"service": "Mast.Catalogs.Filtered.Tic", "format": "json",
       "params": {"columns": "ID,ra,dec", "filters": [{"paramName": "ID", "values": keep}]}}
pos = [(d["ra"], d["dec"]) for d in requests.post("https://mast.stsci.edu/api/v0/invoke",
                                                   data={"request": json.dumps(req)}, timeout=120).json()["data"]]
root = os.path.join(os.path.dirname(__file__), "..", "work")
freed = n = 0
for f in glob.glob(os.path.join(root, "tesscut_cache", "cut_*.fits")):
    p = os.path.basename(f).split("_"); ra, dec = float(p[1]), float(p[2])
    near = any(math.hypot((ra - a) * math.cos(math.radians(dec)), dec - b) * 3600 < 120 for a, b in pos)
    ok = True
    if near:
        try:
            with fits.open(f) as h:
                h[1].data.shape
        except Exception:
            ok = False
    if not near or not ok:
        freed += os.path.getsize(f); os.remove(f); n += 1
print(f"kept positions: {len(pos)}; removed {n} cutouts, {freed / 1e9:.1f} GB")
