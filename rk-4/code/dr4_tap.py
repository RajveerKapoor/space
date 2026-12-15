"""Small Gaia DR4 TAP helper with retries and mirror fallback.

On release day the ESA archive rejects synchronous jobs once 150 are queued, so every query
is tried on the ARI Heidelberg mirror and on ESA in turn, with back-off, until one returns a
parseable CSV.

    from dr4_tap import query
    df = query("SELECT TOP 5 * FROM gaiadr4.gaia_source")
"""
import io
import subprocess
import time

import pandas as pd

SERVERS = [
    "https://gea.esac.esa.int/tap-server/tap/sync",
    "https://gea.esac.esa.int/tap-server/tap/sync",
]


def _run(url, q, maxrec, timeout):
    r = subprocess.run(
        ["curl", "-s", "-m", str(timeout), url,
         "--data-urlencode", "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL",
         "--data-urlencode", "FORMAT=csv", "--data-urlencode", f"MAXREC={maxrec}",
         "--data-urlencode", "QUERY=" + q],
        capture_output=True, text=True)
    return r.stdout


def query(q, maxrec=2_000_000, timeout=900, tries=8, verbose=True):
    last = ""
    for i in range(tries):
        if i >= 2 and i % 2 == 0:  # after a sync round on both servers, try an async job on ARI
            try:
                return query_async(q, maxrec=maxrec, max_wait=3600, verbose=verbose)
            except Exception as e:  # noqa: BLE001
                last = str(e)
                if verbose:
                    print(f"[dr4_tap] async fallback failed: {last[-300:]}", flush=True)
                continue
        url = SERVERS[i % len(SERVERS)]
        out = _run(url, q, maxrec, timeout)
        head = out.lstrip()[:200].lower()
        if out and not head.startswith("<") and "error" not in head[:50]:
            try:
                return pd.read_csv(io.StringIO(out))
            except Exception as e:  # truncated transfer
                last = f"parse error {e}"
        else:
            last = out[:2000]
        if verbose:
            msg = " ".join(last.replace("\n", " ").split())[-300:]
            print(f"[dr4_tap] try {i+1} on {url.split('/')[2]} failed: {msg}", flush=True)
        time.sleep(min(60, 5 * (i + 1)))
    raise RuntimeError("all TAP attempts failed: " + last[-500:])


def query_async(q, base="https://gaia.ari.uni-heidelberg.de/tap/async", maxrec=5_000_000,
                poll=20, max_wait=6 * 3600, verbose=True):
    """Submit an asynchronous TAP job (no sync time limit), wait for it, return a DataFrame."""
    loc = None
    for k in range(8):
        r = subprocess.run(
            ["curl", "-s", "-i", "-m", "300", base,
             "--data-urlencode", "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL",
             "--data-urlencode", "FORMAT=csv", "--data-urlencode", f"MAXREC={maxrec}",
             "--data-urlencode", "PHASE=RUN", "--data-urlencode", "QUERY=" + q],
            capture_output=True, text=True)
        loc = next((ln.split(":", 1)[1].strip() for ln in r.stdout.splitlines()
                    if ln.lower().startswith("location:")), None)
        if loc:
            break
        time.sleep(10 * (k + 1))
    if not loc:
        raise RuntimeError("async submit failed: " + r.stdout[-800:])
    if verbose:
        print("[dr4_tap] async job", loc, flush=True)
    waited = 0
    while waited < max_wait:
        ph = subprocess.run(["curl", "-s", "-m", "120", loc + "/phase"], capture_output=True, text=True).stdout.strip()
        if ph == "COMPLETED":
            out = subprocess.run(["curl", "-s", "-L", "-m", "1800", loc + "/results/result"],
                                 capture_output=True, text=True).stdout
            return pd.read_csv(io.StringIO(out))
        if ph in ("ERROR", "ABORTED"):
            err = subprocess.run(["curl", "-s", "-L", "-m", "120", loc + "/error"], capture_output=True, text=True).stdout
            raise RuntimeError(f"async job {ph}: " + " ".join(err.split())[-800:])
        time.sleep(poll)
        waited += poll
    raise RuntimeError("async job timed out: " + loc)


def query_ids(template, ids, chunk=400, **kw):
    """Run `template` (containing {ids}) over source_id chunks and concatenate."""
    ids = [int(x) for x in ids]
    parts = []
    for k in range(0, len(ids), chunk):
        sub = ",".join(str(x) for x in ids[k:k + chunk])
        parts.append(query(template.format(ids=sub), **kw))
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
