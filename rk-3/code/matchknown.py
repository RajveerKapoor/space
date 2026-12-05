"""Classify search detections against the compiled table of known TESS signals.

A detection matches a known signal on the same TIC when P_det / P_known is within 0.5% of
n or 1/n for n = 1..5.  Hosts with known entries but no period match are labelled separately;
TESS-SPOC FFI TCE hosts have no period in our table and are labelled 'ffi-tce-host'.
Usage: python matchknown.py DETECTIONS.csv KNOWN.csv OUT.csv
"""
import sys
import numpy as np
import pandas as pd

det = pd.read_csv(sys.argv[1]); known = pd.read_csv(sys.argv[2], low_memory=False)
known = known[known.tic.isin(det.tic.unique())]
by_tic = {t: g for t, g in known.groupby("tic")}
ratios = np.array([1, 2, 3, 4, 5, 1 / 2, 1 / 3, 1 / 4, 1 / 5, 3 / 2, 2 / 3])


def classify(row):
    g = by_tic.get(row.tic)
    if g is None:
        return pd.Series(dict(known_class="new", known_match="", known_sources=""))
    per = g.dropna(subset=["period"])
    per = per[per.period > 0]
    if len(per):
        r = row.period / per.period.to_numpy()
        best = np.min(np.abs(r[:, None] / ratios[None, :] - 1), axis=1)
        hit = per[best < 0.005]
        if len(hit):
            return pd.Series(dict(known_class="known-signal", known_match=";".join(hit.label.astype(str).head(4)),
                                  known_sources=",".join(sorted(set(g.source)))))
        # integer multiples of a known short-period signal (e.g. harmonics of an eclipsing binary that the
        # detrending did not fully remove): |P_det/P_known - n| < 0.02 for n <= 300
        r = row.period / per.period.to_numpy()
        n = np.round(r)
        alias = per[(n >= 2) & (n <= 300) & (np.abs(r - n) < 0.02)]
        if len(alias):
            return pd.Series(dict(known_class="known-signal-alias", known_match=";".join(
                f"{l}(P={p:.5f},n={int(round(row.period / p))})" for l, p in zip(alias.label.astype(str).head(3), alias.period.head(3))),
                known_sources=",".join(sorted(set(g.source)))))
    srcs = set(g.source)
    cls = "ffi-tce-host" if srcs == {"SPOC-FFI-TCE"} else "known-host-other-signal"
    return pd.Series(dict(known_class=cls, known_match="", known_sources=",".join(sorted(srcs))))


out = pd.concat([det, det.apply(classify, axis=1)], axis=1)
out.to_csv(sys.argv[3], index=False)
print(out.known_class.value_counts())
