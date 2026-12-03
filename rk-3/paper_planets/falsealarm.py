"""False-alarm rate of the RK-3 search from inverted light curves.

The unchanged pipeline (code/search.py, then code/triage.py: rank.py cuts, vet_batch.py metrics, automatic flags)
was run on flux-inverted copies of the same stars (code/inverted_shards.py). Real dips become bumps, which a box
search for dips ignores, so whatever survives is produced by noise and systematics. This script compares the
inverted survivors with the real ones from the same stars and writes the paper's macros.

Usage: python falsealarm.py ../work ../work/inv build/falsealarm_macros.tex
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

CAND_TICS = [252947361, 306404119, 30438054, 52176526, 219066321, 257023960, 4301086, 444060135, 198554292]
N_SEARCHED_ALL, N_AUTO_ALL = 73546, 244


def counts(det_files, vetted, tics):
    det = pd.concat([pd.read_csv(f) for f in det_files if f.stat().st_size > 10], ignore_index=True)
    det = det[det.tic.isin(tics)]
    searched = det.loc[~det.get("skipped", pd.Series(False, index=det.index)).fillna(False).astype(bool), "tic"].nunique()
    v = vetted[vetted.tic.isin(tics)]
    return searched, v, v[v.auto_pass]


def fmt_snr(x):
    return ", ".join(f"{s:.1f}" for s in sorted(x, reverse=True))


def main(work, inv, out):
    work, inv = Path(work), Path(inv)
    shards = sorted(p.stem for p in (inv / "shards").glob("shard*.parquet"))
    tics = set()
    for sh in shards:
        tics |= set(pq.read_table(inv / "shards" / f"{sh}.parquet", columns=["tic_id"]).column(0).to_pylist())
    real_files = [f for sh in shards for f in sorted((work / "det").glob(f"{sh}_n*.csv"))]
    inv_files = [f for sh in shards for f in sorted((inv / "det").glob(f"{sh}_n*.csv"))]
    rs, rv, ra = counts(real_files, pd.read_csv(work / "triage" / "vetted_all.csv"), tics)
    is_, iv, ia = counts(inv_files, pd.read_csv(inv / "triage" / "vetted_all.csv"), tics)
    # signals in the habitable-zone period range with a plausible planet size, as for the candidates
    hz = lambda d: d[(d.rp_rearth < 16)]
    allv = pd.read_csv(work / "triage" / "vetted_all.csv")
    summ = pd.read_csv(Path(__file__).parent / "build" / "summary.csv")
    allv["dP"] = np.abs(allv.period / allv.tic.map(dict(zip(summ.tic, summ.P))) - 1)
    cand = allv[allv.tic.isin(CAND_TICS)].sort_values("dP").drop_duplicates("tic")   # the row of the candidate signal
    snr_c = cand.snr.to_numpy()
    print(f"shards {shards}: {len(tics)} stars; searched real {rs}, inverted {is_}")
    print(f"screened & unmatched: real {len(rv)}, inverted {len(iv)}")
    print(f"auto-pass: real {len(ra)}, inverted {len(ia)}")
    print("inverted auto-pass SNRs:", fmt_snr(ia.snr))
    print("real auto-pass SNRs:", fmt_snr(ra.snr))
    print("candidate SNRs:", dict(zip(cand.tic, cand.snr.round(1))))
    pd.set_option("display.width", 250)
    if len(ia):
        print(ia[["tic", "period", "snr", "depth_local_ppm", "duration_h", "n_tr", "rp_rearth", "insol", "tmag",
                  "n_sectors"]].round(2).to_string(index=False))
    # rates and the expected number of false alarms in the full search
    f_scr = len(iv) / max(len(rv), 1)
    f_auto = len(ia) / max(len(ra), 1)
    exp_auto = len(ia) / is_ * N_SEARCHED_ALL
    above = lambda s: int((ia.snr >= s).sum())
    s_med = float(np.median(snr_c))
    exp_above_med = above(s_med) / is_ * N_SEARCHED_ALL
    print(f"fraction: screened {f_scr:.3f}, auto-pass {f_auto:.3f}; expected false auto-pass in full search "
          f"{exp_auto:.1f} of {N_AUTO_ALL}; with SNR >= {s_med:.2f} (median candidate): {exp_above_med:.1f}")
    nstar = f"{is_:,}".replace(",", "\\,")
    ftxt = (f"I ran it on {len(shards)} of the 64 shards, {nstar} searched stars ({100 * is_ / N_SEARCHED_ALL:.0f}\\% of the "
            f"sample). The inverted light curves gave {len(iv)} screened signals against {len(rv)} real ones from the same "
            f"stars, and {len(ia)} passed the automatic vetting against {len(ra)} real ones. ")
    if len(ia):
        ftxt += (f"Scaled to the whole search, about {exp_auto:.0f} of the 244 automatically vetted signals are expected to "
                 f"be noise ({100 * f_auto:.0f}\\%). The inverted survivors have SNR {fmt_snr(ia.snr)}; "
                 f"the nine candidates have SNR {snr_c.min():.1f}--{snr_c.max():.1f} (median {s_med:.1f}), and "
                 f"{above(s_med)} inverted survivors reach that median, i.e.\\ about {exp_above_med:.0f} in the full "
                 f"search. The later tests "
                 f"(out-of-sample transits, the stellar-density prior, \\texttt{{TRICERATOPS}}) were what removed them, "
                 f"which is why a candidate with no out-of-sample transit remains a candidate.")
    else:
        ftxt += ("None survived, so fewer than about "
                 f"{3 / is_ * N_SEARCHED_ALL:.0f} of the 244 automatically vetted signals are expected to be noise "
                 "(95\\% upper limit).")
    fabs = (f"Running the pipeline on inverted light curves gives an expected {exp_auto:.0f} noise signals among the "
            f"244 that passed automatic vetting." if len(ia) else
            f"Running the pipeline on inverted light curves of {100 * is_ / N_SEARCHED_ALL:.0f}\\% of the sample produced "
            "no false alarm that passed automatic vetting.")
    Path(out).write_text("\\newcommand{\\FAabstract}{" + fabs + "}\n\\newcommand{\\FAtext}{" + ftxt + "}\n")
    print(Path(out).read_text())


if __name__ == "__main__":
    main(*sys.argv[1:4])
