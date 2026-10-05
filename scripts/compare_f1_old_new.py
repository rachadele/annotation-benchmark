#!/usr/bin/env python
"""Compare query-level F1 and accuracy of a new score/ run with the old pipeline, set by set.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python scripts/compare_f1_old_new.py \
        --new <new results .../ref_500> --old <old results .../ref_500> --cutoffs 0 0.25 --out <dir>
For each cutoff and each <method>/<study>/<ref>/<query> present in both, reads the query-level columns macro_f1,
weighted_f1, micro_f1 and overall_accuracy (repeated on every row) from label_transfer_metrics/*.summary.scores.tsv.gz.
Writes <out>/f1_old_vs_new.tsv (one row per set and cutoff), <out>/f1_summary.tsv (per method, cutoff and metric:
mean old, mean new, mean difference, sets where new is lower or higher by more than --tol) and <out>/f1_manifest.json.
"""
import argparse, glob, json, os, datetime, hashlib
from concurrent.futures import ThreadPoolExecutor
import pandas as pd

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--new", required=True)
ap.add_argument("--old", required=True)
ap.add_argument("--cutoffs", nargs="+", default=["0", "0.25"])
ap.add_argument("--out", required=True)
ap.add_argument("--tol", type=float, default=1e-9)
ap.add_argument("--threads", type=int, default=8)
args = ap.parse_args()
os.makedirs(args.out, exist_ok=True)
METRICS = ["macro_f1", "weighted_f1", "micro_f1", "overall_accuracy"]


def read(path):
    f = glob.glob(f"{path}/label_transfer_metrics/*.summary.scores.tsv.gz")
    if not f:
        return None
    return pd.read_csv(f[0], sep="\t", nrows=1, usecols=METRICS).iloc[0]


def one(job):
    cutoff, rel = job
    n = read(f"{args.new}/cutoff_{cutoff}/{rel}")
    o = read(f"{args.old}/cutoff_{cutoff}/{rel}")
    method, study, ref, query = rel.split("/")
    row = dict(cutoff=cutoff, method=method, study=study, ref=ref, query=query, in_new=n is not None, in_old=o is not None)
    if n is not None and o is not None:
        for m in METRICS:
            row[f"{m}_old"], row[f"{m}_new"] = o[m], n[m]
    return row


jobs = []
for c in args.cutoffs:
    for p in glob.glob(f"{args.new}/cutoff_{c}/*/*/*/*"):
        if os.path.isdir(p):
            jobs.append((c, os.path.relpath(p, f"{args.new}/cutoff_{c}")))
with ThreadPoolExecutor(args.threads) as ex:
    df = pd.DataFrame(list(ex.map(one, sorted(jobs))))
df.to_csv(f"{args.out}/f1_old_vs_new.tsv", sep="\t", index=False)
ok = df[df.in_new & df.in_old]
rows = []
for (c, m), g in ok.groupby(["cutoff", "method"]):
    for k in METRICS:
        d = g[f"{k}_new"] - g[f"{k}_old"]
        rows.append(dict(cutoff=c, method=m, metric=k, sets=len(g), mean_old=g[f"{k}_old"].mean(), mean_new=g[f"{k}_new"].mean(),
                         mean_diff=d.mean(), new_lower=int((d < -args.tol).sum()), new_higher=int((d > args.tol).sum()),
                         identical=int((d.abs() <= args.tol).sum())))
summ = pd.DataFrame(rows)
summ.to_csv(f"{args.out}/f1_summary.tsv", sep="\t", index=False)
json.dump({"created": datetime.datetime.now().isoformat(timespec="seconds"), "new": args.new, "old": args.old,
           "cutoffs": args.cutoffs, "sets_in_new": int(len(df)), "sets_compared": int(len(ok)), "tol": args.tol,
           "script_sha256": hashlib.sha256(open(__file__, "rb").read()).hexdigest()}, open(f"{args.out}/f1_manifest.json", "w"), indent=1)
print(f"sets in new {len(df)}, compared {len(ok)}")
print(summ.round(4).to_string(index=False))
