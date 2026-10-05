#!/usr/bin/env python
"""Check stage 1 (predict/) against the old pipeline on the queries that were re-run.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python scripts/compare_predict_runs.py \
        --new <predict outdir> --old <old cutoff_0 dir> --out <dir>

The new run keeps per-cell probabilities (predictions/<method>/<study>/<ref>/<query>/probs.tsv.gz, rows aligned with
<query>.obs.relabel.tsv). The old run kept per-cell `predicted_subclass` and `confidence` (the top probability) in
<old>/<method>/<study>/<ref>/<query>/predicted_meta/*.predictions.*.tsv.gz; its probabilities are gone with its work dirs.
So the comparison is on the top probability per cell (new: row max of probs, old: confidence), joined on sample_id and
cell_id, for every (method, study, ref, query) that exists in the new run (the re-run queries) and in the old run.
Cells the authors left unlabeled exist only in the new run and are reported as new_only.
Writes <out>/predict_vs_old.tsv (one row per set), <out>/summary.json and <out>/manifest.json.
"""
import argparse, glob, gzip, hashlib, json, os, datetime
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--new", required=True)
ap.add_argument("--old", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--tol", type=float, default=0.011, help="allowed |top probability difference| (probabilities are rounded to 2 decimals)")
ap.add_argument("--threads", type=int, default=8)
args = ap.parse_args()
os.makedirs(args.out, exist_ok=True)


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""): h.update(b)
    return h.hexdigest()


def compare(key):
    method, study, ref, query = key
    nd = f"{args.new}/predictions/{method}/{study}/{ref}/{query}"
    od = f"{args.old}/{method}/{study}/{ref}/{query}"
    pf = glob.glob(f"{od}/predicted_meta/*.gz")
    row = dict(method=method, study=study, ref=ref, query=query)
    if not pf:
        return {**row, "status": "no_old"}
    new_meta = pd.read_csv(f"{nd}/{query}.obs.relabel.tsv", sep="\t", usecols=["sample_id", "cell_id"], dtype=str)
    probs = pd.read_csv(f"{nd}/probs.tsv.gz", sep="\t")
    if len(probs) != len(new_meta):
        return {**row, "status": "rows_misaligned", "n_new": len(new_meta), "n_probs": len(probs)}
    new = new_meta.assign(new_top=probs.max(axis=1).to_numpy())
    old = pd.read_csv(pf[0], sep="\t", usecols=["sample_id", "cell_id", "confidence"], dtype={"sample_id": str, "cell_id": str})
    m = new.merge(old, on=["sample_id", "cell_id"], how="outer", indicator=True)
    both = m[m["_merge"] == "both"]
    sd = both["new_top"] - both["confidence"]
    d = sd.abs()
    return {**row, "status": "ok", "n_new": len(new), "n_old": len(old), "n_both": len(both),
            "new_only": int((m["_merge"] == "left_only").sum()), "old_only": int((m["_merge"] == "right_only").sum()),
            "max_abs_diff": float(d.max()) if len(d) else np.nan, "n_over_tol": int((d > args.tol).sum()),
            "mean_signed_diff": float(sd.mean()) if len(sd) else np.nan,
            "n_new_lower": int((sd < -args.tol).sum()), "n_new_higher": int((sd > args.tol).sum())}


keys = []
for p in glob.glob(f"{args.new}/predictions/*/*/*/*"):
    method, study, ref, query = p.split("/")[-4:]
    keys.append((method, study, ref, query))
keys.sort()
with ThreadPoolExecutor(args.threads) as ex:
    rows = list(ex.map(compare, keys))
df = pd.DataFrame(rows)
df.to_csv(f"{args.out}/predict_vs_old.tsv", sep="\t", index=False)

ok = df[df["status"] == "ok"]
summary = {
    "sets_in_new_run": len(df),
    "status_counts": df["status"].value_counts().to_dict(),
    "queries_in_new_run": int(df["query"].nunique()),
    "queries_compared": int(ok["query"].nunique()),
    "cells_compared": int(ok["n_both"].sum()),
    "cells_new_only": int(ok["new_only"].sum()),
    "cells_old_only": int(ok["old_only"].sum()),
    "cells_over_tol": int(ok["n_over_tol"].sum()),
    "cells_new_lower_confidence": int(ok["n_new_lower"].sum()),
    "cells_new_higher_confidence": int(ok["n_new_higher"].sum()),
    "sets_with_any_over_tol": int((ok["n_over_tol"] > 0).sum()),
    "max_abs_diff_overall": float(ok["max_abs_diff"].max()) if len(ok) else None,
    "tol": args.tol,
    "by_method": {m: {"sets": int(len(g)), "cells": int(g["n_both"].sum()), "cells_over_tol": int(g["n_over_tol"].sum())}
                  for m, g in ok.groupby("method")},
}
json.dump(summary, open(f"{args.out}/summary.json", "w"), indent=1)
json.dump({"created": datetime.datetime.now().isoformat(timespec="seconds"), "new": args.new, "old": args.old,
           "new_params_sha256": sha(f"{args.new}/params.yaml"), "old_params_sha256": sha(f"{os.path.dirname(args.old)}/cutoff_0/params.yaml")
           if os.path.exists(f"{args.old}/params.yaml") else None,
           "script_sha256": sha(__file__), "tol": args.tol}, open(f"{args.out}/manifest.json", "w"), indent=1)
print(json.dumps(summary, indent=1))
