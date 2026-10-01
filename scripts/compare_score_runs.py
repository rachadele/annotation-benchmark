#!/usr/bin/env python
"""Compare the tables of two scoring outputs file by file (decompressed content, row order ignored).

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python scripts/compare_score_runs.py --new <cutoff_X dir> --old <cutoff_X dir>
Walks <old> for *.tsv.gz under label_transfer_metrics/, predicted_meta/ and unlabeled_qc/, loads the same relative path in
<new> and reports files missing on either side and files whose content differs.
"""
import argparse, glob, os
import pandas as pd

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--new", required=True)
ap.add_argument("--old", required=True)
args = ap.parse_args()
kinds = ("label_transfer_metrics", "predicted_meta", "unlabeled_qc")
old = {os.path.relpath(p, args.old) for k in kinds for p in glob.glob(f"{args.old}/*/*/*/*/{k}/*.tsv.gz")}
new = {os.path.relpath(p, args.new) for k in kinds for p in glob.glob(f"{args.new}/*/*/*/*/{k}/*.tsv.gz")}
print(f"files: old {len(old)}, new {len(new)}, only old {len(old - new)}, only new {len(new - old)}")
diff = []
for rel in sorted(old & new):
    a = pd.read_csv(f"{args.old}/{rel}", sep="\t", dtype=str, keep_default_na=False)
    b = pd.read_csv(f"{args.new}/{rel}", sep="\t", dtype=str, keep_default_na=False)
    # row order is not meaningful: evaluate_sample_predictions orders labels with a Python set (hash-seeded per process)
    a, b = (x.sort_values(list(x.columns)).reset_index(drop=True) for x in (a, b))
    if not a.equals(b): diff.append(rel)
print(f"compared {len(old & new)} files, {len(diff)} differ")
for d in diff[:10]: print("  differs:", d)
for d in sorted(old - new)[:5]: print("  missing in new:", d)
