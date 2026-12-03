#!/usr/bin/env python
"""Figure of old vs new F1 for the human sets re-run in score/. Left: per-set macro F1, old vs new, Seurat (orange) and scVI (blue, on the diagonal).
Right: mean of each metric, old vs new, Seurat. Cutoff 0.
Run: $CONDA_ENVS/scanpyenv/bin/python scripts/plot_f1_old_new.py
Reads validation/f1_old_vs_new_human/f1_old_vs_new.tsv (from compare_f1_old_new.py); writes f1_old_vs_new.png beside it."""
import os as _os, sys as _sys
_sys.path.append(_os.path.join(_os.path.dirname(_os.path.realpath(__file__)), "..", "lib"))
import repo_paths
import argparse
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ap = argparse.ArgumentParser()
ap.add_argument("--dir", default=str(repo_paths.REPO_ROOT / "validation/f1_old_vs_new_human"))
ap.add_argument("--organism", default="human")
ap.add_argument("--studies", default="GSE180670 and GSE211870")
args = ap.parse_args()
d = args.dir
df = pd.read_csv(f"{d}/f1_old_vs_new.tsv", sep="\t")
df = df[(df.cutoff.astype(float) == 0.0) & df.in_new & df.in_old]
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 5.4), gridspec_kw=dict(width_ratios=[1, 1]))
ax.plot([0, 1], [0, 1], color="gray", ls="--", lw=1)
for m, c in [("scvi_rf", "#2563eb"), ("scvi_knn", "#16a34a"), ("seurat", "#d97706")]:
    g = df[df.method == m]
    ax.scatter(g.macro_f1_old, g.macro_f1_new, s=18, alpha=.7, c=c, label=f"{m} ({len(g)} sets)")
ax.set_xlabel("Macro F1, old run"); ax.set_ylabel("Macro F1, new run")
ax.set_title("Per set (query x reference)", fontsize=10); ax.legend(frameon=False, fontsize=8)
s = df[df.method == "seurat"]
mets = ["macro_f1", "weighted_f1", "micro_f1", "overall_accuracy"]
w = .38
for i, (lab, suf, col) in enumerate([("Old run", "old", "#2563eb"), ("New run (with unlabeled cells)", "new", "#d97706")]):
    v = [s[f"{k}_{suf}"].mean() for k in mets]
    xs = [k + (i - .5) * w for k in range(4)]
    bx.bar(xs, v, w, color=col, label=lab)
    for x, y in zip(xs, v): bx.text(x, y + .01, f"{y:.2f}", ha="center", fontsize=8)
bx.set_xticks(range(4)); bx.set_xticklabels(["Macro F1", "Weighted F1", "Micro F1", "Accuracy"])
bx.set_ylim(0, 1.05); bx.set_title(f"Seurat mean over {len(s)} sets", fontsize=10); bx.legend(frameon=False, fontsize=8, loc="upper left")
lo, hi = int(((s.macro_f1_new - s.macro_f1_old) < -1e-9).sum()), int(((s.macro_f1_new - s.macro_f1_old) > 1e-9).sum())
v = df[df.method != "seurat"]
nv = int(((v.macro_f1_new - v.macro_f1_old).abs() > 1e-9).sum())
cap = (f"What: query-level F1 and accuracy for {len(s)} {args.organism} query x reference sets ({args.studies}, ref_500, cutoff 0), run without author-unlabeled cells (old) vs run with them (new).\n"
       "Read: on the dashed line = unchanged. Left, scVI sets sit on it; Seurat sets move. Right, Seurat means.\n"
       f"Shows: scVI macro F1 differs in {nv} of {len(df[df.method != 'seurat'])} scVI sets. Seurat macro F1 is lower in {lo} sets, higher in {hi}, unchanged in {len(s)-lo-hi}; the new run also scores author-unlabeled cells.")
fig.text(0.01, 0.01, cap, fontsize=7, va="bottom", ha="left")
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(f"{d}/f1_old_vs_new.png", dpi=200, facecolor="white")
print(lo, hi, len(s))
