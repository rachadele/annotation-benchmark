#!/usr/bin/env python
"""Per cell type change in Seurat F1, old vs new run (human subset, ref_500, cutoff 0).
Run: $CONDA_ENVS/scanpyenv/bin/python scripts/plot_f1_by_celltype.py
Reads label_transfer_metrics/*.summary.scores.tsv.gz of both runs, pairs (query, reference, label) rows with support > 0;
writes validation/f1_old_vs_new_human/f1_by_celltype_<key>.{tsv,png}."""
import os as _os, sys as _sys
_sys.path.append(_os.path.join(_os.path.dirname(_os.path.realpath(__file__)), "..", "lib"))
import repo_paths
import argparse, glob
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = repo_paths.get("NF_RESULTS")
new = f"{root}/human_unlabeled_subset/gap_false/ref_500/cutoff_0"
old = f"{root}/knn-and-ma-et-al/2024-07-01/homo_sapiens/100/dataset_id/SCT/gap_false/ref_500/cutoff_0"
out = str(repo_paths.REPO_ROOT / "validation/f1_old_vs_new_human")
ap = argparse.ArgumentParser()
ap.add_argument("--key", default="subclass", help="annotation level: subclass, class, family or global")
args = ap.parse_args()
cols = ["key", "query", "reference", "label", "f1_score", "support"]
rows = []
for p in glob.glob(f"{new}/seurat/*/*/*/label_transfer_metrics/*summary.scores.tsv.gz"):
    q = p.split("/label_transfer")[0].split(new)[1]
    o = glob.glob(f"{old}{q}/label_transfer_metrics/*summary.scores.tsv.gz")
    if o:
        rows += [pd.read_csv(p, sep="\t", usecols=cols).assign(v="new"), pd.read_csv(o[0], sep="\t", usecols=cols).assign(v="old")]
d = pd.concat(rows)
d = d[(d.support > 0) & (d.key == args.key)]
w = d.pivot_table(index=["query", "reference", "label"], columns="v", values="f1_score").dropna()
w["dif"] = w.new - w.old
g = w.groupby("label").agg(n=("dif", "size"), old=("old", "mean"), new=("new", "mean"), mean_diff=("dif", "mean"),
                           up=("dif", lambda x: int((x > 1e-9).sum())), down=("dif", lambda x: int((x < -1e-9).sum())))
g = g.sort_values("mean_diff")
g.to_csv(f"{out}/f1_by_celltype_{args.key}.tsv", sep="\t")

fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, max(4.8, 0.32 * len(g) + 2.2)), gridspec_kw=dict(width_ratios=[1.1, 1]))
y = range(len(g))
for i, (lab, r) in zip(y, g.iterrows()):
    ax.plot([r.old, r.new], [i, i], color="gray", lw=1.5)
ax.scatter(g.old, list(y), color="#2563eb", label="Old run", zorder=3)
ax.scatter(g.new, list(y), color="#d97706", label="New run", zorder=3)
ax.set_yticks(list(y)); ax.set_yticklabels([f"{l} (n={int(r.n)})" for l, r in g.iterrows()])
ax.set_xlabel("Mean per-set F1"); ax.legend(frameon=False, fontsize=8, loc="lower left"); ax.set_title("Mean F1 per cell type", fontsize=10)
bx.barh(list(y), g.up, color="#16a34a", label="New higher")
bx.barh(list(y), -g.down, color="#dc2626", label="New lower")
bx.axvline(0, color="black", lw=.8)
bx.set_yticks(list(y)); bx.set_yticklabels([])
bx.set_xlabel("Sets where F1 changed (query x reference)"); bx.legend(frameon=False, fontsize=8); bx.set_title("Direction of change", fontsize=10)
cap = (f"What: Seurat F1 per cell type ({args.key} level), old pipeline vs new predict/ + score/ run (GSE180670 and GSE211870, ref_500, cutoff 0); n = sets where the type is present.\n"
       "Read: left, the line joins old (blue) to new (orange) mean F1; right, bars count sets that went up (green) or down (red). Types ordered by mean change.\n"
       "Shows: which cell types gain or lose F1 when author-unlabeled cells are added to the query.")
fig.text(0.01, 0.01, cap, fontsize=6.5, va="bottom", ha="left")
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(f"{out}/f1_by_celltype_{args.key}.png", dpi=200, facecolor="white")
print(g.round(3).to_string())
