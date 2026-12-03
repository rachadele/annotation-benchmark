#!/usr/bin/env python
"""Seurat macro F1 old vs new run, per reference (human subset, ref_500, cutoff 0).
Run: $CONDA_ENVS/scanpyenv/bin/python scripts/plot_f1_by_reference.py
Reads validation/f1_old_vs_new_human/f1_old_vs_new.tsv; writes f1_by_reference.{tsv,png} beside it."""
import os as _os, sys as _sys
_sys.path.append(_os.path.join(_os.path.dirname(_os.path.realpath(__file__)), "..", "lib"))
import repo_paths
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

d = str(repo_paths.REPO_ROOT / "validation/f1_old_vs_new_human")
df = pd.read_csv(f"{d}/f1_old_vs_new.tsv", sep="\t")
df = df[(df.cutoff.astype(float) == 0.0) & (df.method == "seurat") & df.in_new & df.in_old].copy()
df["diff"] = df.macro_f1_new - df.macro_f1_old
g = df.groupby("ref").agg(n=("diff", "size"), old=("macro_f1_old", "mean"), new=("macro_f1_new", "mean"), mean_diff=("diff", "mean"),
                          up=("diff", lambda x: int((x > 1e-9).sum())), down=("diff", lambda x: int((x < -1e-9).sum()))).sort_values("mean_diff")
g.to_csv(f"{d}/f1_by_reference.tsv", sep="\t")
y = list(range(len(g)))
fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 5.4), gridspec_kw=dict(width_ratios=[1.1, 1]))
for i, (_, r) in zip(y, g.iterrows()):
    ax.plot([r.old, r.new], [i, i], color="gray", lw=1.5)
ax.scatter(g.old, y, color="#2563eb", label="Old run", zorder=3)
ax.scatter(g.new, y, color="#d97706", label="New run", zorder=3)
ax.set_yticks(y); ax.set_yticklabels(g.index, fontsize=8)
ax.set_xlabel("Mean macro F1 over queries"); ax.legend(frameon=False, fontsize=8, loc="upper left"); ax.set_title("Seurat macro F1 per reference", fontsize=10)
bx.barh(y, g.up, color="#16a34a", label="New higher")
bx.barh(y, -g.down, color="#dc2626", label="New lower")
bx.axvline(0, color="black", lw=.8); bx.set_yticks(y); bx.set_yticklabels([])
bx.set_xlabel("Queries where macro F1 changed (of 8)"); bx.set_xlim(-4, 6.5); bx.legend(frameon=False, fontsize=8, loc="upper right"); bx.set_title("Direction of change", fontsize=10)
cap = ("What: Seurat macro F1 for each of 11 references, averaged over 8 queries (GSE180670 and GSE211870, ref_500, cutoff 0), old pipeline vs new predict/ + score/ run.\n"
       "Read: left, the line joins old (blue) to new (orange); right, bars count queries that went up (green) or down (red). Ordered by mean change.\n"
       "Shows: how much the extra author-unlabeled cells change Seurat for each reference.")
fig.text(0.01, 0.01, cap, fontsize=6.5, va="bottom", ha="left")
fig.tight_layout(rect=(0, 0.1, 1, 1))
fig.savefig(f"{d}/f1_by_reference.png", dpi=200, facecolor="white")
print(g.round(3).to_string())
