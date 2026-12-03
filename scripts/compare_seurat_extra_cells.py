#!/usr/bin/env python
"""Read the output of test_seurat_extra_cells.sh and compare top probabilities per cell (joined on cell_id).

Run: $CONDA_ENVS/scanpyenv/bin/python scripts/compare_seurat_extra_cells.py
Compares (a) the rerun on all 140 cells with the human unlabeled run, (b) the rerun on the 100 labeled cells with the old
knn-and-ma-et-al run, (c) the two reruns with each other on the shared cells. Writes validation/seurat_extra_cells_test/result.json.
"""
import os as _os, sys as _sys
_sys.path.append(_os.path.join(_os.path.dirname(_os.path.realpath(__file__)), "..", "lib"))
import repo_paths
import glob, json
import pandas as pd

q = "GSE180670_1036082_GSM5467450"
ref = "Dissection_Angular_gyrus_AnG"
base = repo_paths.get("NF_ROOT")
out = str(repo_paths.REPO_ROOT / "validation/seurat_extra_cells_test")


def rerun(v):
    meta = pd.read_csv(glob.glob(f"{out}/{v}/*obs.relabel.tsv")[0], sep="\t", usecols=["cell_id"], dtype=str)
    pr = pd.read_csv(glob.glob(f"{out}/{v}/*prediction_scores_seurat.tsv.gz")[0], sep="\t")
    assert len(meta) == len(pr), (v, len(meta), len(pr))
    return pd.Series(pr.max(axis=1).to_numpy(), index=meta["cell_id"], name=v)


def new_run():
    d = f"{base}/predictions/human_unlabeled_ratio_native/ref_500/predictions/seurat/GSE180670/{ref}/{q}"
    meta = pd.read_csv(f"{d}/{q}.obs.relabel.tsv", sep="\t", usecols=["cell_id"], dtype=str)
    pr = pd.read_csv(f"{d}/probs.tsv.gz", sep="\t")
    return pd.Series(pr.max(axis=1).to_numpy(), index=meta["cell_id"])


def old_run():
    d = (f"{base}/results/knn-and-ma-et-al/2024-07-01/homo_sapiens/100/dataset_id/SCT/gap_false/ref_500/cutoff_0/"
         f"seurat/GSE180670/{ref}/{q}/predicted_meta")
    o = pd.read_csv(glob.glob(f"{d}/*.gz")[0], sep="\t", usecols=["cell_id", "confidence"], dtype={"cell_id": str})
    return o.set_index("cell_id")["confidence"]


def cmp(a, b, name, tol=0.011):
    j = pd.concat([a.rename("a"), b.rename("b")], axis=1, join="inner")
    d = (j["a"] - j["b"]).abs()
    return {name: {"cells": int(len(j)), "cells_over_tol": int((d > tol).sum()), "max_abs_diff": float(d.max()),
                   "mean_signed_diff_a_minus_b": float((j["a"] - j["b"]).mean())}}


all_, lab = rerun("all"), rerun("labeled")
res = {"query": q, "ref": ref, "cells_rerun_all": int(len(all_)), "cells_rerun_labeled": int(len(lab))}
res.update(cmp(all_, new_run(), "a_rerun_all_vs_run_new"))
res.update(cmp(lab, old_run(), "b_rerun_labeled_vs_run_old"))
res.update(cmp(all_, lab, "c_rerun_all_vs_rerun_labeled"))
json.dump(res, open(f"{out}/result.json", "w"), indent=1)
print(json.dumps(res, indent=1))
