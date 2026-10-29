#!/usr/bin/env python3
"""Build a stage 1 dir and a reference dir that carry the split Glutamatergic family, from a stage 1 run
made with the unsplit taxonomy, without re-predicting.

Stage 1 probabilities do not depend on the family level: references are subsampled per subclass
(ref_keys[0]), the classifiers write probabilities per subclass, and queries are subsampled before they
are relabelled. Only the ground-truth columns of each <query>.obs.relabel.tsv and the per-tier counts in
<ref>.ref_counts.tsv depend on the hierarchy. This script

  * links every probs.tsv.gz from --predict_dir unchanged,
  * rewrites subclass/class/family/global of each obs.relabel.tsv from its author cell_type with the
    study's relabel table (--relabel_q_dir) and the hierarchy (--mapping_file), as predict/bin/process_query.py does,
  * rewrites each <ref>.ref_counts.tsv from <ref>.obs.tsv (author_cell_type joined to --mapping_file),
    as predict/bin/get_census_adata.py does, and copies ref_region.yaml.

It checks that, outside the relabelled coarse labels, subclass, class and global truth are unchanged, and
that reference subclass, class and global counts are unchanged. Score the result with score/ as usual.

Usage: make_split_predict_dir.py --predict_dir P --ref_dir R --out_predict_dir P2 --out_ref_dir R2
"""
import argparse
import glob
import os
import shutil
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "lib"))
from utils import aggregate_labels  # noqa: E402

KEYS = ["subclass", "class", "family", "global"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--predict_dir", required=True)
    p.add_argument("--ref_dir", required=True)
    p.add_argument("--out_predict_dir", required=True)
    p.add_argument("--out_ref_dir", required=True)
    p.add_argument("--relabel_q_dir", default=os.path.join(HERE, "..", "meta", "relabel_mus_musculus"))
    p.add_argument("--mapping_file", default=os.path.join(HERE, "..", "meta", "census_map_mouse_author.tsv"))
    return p.parse_args()


def rewrite_query(obs, relabel, mapping):
    new = obs.drop(columns=KEYS).merge(relabel, on="cell_type", how="left")
    new.loc[new["cell_type"] == "author_unlabeled", "subclass"] = "author_unlabeled"
    if new["subclass"].isna().any():
        raise ValueError(f"unmapped cell types: {sorted(new.loc[new.subclass.isna(), 'cell_type'].unique())}")
    new = aggregate_labels(new, mapping_df=mapping, ref_keys=KEYS, predicted=False)
    return new[obs.columns]


def main():
    a = parse_args()
    for d in (a.out_predict_dir, a.out_ref_dir):
        if os.path.exists(d):
            sys.exit(f"{d} exists; refusing to overwrite")
    mapping = pd.read_csv(a.mapping_file, sep="\t")
    relabels = {os.path.basename(f).replace("_relabel.tsv", ""): pd.read_csv(f, sep="\t")
                for f in glob.glob(os.path.join(a.relabel_q_dir, "*_relabel.tsv"))}

    # references: ref_counts from obs
    os.makedirs(a.out_ref_dir)
    shutil.copy2(os.path.join(a.ref_dir, "ref_region.yaml"), a.out_ref_dir)
    for f in sorted(glob.glob(os.path.join(a.ref_dir, "*.ref_counts.tsv"))):
        name = os.path.basename(f).replace(".ref_counts.tsv", "")
        old = pd.read_csv(f, sep="\t")
        obs = pd.read_csv(os.path.join(a.ref_dir, f"{name}.obs.tsv"), sep="\t", usecols=["author_cell_type", "subclass"], low_memory=False)
        obs = obs.drop(columns="subclass").merge(mapping, on="author_cell_type", how="left")
        recs = [{"key": k, "label": lbl, "ref_support": int(n)} for k in KEYS for lbl, n in obs[k].value_counts().items()]
        new = pd.DataFrame(recs)
        for k in ("subclass", "class", "global"):
            o = old[old.key == k].set_index("label").ref_support.sort_index()
            n = new[new.key == k].set_index("label").ref_support.sort_index()
            if not o.equals(n):
                sys.exit(f"{name}: {k} reference counts changed; the split must only touch family")
        new.to_csv(os.path.join(a.out_ref_dir, os.path.basename(f)), sep="\t", index=False)
        print(f"ref {name}: family {new[new.key == 'family'].set_index('label').ref_support.to_dict()}")

    # predictions: link probs, rewrite truth
    n_files = 0
    changed = {}
    for probs in sorted(glob.glob(os.path.join(a.predict_dir, "predictions", "*", "*", "*", "*", "probs.tsv.gz"))):
        d = os.path.dirname(probs)
        query = os.path.basename(d)
        study = query.split("_")[0]
        rel = os.path.relpath(d, a.predict_dir)
        out = os.path.join(a.out_predict_dir, rel)
        os.makedirs(out)
        os.symlink(os.path.realpath(probs), os.path.join(out, "probs.tsv.gz"))
        obs = pd.read_csv(os.path.join(d, f"{query}.obs.relabel.tsv"), sep="\t", low_memory=False)
        new = rewrite_query(obs, relabels[study], mapping)
        for k in KEYS:
            diff = obs[k].astype(str) != new[k].astype(str)
            if k in ("subclass", "class", "global"):
                # global never moves; subclass and class move only for coarse author labels (old subclass "Glutamatergic")
                bad = diff if k == "global" else diff & (obs["subclass"].astype(str) != "Glutamatergic")
                if bad.any():
                    sys.exit(f"{rel}: {k} truth changed for {int(bad.sum())} cells outside coarse labels")
            for (o, n_), c in pd.crosstab(obs[k][diff], new[k][diff]).stack().items():
                if c:
                    changed[(study, k, o, n_)] = changed.get((study, k, o, n_), 0) + int(c)
        new.to_csv(os.path.join(out, f"{query}.obs.relabel.tsv"), sep="\t", index=False)
        n_files += 1
    for f in ("params.yaml",):
        if os.path.exists(os.path.join(a.predict_dir, f)):
            shutil.copy2(os.path.join(a.predict_dir, f), a.out_predict_dir)
    print(f"{n_files} prediction sets written to {a.out_predict_dir}")
    print("truth changes (study, key, old, new): cells summed over methods and references")
    for k, v in sorted(changed.items()):
        print("\t".join(map(str, k)), v, sep="\t")


if __name__ == "__main__":
    main()
