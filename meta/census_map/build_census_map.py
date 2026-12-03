#!/usr/bin/env python
"""Regenerate census_map_human.tsv from explicit inputs:
  cell_type_rules_human.tsv     cell_type -> subclass, with source and rationale
                                (empty subclass = deliberately unmapped)
  subclass_hierarchy_human.tsv  subclass -> class, family, global
  census_terms_*.tsv            Census terms in the reference collections (fetch_census_terms.py)
  rename_cells_homo_sapiens.tsv sc-annotation rename file (new names must be mapped)
Fails if a Census or rename term has no rule. With --check, also fails if the
output differs from the existing map."""
import argparse
import hashlib
import sys
import os
sys.path.append(os.path.join(os.path.dirname(os.path.realpath(__file__)), "..", "..", "lib"))
import repo_paths
import pandas as pd


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--rules", default="cell_type_rules_human.tsv")
    p.add_argument("--hierarchy", default="subclass_hierarchy_human.tsv")
    p.add_argument("--census_terms", default="census_terms_homo_sapiens_2024-07-01.tsv")
    p.add_argument("--rename", default=os.path.join(repo_paths.get("SC_PIPELINE"), "assets/rename_cells_homo_sapiens.tsv"))
    p.add_argument("--out", default="../census_map_human.tsv")
    p.add_argument("--check", action="store_true", help="compare with --out instead of writing it")
    a = p.parse_args()

    rules = pd.read_csv(a.rules, sep="\t", keep_default_na=False)
    hier = pd.read_csv(a.hierarchy, sep="\t")
    assert not rules["cell_type"].duplicated().any(), "duplicate cell_type rules"
    assert not hier["subclass"].duplicated().any(), "subclass maps to more than one class"

    census = set(pd.read_csv(a.census_terms, sep="\t")["cell_type"])
    rename = pd.read_csv(a.rename, sep="\t")
    renamed = set(rename.iloc[:, 1])  # second column holds the new names
    missing = sorted((census | renamed) - set(rules["cell_type"]))
    if missing:
        sys.exit(f"no rule for: {missing}")

    mapped = rules[rules["subclass"] != ""]
    out = mapped[["cell_type", "subclass"]].merge(hier, on="subclass", how="left", validate="m:1")
    if out["class"].isna().any():
        sys.exit(f"subclass not in hierarchy: {sorted(out.loc[out['class'].isna(), 'subclass'].unique())}")
    text = out.to_csv(sep="\t", index=False)

    if a.check:
        old = open(a.out).read()
        if old != text:
            sys.exit(f"{a.out} differs from the regenerated map")
        print(f"{a.out} matches ({len(out)} rows, sha256 {hashlib.sha256(text.encode()).hexdigest()[:12]})")
    else:
        open(a.out, "w").write(text)
        print(f"wrote {a.out} ({len(out)} rows)")


if __name__ == "__main__":
    main()
