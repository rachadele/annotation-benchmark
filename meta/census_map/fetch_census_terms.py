#!/usr/bin/env python
"""List the CELLxGENE cell_type terms in the benchmark reference collections,
using the same Census filter as get_census() in lib/utils.py (tissue_general,
is_primary_data, disease, collection_name). Reads obs columns only."""
import argparse
import datetime
import json
import cellxgene_census


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--params", default="../../predict/params.hs.json",
                   help="predict params file; supplies census_version, organism and ref_collections")
    p.add_argument("--organ", default="brain")
    p.add_argument("--out", default=None)
    a = p.parse_args()
    params = json.load(open(a.params))
    organism = {"homo_sapiens": "Homo sapiens", "mus_musculus": "Mus musculus"}[params["organism"]]
    version = params["census_version"]
    out = a.out or f"census_terms_{params['organism']}_{version}.tsv"
    value_filter = f"tissue_general == '{a.organ}' and is_primary_data == True and disease == 'normal'"
    with cellxgene_census.open_soma(census_version=version) as census:
        datasets = census["census_info"]["datasets"].read().concat().to_pandas()
        obs = cellxgene_census.get_obs(census, organism, value_filter=value_filter,
                                       column_names=["dataset_id", "cell_type", "cell_type_ontology_term_id"])
    obs = obs.merge(datasets[["dataset_id", "collection_name"]], on="dataset_id")
    obs = obs[obs["collection_name"].isin(params["ref_collections"])]
    tab = (obs.groupby(["cell_type", "cell_type_ontology_term_id", "collection_name"], observed=True)
           .size().rename("n_cells").reset_index().sort_values(["cell_type", "collection_name"]))
    tab["census_version"] = version
    tab["queried"] = datetime.date.today().isoformat()
    tab.to_csv(out, sep="\t", index=False)
    print(f"{tab['cell_type'].nunique()} terms, {tab['n_cells'].sum()} cells -> {out}")


if __name__ == "__main__":
    main()
