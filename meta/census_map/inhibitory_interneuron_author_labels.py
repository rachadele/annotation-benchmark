#!/usr/bin/env python
"""Cross-tabulate author subtype against CELLxGENE cell_type in one Census
source dataset, for every author subtype that carries --cell_type.
Reads only the obs group of the source h5ad from S3 (no expression data)."""
import argparse
import datetime
import cellxgene_census
import h5py
import pandas as pd
import s3fs


def read_column(obs, name):
    col = obs[name]
    if isinstance(col, h5py.Group):  # categorical
        cats = col["categories"][:].astype(str)
        return pd.Categorical.from_codes(col["codes"][:], cats).astype(str)
    return col[:].astype(str)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--dataset_id", default="3c361813-5d5e-4868-bfe5-e7591e7b5381")
    p.add_argument("--census_version", default="2024-07-01")
    p.add_argument("--cell_type", default="inhibitory interneuron")
    p.add_argument("--author_columns", nargs="+", default=["subclass", "subtype"])
    p.add_argument("--organism", default="Homo sapiens")
    p.add_argument("--out", default="inhibitory_interneuron_author_labels.tsv")
    a = p.parse_args()
    loc = cellxgene_census.get_source_h5ad_uri(a.dataset_id, census_version=a.census_version)
    fs = s3fs.S3FileSystem(anon=True)
    with fs.open(loc["uri"], "rb", block_size=2**22) as fh, h5py.File(fh, "r") as f:
        df = pd.DataFrame({c: read_column(f["obs"], c)
                           for c in ["cell_type", "organism", *a.author_columns]})
    df = df[df["organism"] == a.organism]
    key = a.author_columns[-1]
    subtypes = df.loc[df["cell_type"] == a.cell_type, key].unique()
    tab = (df[df[key].isin(subtypes)]
           .groupby([*a.author_columns, "cell_type"], observed=True).size()
           .rename("n_cells").reset_index().sort_values(a.author_columns))
    for k, v in {"organism": a.organism, "census_version": a.census_version,
                 "dataset_id": a.dataset_id, "source_uri": loc["uri"],
                 "queried": datetime.date.today().isoformat()}.items():
        tab[k] = v
    tab.to_csv(a.out, sep="\t", index=False)
    print(tab.iloc[:, :len(a.author_columns) + 2].to_string(index=False))


if __name__ == "__main__":
    main()
