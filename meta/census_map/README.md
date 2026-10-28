# Human census map provenance

`../census_map_human.tsv` maps CELLxGENE `cell_type` names to the benchmark's subclass, class, family and global labels. It is the source of truth; `nextflow_eval_pipeline/meta/census_map_human.tsv` and `evaluation_summary.nf/assets/census_map_human.tsv` are symlinks to it. We built this directory on 2026-10-26 so the map can be regenerated from explicit inputs.

## Inputs

- `census_terms_homo_sapiens_2024-07-01.tsv`: every `cell_type` in the three human reference collections (`predict/params.hs.json`), Census 2024-07-01, with the filter of `get_census()` in `lib/utils.py` (brain, primary data, normal). Written by `fetch_census_terms.py`. 34 terms, 2,426,585 cells.
- `cell_type_rules_human.tsv`: one row per `cell_type`, giving the subclass, its source and, for non-obvious rows, the rationale. An empty subclass leaves the term unmapped.
- `subclass_hierarchy_human.tsv`: subclass to class, family and global (25 subclasses).
- `/space/grp/Pipelines/sc-annotation-pipeline/assets/rename_cells_homo_sapiens.tsv` (main, commit 838aa80): every renamed name must have a rule.

## Build

```bash
python build_census_map.py --check   # compare with ../census_map_human.tsv
python build_census_map.py           # rewrite it
```

The build fails if a Census term or rename target has no rule, or a subclass has no hierarchy row. On 2026-10-26 the regenerated map matched the existing file exactly (35 rows).

## Decisions

The sc-annotation rename file outputs "VIP GABAergic interneuron" (CL:4023016) and "PAX6 GABAergic cortical interneuron" (CL:4042032), so both got rules (VIP and PAX6). The benchmark maps Census names and was not affected.

"inhibitory interneuron" (CL:0000498) occurs only in Ma et al. 2022, "Single-nucleus transcriptome data from the dlPFC" (dataset 3c361813). We read that dataset's source h5ad obs from S3 (`inhibitory_interneuron_author_labels.py`). All 2,399 human cells with this term belong to the author subclass "ADARB2 KCNG1" (seven ADARB2 subtypes, 2,165 cells, and two VIP-named subtypes, 234 cells). The authors keep this subclass apart from their VIP subclass, and CELLxGENE gave their VIP subclass the VIP term. A CGE interneuron that is neither VIP nor LAMP5 fits SNCG, so we kept SNCG. `evaluation_summary.nf` had used VIP.

"glutamatergic neuron" (21,841 cells) and "unknown" (1,985 cells), both from the Jorstad et al. collection, stay unmapped, so these cells drop out of the references. We confirmed neither term appears in `data/refs_scvi/homo_sapiens/2024-07-01/brain/dataset_id/sub_500/refs/whole_cortex.obs.tsv`.

The mouse map (`../census_map_mouse_author.tsv`) is not covered here.
