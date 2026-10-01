#!/bin/bash
# Human benchmark queries with author-unlabeled cells: build the queries, run stage 1 (predict), then stage 2 (score).
# Studies are the human benchmark studies that have barcodes without an author label (frac_labeled < 1 in
# mask-annotation-overlap/results/homo_sapiens/label_coverage/label_coverage_by_study.tsv).
# Unlabeled cells keep each sample's native unlabeled:labeled ratio (process_query.py trims them after the labeled
# cells are subsampled to --subsample_query). Everything goes to cosmos. Run inside tmux; the log goes to logs/.
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")/.."
mkdir -p logs
exec > >(tee logs/run_human_unlabeled.log) 2>&1

py=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
studies="GSE180670 GSE211870 GSE157827 GSE237718 Ling-2024"
subsample_ref=500
subsample_query=100
cutoffs=0,0.05,0.1,0.15,0.2,0.25,0.5,0.75
qc_cutoffs=0          # QC plots only at cutoff 0 (the slowest scoring step)
base=/cosmos/data/nextflow-eval-pipeline
src=/space/grp/rschwartz/rschwartz/get_gemma_data.nf/all_homo_sapiens_samples
queries_dir=$base/unlabeled_queries/human_ratio_native
pred=$base/predictions/human_unlabeled_ratio_native/ref_$subsample_ref

# 1. queries with the unlabeled cells added back (skipped if built)
if [ ! -d "$queries_dir" ]; then
    $py scripts/build_unlabeled_queries.py --src "$src" --dest "$queries_dir" --studies $studies
fi

# 2. stage 1: probabilities (--git_branch reuses the human reference caches built on ma-et-al-support)
(cd predict && nextflow run main.nf -params-file params.hs.json \
    --queries_adata "$queries_dir/h5ad/**h5ad" \
    --outdir "$pred" \
    --subsample_ref "$subsample_ref" --subsample_query "$subsample_query" \
    --ref_split dataset_id --normalization_method SCT --subset_type sample --batch_correct true \
    --git_branch ma-et-al-support \
    -profile conda -resume -process.executor slurm)

# 3. stage 2: scoring (human census map, QC plots at cutoff 0 only)
(cd score && nextflow run main.nf \
    --predict_dir "$pred" \
    --relabel_r "$PWD/../meta/census_map_human.tsv" \
    --organism homo_sapiens \
    --cutoffs "$cutoffs" --qc_cutoffs "$qc_cutoffs" --use_gap false \
    -profile conda -resume -process.executor slurm)

find "$base/results/human_unlabeled_ratio_native" -name '*.unlabeled_cells.0.0.tsv.gz' | head -3
