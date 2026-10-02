#!/bin/bash
# Human benchmark queries with author-unlabeled cells: build the queries, then run stage 1 (predict) only.
# Scoring is a separate run: nextflow run score/main.nf --predict_dir <predictions dir below> (see README).
# Studies are the human benchmark studies that have barcodes without an author label (frac_labeled < 1 in
# mask-annotation-overlap/results/homo_sapiens/label_coverage/label_coverage_by_study.tsv).
# Unlabeled cells keep each sample's native unlabeled:labeled ratio (process_query.py trims them after the labeled
# cells are subsampled to --subsample_query). Everything goes to cosmos. Run inside tmux; the log goes to logs/.
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")/.."
mkdir -p logs
exec > >(tee logs/run_human_unlabeled_predict.log) 2>&1

py=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
studies="GSE180670 GSE211870 GSE157827 GSE237718 Ling-2024"
subsample_ref=500
subsample_query=100
base=/cosmos/data/nextflow-eval-pipeline
src=/space/grp/rschwartz/rschwartz/get_gemma_data.nf/all_homo_sapiens_samples
queries_dir=$base/unlabeled_queries/human_ratio_native
pred=$base/predictions/human_unlabeled_ratio_native/ref_$subsample_ref

# 1. queries with the unlabeled cells added back (skipped if built)
if [ ! -d "$queries_dir" ]; then
    $py scripts/build_unlabeled_queries.py --src "$src" --dest "$queries_dir" --studies $studies
fi

# 2. stage 1: probabilities (--git_branch reuses the human reference caches of knn-and-ma-et-al (current human source, has the kNN refs))
(cd predict && nextflow run main.nf -params-file params.hs.json \
    --queries_adata "$queries_dir/h5ad/**h5ad" \
    --outdir "$pred" \
    --subsample_ref "$subsample_ref" --subsample_query "$subsample_query" \
    --ref_split dataset_id --normalization_method SCT --subset_type sample --batch_correct true \
    --git_branch knn-and-ma-et-al \
    -profile conda -resume -process.executor slurm)

find "$pred/predictions" -name probs.tsv.gz | head -3
