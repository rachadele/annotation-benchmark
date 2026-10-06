#!/bin/bash
# Test whether adding author-unlabeled cells to a query changes Seurat's predictions.
# One query (GSE180670_1036082_GSM5467450) against one reference (Dissection_Angular_gyrus_AnG), the same two R scripts and
# parameters as the human unlabeled run (predictions/human_unlabeled_ratio_native/ref_500/params.yaml):
#   all    = the processed query as the run used it (100 labeled + 40 unlabeled cells); should reproduce that run
#   labeled = the same query with only the 100 labeled cells (the old run's cell set); should reproduce the old run
# Run on a compute node:  sbatch --cpus-per-task 8 --mem 32G --time 2:00:00 --wrap "bash scripts/test_seurat_extra_cells.sh"
# Then: scanpyenv python scripts/compare_seurat_extra_cells.py
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")/.."
root=$PWD
base=/cosmos/data/nextflow-eval-pipeline
src=$base/../nextflow-eval-pipeline-work/annotation-benchmark/predict/f2/e0960d14ba3d79ab830014d3dbe34f
q=GSE180670_1036082_GSM5467450
ref=$base/results/cache/refs_seurat/knn-and-ma-et-al/homo_sapiens/2024-07-01/brain/dataset_id/sub_500/SCT/dims_50/feat_2000/batch_true/Dissection_Angular_gyrus_AnG.rds
out=$root/validation/seurat_extra_cells_test
mkdir -p "$out"/{all,labeled}
source "$(conda info --json | awk '/conda_prefix/ { gsub(/"|,/, "", $2); print $2 }')/bin/activate" /home/rschwartz/anaconda3/envs/r4.3
py=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python

cp "$src/${q}_processed.h5ad" "$out/all/"
$py - <<E
import anndata as ad
a = ad.read_h5ad("$src/${q}_processed.h5ad")
a[a.obs["author_unlabeled"].astype(str) == "False"].copy().write_h5ad("$out/labeled/${q}_processed.h5ad")
E

for v in all labeled; do
    cd "$out/$v"
    echo "== $v: $(date)"
    Rscript $root/predict/bin/seurat_preprocessing.R --h5ad_file ${q}_processed.h5ad --normalization_method SCT --dims 50 --nfeatures 2000
    Rscript $root/predict/bin/predict_seurat.R --query_path $out/$v/${q}_processed.rds --ref_path $ref \
        --ref_keys subclass class family global --integration_method pcaproject --dims 50 --max.features 200 \
        --k.score 30 --k.anchor 10 --k.weight 50 --normalization_method SCT
done
echo "done $(date)"
