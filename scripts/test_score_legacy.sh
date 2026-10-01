#!/bin/bash
# Test of ../score: rebuild a stage 1 dir from the finished mouse cutoff_0 run, score it at 0 and 0.25,
# and compare with the old single-pipeline outputs. Run inside tmux; the log goes to logs/.
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")/.."
mkdir -p logs
exec > >(tee logs/test_score_legacy.log) 2>&1
py=/home/rschwartz/anaconda3/envs/scanpyenv/bin/python
base=/cosmos/data/nextflow-eval-pipeline
old=$base/results/census-map-fixes_with_unlabeled_test/mus_musculus/ratio_native/ref_500
pred=$base/predictions/legacy_census-map-fixes_with_unlabeled/mus_musculus/ratio_native/ref_500
if [ ! -d "$pred/predictions" ]; then
    $py scripts/legacy_predict_dir.py --run "$old/cutoff_0" --dest "$pred"
fi
cd score
nextflow run main.nf -profile conda -resume \
    --predict_dir "$pred" \
    --cutoffs 0,0.25 \
    --use_gap false \
    -process.executor slurm
cd ..
new=$base/results/legacy_census-map-fixes_with_unlabeled/mus_musculus/ratio_native/gap_false/ref_500
for c in 0 0.25; do
    echo "== cutoff $c"
    $py scripts/compare_score_runs.py --new "$new/cutoff_$c" --old "$old/cutoff_$c"
done
