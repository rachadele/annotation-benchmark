# Mouse Glutamatergic family split (branch split-glutamatergic-family)

## Design

We split the mouse family "Glutamatergic" into "Cortical glutamatergic" (classes L2/3-6 IT and deep layer non-IT: IT, ET/PT, NP, CT, L6b, Car3 and the entorhinal, PPP, RHP and SUB variants of these) and "Hippocampal glutamatergic" (class Hippocampal neuron: CA1-ProS, CA2-IG-FC, CA3, DG, SUB-ProS). Global "Neuron" and all subclass and class labels were unchanged. Cajal-Retzius cells belong to neither family, so their class became its own family ("Cajal-Retzius cell").

Entorhinal excitatory types went to the cortical family because Yao et al. 2021 describe them as transcriptomically closest to isocortical IT, NP, CT and L6b types, although they place the entorhinal cortex in the hippocampal formation. See /space/grp/rschwartz/rschwartz/benchmark-post-hoc/entorhinal_nomenclature/ENTORHINAL_NOMENCLATURE.md (Mouse section).

Coarse author labels were mapped by query region: "Excitatory" in GSE124952 (prefrontal cortex) and GSE181021.2 (prefrontal cortex), and "Exc. neuron" in GSE214244.1 (entorhinal cortex), to cortical; "Excitatory Neuron" in GSE185454 (dentate gyrus study, hippocampal formation) to hippocampal. GSE247339.1/.2 label neurons only as "Neuron" and GSE199460.2 contains endothelial cells only, so neither changed. Outside the benchmark, GSE214244.2 (deep cerebellar nuclei) and GSE231868 ("Cortical or hippocampal glutamatergic neuron") fit neither family and moved to global "Neuron".

## Files

`meta/census_map_mouse_author.tsv` (family column), `meta/relabel_mus_musculus/{GSE124952,GSE181021.2,GSE214244.1,GSE185454}_relabel.tsv`, `meta/relabel_mmus_noncortex/GSE214244.2_relabel.tsv`, `meta/relabel_mmus_developmental/GSE231868_relabel.tsv`, `meta/color_mapping.tsv` (two new labels) and the mouse family column of `assets/cell_type_markers.tsv`. These files carry no Cell Ontology URIs; the Cell Ontology names in `assets/cell_type_markers.tsv` were kept.

## Running

Predictions do not depend on the family level (references are subsampled per subclass, probabilities are per subclass, queries are subsampled before relabelling). `scripts/make_split_predict_dir.py` therefore turns an unsplit stage 1 dir into a split one: it links the probabilities, rewrites the ground truth in each `obs.relabel.tsv`, and rewrites `ref_counts.tsv`, checking that subclass, class and global counts are unchanged. Score its output with `score/` and `--ref_dir` set to the rewritten reference dir.
