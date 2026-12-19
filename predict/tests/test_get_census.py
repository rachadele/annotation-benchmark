"""
Tests for the refactored Census reference-fetching functions in utils.py:
  subsample_cells, extract_ref, split_refs, get_census
"""
import sys
import os
import pytest
import pandas as pd
import numpy as np
import anndata as ad
from unittest.mock import patch, MagicMock, call

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "bin"))
REPO_ROOT = os.path.realpath(os.path.join(os.path.dirname(__file__), "..", ".."))
from utils import subsample_cells, extract_ref, split_refs, get_census, CELL_COLUMNS, HIPPOCAMPAL_TISSUES

REF_KEYS = ["subclass", "class", "family"]


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture
def relabel_path(tmp_path):
    """Minimal relabel TSV (cell_type is the join key, matching census_map_human.tsv format)."""
    content = (
        "cell_type\tsubclass\tclass\tfamily\n"
        "typeA\tSubA\tClassA\tFamilyA\n"
        "typeB\tSubB\tClassB\tFamilyB\n"
        "typeC\tSubA\tClassA\tFamilyA\n"
        "typeD\tSubD\tClassD\tFamilyD\n"
    )
    p = tmp_path / "relabel.tsv"
    p.write_text(content)
    return str(p)


def make_obs(n_per_type, cell_types=("typeA", "typeB"), extra_cols=None):
    """Build a minimal obs DataFrame suitable for subsample_cells."""
    rows = []
    joinid = 0
    for ct in cell_types:
        for _ in range(n_per_type):
            row = {"cell_type": ct, "soma_joinid": joinid}
            if extra_cols:
                row.update(extra_cols)
            rows.append(row)
            joinid += 1
    return pd.DataFrame(rows)


def make_split_obs(dataset_ids, n_per_dataset=1200, collection_name="Good Collection"):
    """Build obs with dataset_id and collection_name columns for split_refs tests."""
    rows = []
    joinid = 0
    for did in dataset_ids:
        for i in range(n_per_dataset):
            rows.append({
                "cell_type": "typeA" if i % 2 == 0 else "typeB",
                "soma_joinid": joinid,
                "dataset_id": did,
                "collection_name": collection_name,
                "dataset_title": f"Title {did}",
            })
            joinid += 1
    return pd.DataFrame(rows)


def make_mock_adata(obs_df):
    """Return a minimal AnnData whose obs matches obs_df."""
    n = len(obs_df)
    adata = ad.AnnData(X=np.zeros((n, 5)))
    adata.obs = obs_df.reset_index(drop=True)
    adata.obs.index = adata.obs.index.astype(str)
    return adata


# ---------------------------------------------------------------------------
# subsample_cells
# ---------------------------------------------------------------------------

class TestSubsampleCells:

    def test_caps_at_subsample_limit(self, relabel_path):
        obs = make_obs(n_per_type=600)
        result = subsample_cells(obs, subsample=500, relabel_path=relabel_path,
                                 ref_keys=REF_KEYS, seed=42)
        # Two subclasses (SubA, SubB), each capped at 500
        assert len(result) == 1000

    def test_draw_of_a_type_does_not_depend_on_other_types(self, relabel_path):
        both = make_obs(n_per_type=600)                      # typeA (SubA) ids 0-599, typeB (SubB) ids 600-1199
        only_b = both[both["cell_type"] == "typeB"]
        kw = dict(subsample=500, relabel_path=relabel_path, ref_keys=REF_KEYS, seed=42)
        assert subsample_cells(both, **kw)[500:] == subsample_cells(only_b, **kw)

    def test_adding_a_type_does_not_change_other_types_draws(self, relabel_path):
        # a new type listed first (as L4 RSP-ACA was) used to shift the shared stream and redraw every later type
        old = make_obs(n_per_type=600)                                       # typeA, typeB
        new = make_obs(n_per_type=600, cell_types=("typeD", "typeA", "typeB"))
        new["soma_joinid"] = new["soma_joinid"].map(lambda j: j - 600 if j >= 600 else j + 100000)  # same ids for A and B
        kw = dict(subsample=500, relabel_path=relabel_path, ref_keys=REF_KEYS, seed=42)
        r_old, r_new = subsample_cells(old, **kw), subsample_cells(new, **kw)
        assert len(r_new) == 1500
        assert sorted(r_old) == sorted(j for j in r_new if j < 100000)

    def test_takes_all_when_below_limit(self, relabel_path):
        obs = make_obs(n_per_type=10)
        result = subsample_cells(obs, subsample=500, relabel_path=relabel_path,
                                 ref_keys=REF_KEYS, seed=42)
        assert len(result) == 20

    def test_deterministic_with_seed(self, relabel_path):
        obs = make_obs(n_per_type=600)
        r1 = subsample_cells(obs, subsample=100, relabel_path=relabel_path,
                             ref_keys=REF_KEYS, seed=42)
        r2 = subsample_cells(obs, subsample=100, relabel_path=relabel_path,
                             ref_keys=REF_KEYS, seed=42)
        assert r1 == r2

    def test_different_seeds_differ(self, relabel_path):
        obs = make_obs(n_per_type=600)
        r1 = subsample_cells(obs, subsample=100, relabel_path=relabel_path,
                             ref_keys=REF_KEYS, seed=0)
        r2 = subsample_cells(obs, subsample=100, relabel_path=relabel_path,
                             ref_keys=REF_KEYS, seed=99)
        assert r1 != r2

    def test_raises_when_join_key_missing(self, relabel_path):
        obs = pd.DataFrame({"soma_joinid": [1, 2], "wrong_col": ["x", "y"]})
        with pytest.raises(ValueError, match="cell_type not found in obs"):
            subsample_cells(obs, subsample=10, relabel_path=relabel_path,
                            ref_keys=REF_KEYS, seed=42)

    def test_subsamples_per_subclass_not_cell_type(self, relabel_path):
        # typeA and typeC both map to SubA — combined they form one bucket
        obs = make_obs(n_per_type=400, cell_types=("typeA", "typeC"))
        result = subsample_cells(obs, subsample=500, relabel_path=relabel_path,
                                 ref_keys=REF_KEYS, seed=42)
        # SubA bucket has 800 cells but we only subsample by ref_keys[0] (subclass),
        # so both typeA and typeC contribute to the same SubA bucket
        assert len(result) == 500

    def test_returns_soma_joinids(self, relabel_path):
        obs = make_obs(n_per_type=10)
        result = subsample_cells(obs, subsample=500, relabel_path=relabel_path,
                                 ref_keys=REF_KEYS, seed=42)
        assert all(jid in obs["soma_joinid"].values for jid in result)


# ---------------------------------------------------------------------------
# extract_ref
# ---------------------------------------------------------------------------

class TestExtractRef:

    @pytest.fixture
    def dataset_info(self):
        return pd.DataFrame({
            "dataset_id": ["ds1"],
            "dataset_title": ["My Dataset"],
            "collection_name": ["My Collection"],
        })

    @pytest.fixture
    def obs(self, relabel_path):
        return make_obs(n_per_type=10, extra_cols={"dataset_id": "ds1"})

    def _mock_adata(self, obs_df):
        """AnnData with dataset_id in obs, returned by mocked get_anndata."""
        return make_mock_adata(obs_df[["cell_type", "dataset_id"]].copy())

    def test_calls_get_anndata_with_subsampled_ids(self, obs, dataset_info, relabel_path):
        mock_adata = self._mock_adata(obs)
        with patch("utils.cellxgene_census.get_anndata", return_value=mock_adata) as mock_ga, \
             patch("utils.sc.pp.filter_genes"), \
             patch("utils.relabel", side_effect=lambda a, **kw: a):

            extract_ref(obs, census=MagicMock(), organism="Homo sapiens",
                        dataset_info=dataset_info, subsample=5,
                        relabel_path=relabel_path, ref_keys=REF_KEYS, seed=42)

            args, kwargs = mock_ga.call_args
            assert "obs_coords" in kwargs
            assert len(kwargs["obs_coords"]) <= 10   # 5 per type, 2 types
            assert kwargs["obs_embeddings"] == ["scvi"]
            assert set(kwargs["obs_column_names"]) == set(CELL_COLUMNS)

    def test_merges_dataset_info_onto_obs(self, obs, dataset_info, relabel_path):
        mock_adata = self._mock_adata(obs)
        with patch("utils.cellxgene_census.get_anndata", return_value=mock_adata), \
             patch("utils.sc.pp.filter_genes"), \
             patch("utils.relabel", side_effect=lambda a, **kw: a):

            result = extract_ref(obs, census=MagicMock(), organism="Homo sapiens",
                                 dataset_info=dataset_info, subsample=5,
                                 relabel_path=relabel_path, ref_keys=REF_KEYS, seed=42)

            assert "dataset_title" in result.obs.columns
            assert "collection_name" in result.obs.columns

    def test_maps_author_labels_when_provided(self, obs, dataset_info, relabel_path):
        from utils import get_original_celltypes
        census_version = "2025-01-30"
        original_celltypes = get_original_celltypes(
            columns_file=f"{REPO_ROOT}/meta/author_cell_annotations/{census_version}/original_celltype_columns.tsv",
            author_annotations_path=f"{REPO_ROOT}/meta/author_cell_annotations/{census_version}",
        )
        mock_adata = self._mock_adata(obs)
        with patch("utils.cellxgene_census.get_anndata", return_value=mock_adata), \
             patch("utils.sc.pp.filter_genes"), \
             patch("utils.relabel", side_effect=lambda a, **kw: a), \
             patch("utils.map_author_labels", return_value=mock_adata.obs) as mock_mal:

            extract_ref(obs, census=MagicMock(), organism="Homo sapiens",
                        dataset_info=dataset_info, subsample=5,
                        relabel_path=relabel_path, ref_keys=REF_KEYS,
                        original_celltypes=original_celltypes, seed=42)

            mock_mal.assert_called_once()

    def test_skips_author_labels_when_not_provided(self, obs, dataset_info, relabel_path):
        mock_adata = self._mock_adata(obs)
        with patch("utils.cellxgene_census.get_anndata", return_value=mock_adata), \
             patch("utils.sc.pp.filter_genes"), \
             patch("utils.relabel", side_effect=lambda a, **kw: a), \
             patch("utils.map_author_labels") as mock_mal:

            extract_ref(obs, census=MagicMock(), organism="Homo sapiens",
                        dataset_info=dataset_info, subsample=5,
                        relabel_path=relabel_path, ref_keys=REF_KEYS,
                        original_celltypes=None, seed=42)

            mock_mal.assert_not_called()


# ---------------------------------------------------------------------------
# split_refs
# ---------------------------------------------------------------------------

class TestSplitRefs:

    @pytest.fixture
    def dataset_info(self):
        return pd.DataFrame({
            "dataset_id": ["ds1", "ds2", "ds3"],
            "dataset_title": ["Title ds1", "Title ds2", "Title ds3"],
            "collection_name": ["Good", "Good", "Good"],
        })

    def _make_extract_ref_result(self, dataset_title):
        obs = pd.DataFrame({"dataset_title": [dataset_title] * 5,
                            "cell_type": ["typeA"] * 5})
        return make_mock_adata(obs)

    def test_skips_hvs_collection(self, dataset_info, relabel_path):
        obs = make_split_obs(["ds1"], n_per_dataset=1200,
                             collection_name="HVS: Human variation study")
        with patch("utils.extract_ref") as mock_er:
            result = split_refs(obs, split_column="dataset_id",
                                census=MagicMock(), organism="Homo sapiens",
                                dataset_info=dataset_info, subsample=10,
                                relabel_path=relabel_path, ref_keys=REF_KEYS, seed=42)
        mock_er.assert_not_called()
        assert result == {}

    def test_skips_splits_with_fewer_than_1000_cells(self, dataset_info, relabel_path):
        obs = make_split_obs(["ds1"], n_per_dataset=500)
        with patch("utils.extract_ref") as mock_er:
            result = split_refs(obs, split_column="dataset_id",
                                census=MagicMock(), organism="Homo sapiens",
                                dataset_info=dataset_info, subsample=10,
                                relabel_path=relabel_path, ref_keys=REF_KEYS, seed=42)
        mock_er.assert_not_called()
        assert result == {}

    def test_keys_by_dataset_title_when_split_by_dataset_id(self, dataset_info, relabel_path):
        obs = make_split_obs(["ds1", "ds2"], n_per_dataset=1200)

        def fake_extract_ref(split_obs, **kwargs):
            did = split_obs["dataset_id"].iloc[0]
            return make_mock_adata(pd.DataFrame({"dataset_title": [f"Title {did}"] * 3}))

        with patch("utils.extract_ref", side_effect=fake_extract_ref):
            result = split_refs(obs, split_column="dataset_id",
                                census=MagicMock(), organism="Homo sapiens",
                                dataset_info=dataset_info, subsample=10,
                                relabel_path=relabel_path, ref_keys=REF_KEYS, seed=42)

        assert "Title ds1" in result
        assert "Title ds2" in result

    def test_keys_by_split_value_when_split_by_tissue(self, dataset_info, relabel_path):
        obs = make_split_obs(["ds1"], n_per_dataset=1200)
        obs["tissue"] = "cortex"

        def fake_extract_ref(split_obs, **kwargs):
            return make_mock_adata(pd.DataFrame({"dataset_title": ["Title ds1"] * 3}))

        with patch("utils.extract_ref", side_effect=fake_extract_ref):
            result = split_refs(obs, split_column="tissue",
                                census=MagicMock(), organism="Homo sapiens",
                                dataset_info=dataset_info, subsample=10,
                                relabel_path=relabel_path, ref_keys=REF_KEYS, seed=42)

        assert "cortex" in result

    def test_extract_ref_receives_sliced_obs(self, dataset_info, relabel_path):
        """extract_ref should receive only the cells for its split, not the full obs."""
        obs = make_split_obs(["ds1", "ds2"], n_per_dataset=1200)
        captured = {}

        def fake_extract_ref(split_obs, **kwargs):
            did = split_obs["dataset_id"].iloc[0]
            captured[did] = len(split_obs)
            return make_mock_adata(pd.DataFrame({"dataset_title": [f"Title {did}"] * 3}))

        with patch("utils.extract_ref", side_effect=fake_extract_ref):
            split_refs(obs, split_column="dataset_id",
                       census=MagicMock(), organism="Homo sapiens",
                       dataset_info=dataset_info, subsample=10,
                       relabel_path=relabel_path, ref_keys=REF_KEYS, seed=42)

        assert captured["ds1"] == 1200
        assert captured["ds2"] == 1200


# ---------------------------------------------------------------------------
# get_census
# ---------------------------------------------------------------------------

class TestGetCensus:

    def test_uses_context_manager_and_returns_whole_cortex(self, relabel_path):
        mock_census = MagicMock()
        mock_census.__enter__ = MagicMock(return_value=mock_census)
        mock_census.__exit__ = MagicMock(return_value=False)

        dataset_info = pd.DataFrame({
            "dataset_id": ["ds1"],
            "dataset_title": ["Title ds1"],
            "collection_name": ["Good Collection"],
            "soma_joinid": [99],
        })
        mock_census["census_info"]["datasets"].read().concat().to_pandas.return_value = dataset_info

        filtered_obs = pd.DataFrame({
            "cell_type": ["typeA"] * 5,
            "soma_joinid": list(range(5)),
            "dataset_id": ["ds1"] * 5,
        })

        with patch("utils.cellxgene_census.open_soma", return_value=mock_census), \
             patch("utils.get_filtered_obs", return_value=filtered_obs), \
             patch("utils.split_refs", return_value={"ds1 ref": MagicMock()}) as mock_sr, \
             patch("utils.extract_ref", return_value=MagicMock()) as mock_er, \
             patch("utils.map_author_labels", side_effect=lambda o, _: o):

            result = get_census(
                census_version="2024-07-01",
                organism="homo_sapiens",
                subsample=5,
                ref_collections=["Good Collection"],
                relabel_path=relabel_path,
                ref_keys=REF_KEYS,
                seed=42,
            )

        assert "whole cortex" in result
        mock_sr.assert_called_once()
        mock_er.assert_called_once()

    def test_passes_remapped_organism_to_split_refs_and_extract_ref(self, relabel_path):
        mock_census = MagicMock()
        mock_census.__enter__ = MagicMock(return_value=mock_census)
        mock_census.__exit__ = MagicMock(return_value=False)

        dataset_info = pd.DataFrame({
            "dataset_id": ["ds1"],
            "dataset_title": ["Title ds1"],
            "collection_name": ["Good Collection"],
            "soma_joinid": [99],
        })
        mock_census["census_info"]["datasets"].read().concat().to_pandas.return_value = dataset_info

        filtered_obs = pd.DataFrame({
            "cell_type": ["typeA"] * 5,
            "soma_joinid": list(range(5)),
            "dataset_id": ["ds1"] * 5,
        })

        captured_organism = {}

        def fake_split_refs(obs, **kwargs):
            captured_organism["split"] = kwargs["organism"]
            return {}

        def fake_extract_ref(obs, **kwargs):
            captured_organism["extract"] = kwargs["organism"]
            return MagicMock()

        with patch("utils.cellxgene_census.open_soma", return_value=mock_census), \
             patch("utils.get_filtered_obs", return_value=filtered_obs), \
             patch("utils.split_refs", side_effect=fake_split_refs), \
             patch("utils.extract_ref", side_effect=fake_extract_ref):

            get_census(
                census_version="2024-07-01",
                organism="mus_musculus",
                ref_collections=["Good Collection"],
                relabel_path=relabel_path,
                ref_keys=REF_KEYS,
            )

        assert captured_organism["split"] == "Mus musculus"
        assert captured_organism["extract"] == "Mus musculus"

    @staticmethod
    def _census_with_obs(obs):
        mock_census = MagicMock()
        mock_census.__enter__ = MagicMock(return_value=mock_census)
        mock_census.__exit__ = MagicMock(return_value=False)
        info = obs.drop_duplicates("dataset_id")[["dataset_id", "dataset_title", "collection_name"]].assign(soma_joinid=0)
        mock_census["census_info"]["datasets"].read().concat().to_pandas.return_value = info
        return mock_census

    def test_region_split_counts_and_mop_stays_unsplit(self, relabel_path):
        # yao: 1200 cortex + 1200 hippocampal cells (split); mop: 2000 cortex cells only (not split);
        # small: 1500 cortex + 500 hippocampus (fewer than 1000 in one region, not split)
        def ds(did, tissues):
            return pd.DataFrame({"dataset_id": did, "dataset_title": f"Title {did}", "collection_name": "Good",
                                 "cell_type": "typeA", "tissue": tissues})
        obs = pd.concat([
            ds("yao", ["primary visual cortex"] * 1200 + ["hippocampal formation"] * 600 + ["entorhinal cortex"] * 600),
            ds("mop", ["primary motor cortex"] * 2000),
            ds("small", ["auditory cortex"] * 1500 + ["subicular complex"] * 500),
        ], ignore_index=True)
        obs["soma_joinid"] = range(len(obs))
        drawn = {}

        def fake_extract_ref(pool, **kwargs):
            m = MagicMock()
            m.pool = pool
            return m

        with patch("utils.cellxgene_census.open_soma", return_value=self._census_with_obs(obs)), \
             patch("utils.get_filtered_obs", return_value=obs.drop(columns=["dataset_title", "collection_name"])), \
             patch("utils.split_refs", return_value={f"Title {d}": MagicMock() for d in ("yao", "mop", "small")}), \
             patch("utils.extract_ref", side_effect=fake_extract_ref):
            refs = get_census(organism="mus_musculus", ref_collections=["Good"], relabel_path=relabel_path,
                              ref_keys=REF_KEYS, region_split=True)

        split = {k: refs[k].pool for k in refs if " region " in k}
        assert set(split) == {"whole cortex region cortex", "whole cortex region hippocampus",
                              "Title yao region cortex", "Title yao region hippocampus"}
        n = {k: len(v) for k, v in split.items()}
        assert n == {"whole cortex region cortex": 1200 + 2000 + 1500, "whole cortex region hippocampus": 1200 + 500,
                     "Title yao region cortex": 1200, "Title yao region hippocampus": 1200}
        for k, v in split.items():
            assert v["tissue"].isin(HIPPOCAMPAL_TISSUES).all() == k.endswith("hippocampus")
            assert (~v["tissue"].isin(HIPPOCAMPAL_TISSUES)).all() == k.endswith("cortex")
        assert "Title mop" in refs and not any(k.startswith("Title mop region") for k in refs)
        assert not any(k.startswith("Title small region") for k in refs)
        assert len(refs["whole cortex"].pool) == len(obs)

    def test_no_region_references_without_region_split(self, relabel_path):
        obs = pd.DataFrame({"dataset_id": "yao", "dataset_title": "Title yao", "collection_name": "Good", "cell_type": "typeA",
                            "tissue": ["primary visual cortex"] * 1200 + ["hippocampal formation"] * 1200})
        obs["soma_joinid"] = range(len(obs))
        with patch("utils.cellxgene_census.open_soma", return_value=self._census_with_obs(obs)), \
             patch("utils.get_filtered_obs", return_value=obs.drop(columns=["dataset_title", "collection_name"])), \
             patch("utils.split_refs", return_value={"Title yao": MagicMock()}), \
             patch("utils.extract_ref", return_value=MagicMock()):
            refs = get_census(organism="mus_musculus", ref_collections=["Good"], relabel_path=relabel_path, ref_keys=REF_KEYS)
        assert set(refs) == {"Title yao", "whole cortex"}
