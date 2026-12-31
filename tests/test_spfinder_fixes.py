"""Regression tests for SPFinder bugs: multiprocessing OT, get_all_labels,
set_adata atomicity, preprocess/fit_pattern, and input validation.
"""

import importlib

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix
from sklearn.mixture import GaussianMixture

from STMiner import SPFinder

spfinder_module = importlib.import_module("STMiner.SPFinder")


def _make_grid_adata(n_genes=6, seed=0):
    rng = np.random.default_rng(seed)
    xs, ys = np.meshgrid(np.arange(10), np.arange(10), indexing="ij")
    xs = xs.ravel()
    ys = ys.ravel()
    dense = rng.poisson(2, size=(len(xs), n_genes)).astype(np.float32)
    # Ensure distinct spatial concentration for first genes
    dense[:50, 0] += 8
    dense[50:, 1] += 8
    X = csr_matrix(dense)
    return ad.AnnData(
        X=X,
        obs=pd.DataFrame({"x": xs, "y": ys}, index=[f"s{i}" for i in range(len(xs))]),
        var=pd.DataFrame(index=[f"g{i}" for i in range(n_genes)]),
    )


def _make_dummy_gmm(n_comp, shift=0.0):
    rng = np.random.default_rng(int(shift * 100) + 1)
    pts = rng.normal(loc=shift, scale=1.0, size=(max(50, n_comp * 5), 2))
    return GaussianMixture(n_components=n_comp, random_state=0, reg_covar=1e-3).fit(pts)


# --- 1. spatial_high_variable_genes multiprocessing ---


def test_spatial_hvg_multiprocessing_matches_serial_and_avoids_sending_full_dict(
    monkeypatch,
):
    sp = SPFinder(_make_grid_adata(n_genes=6))
    sp.get_genes_csr_array(min_cells=1, normalize=False)

    sp.spatial_high_variable_genes(thread=1)
    serial_df = sp.global_distance.copy()

    # Spy on Pool.map / Pool.starmap arguments to prove the whole csr_dict
    # is NOT serialized into every task tuple.
    sent_items = []
    real_pool = spfinder_module.multiprocessing.Pool

    class CheckingPool:
        def __init__(self, *args, **kwargs):
            self._pool = real_pool(*args, **kwargs)

        def __enter__(self):
            self._pool.__enter__()
            return self

        def __exit__(self, *args):
            return self._pool.__exit__(*args)

        def map(self, func, iterable, *args, **kwargs):
            items = list(iterable)
            sent_items.extend(items)
            return self._pool.map(func, items, *args, **kwargs)

        def starmap(self, func, iterable, *args, **kwargs):
            items = list(iterable)
            sent_items.extend(items)
            return self._pool.starmap(func, items, *args, **kwargs)

    monkeypatch.setattr(spfinder_module.multiprocessing, "Pool", CheckingPool)
    sp.spatial_high_variable_genes(thread=2)
    parallel_df = sp.global_distance.copy()

    assert len(sent_items) == len(sp.csr_dict)
    for item in sent_items:
        # Must never pass the full csr_dict inside a worker task payload
        assert not any(isinstance(part, dict) for part in item)

    pd.testing.assert_frame_equal(
        serial_df.reset_index(drop=True),
        parallel_df.reset_index(drop=True),
        atol=1e-10,
    )


def test_spatial_hvg_multiprocessing_skips_failed_gene_like_serial(monkeypatch):
    sp = SPFinder(_make_grid_adata(n_genes=4))
    sp.get_genes_csr_array(min_cells=1, normalize=False)
    # Inject an all-zero gene matrix that causes OT division-by-zero failure
    sp.csr_dict["bad_zero_gene"] = csr_matrix(sp.csr_dict["g0"].shape, dtype=np.float32)

    sp.spatial_high_variable_genes(thread=2)
    assert "bad_zero_gene" not in set(sp.global_distance["Gene"])
    assert set(sp.global_distance["Gene"]) == {"g0", "g1", "g2", "g3"}


# --- 2. get_all_labels bugs ---


def test_get_all_labels_handles_non_contiguous_and_string_labels_and_inferred_n_comp():
    sp = SPFinder(_make_grid_adata(n_genes=4))
    # Use n_comp=5 (not 20!) to verify get_all_labels matches self.patterns n_comp
    sp.patterns = {
        "g0": _make_dummy_gmm(n_comp=5, shift=1.0),
        "g1": _make_dummy_gmm(n_comp=5, shift=6.0),
    }
    # Non-0-based / string pattern labels that break iloc positional indexing
    mat_a = np.zeros((10, 10), dtype=np.float64)
    mat_a[:5, :5] = 1.0
    mat_b = np.zeros((10, 10), dtype=np.float64)
    mat_b[5:, 5:] = 1.0
    sp.patterns_binary_matrix_dict = {"cluster_B": mat_b, "cluster_A": mat_a}

    sp.get_all_labels()
    assert sp.all_labels is not None
    assert set(sp.all_labels.index) == {"g0", "g1"}
    assert set(sp.all_labels["label"]).issubset({"cluster_A", "cluster_B"})
    assert np.isfinite(sp.all_labels["value"]).all()


def test_get_all_labels_raises_clear_error_when_missing_prerequisites():
    sp = SPFinder(_make_grid_adata(n_genes=3))
    with pytest.raises(ValueError, match="get_pattern_array"):
        sp.get_all_labels()


# --- 3. set_adata atomicity and DataFrame spatial coordinates ---


def test_set_adata_does_not_store_invalid_adata_on_failure():
    sp = SPFinder()
    invalid = ad.AnnData(X=np.ones((3, 2), dtype=np.float32))
    with pytest.raises(ValueError, match="must contain either"):
        sp.set_adata(invalid)
    assert sp.adata is None
    assert sp._scope is None


def test_set_adata_accepts_dataframe_obsm_spatial():
    adata = ad.AnnData(X=np.ones((3, 2), dtype=np.float32))
    adata.obsm["spatial"] = pd.DataFrame({"cx": [10, 12, 14], "cy": [5, 7, 9]}, index=adata.obs_names)
    sp = SPFinder(adata)
    np.testing.assert_array_equal(sp.adata.obs["x"].to_numpy(), [0, 2, 4])
    np.testing.assert_array_equal(sp.adata.obs["y"].to_numpy(), [0, 2, 4])


# --- 4. preprocess / fit_pattern / get_genes_csr_array ---


def test_fit_pattern_skips_hvg_when_n_top_genes_non_positive_and_accepts_series_gene_list(
    monkeypatch,
):
    sp = SPFinder(_make_grid_adata(n_genes=5))

    def forbid_hvg(*args, **kwargs):
        raise AssertionError("highly_variable_genes should not be called")

    monkeypatch.setattr(spfinder_module.sc.pp, "highly_variable_genes", forbid_hvg)

    # Pass a pandas Series (not a list!) including a missing gene
    genes_series = pd.Series(["g0", "g1", "nonexistent_gene"])
    sp.fit_pattern(n_comp=3, min_cells=1, gene_list=genes_series)
    assert sp.patterns is not None
    assert set(sp.patterns.keys()) == {"g0", "g1"}


def test_get_genes_csr_array_skips_hvg_and_missing_genes_in_gene_list(monkeypatch):
    sp = SPFinder(_make_grid_adata(n_genes=4))

    def forbid_hvg(*args, **kwargs):
        raise AssertionError("highly_variable_genes should not be called")

    monkeypatch.setattr(spfinder_module.sc.pp, "highly_variable_genes", forbid_hvg)

    sp.get_genes_csr_array(min_cells=1, normalize=False, gene_list=("g0", "missing_g"))
    assert set(sp.csr_dict.keys()) == {"g0"}


# --- 5. Unimplemented mode='test' & input validation ---


def test_mode_test_raises_not_implemented():
    sp = SPFinder(_make_grid_adata(n_genes=3))
    sp.genes_labels = pd.DataFrame({"gene_id": ["g0", "g1"], "labels": [0, 0]})

    with pytest.raises(NotImplementedError):
        sp.get_pattern_array(mode="test")

    with pytest.raises(NotImplementedError):
        sp.get_custom_pattern(["g0", "g1"], mode="test")


def test_merge_bin_validates_before_invalidating():
    sp = SPFinder(_make_grid_adata(n_genes=3))
    sp.patterns = {"g0": object()}
    with pytest.raises(ValueError):
        sp.merge_bin(0)
    assert sp.patterns is not None


def test_get_pattern_of_given_genes_rejects_string_input():
    sp = SPFinder(_make_grid_adata(n_genes=3))
    with pytest.raises(ValueError, match="sequence"):
        sp.get_pattern_of_given_genes("g0")


# --- 6. np.percentile single computation & non-truncating integer capping ---


def test_get_genes_csr_array_computes_percentile_once_and_preserves_fractional_cap(
    monkeypatch,
):
    # Integer expression matrix where 75th percentile is fractional:
    # [1, 2, 3, 10] -> np.percentile(..., 75) == 4.75
    X = csr_matrix(np.array([[1, 2], [2, 4], [3, 6], [10, 20]], dtype=np.int32))
    adata = ad.AnnData(
        X=X,
        obs=pd.DataFrame({"x": [0, 0, 1, 1], "y": [0, 1, 0, 1]}, index=["s0", "s1", "s2", "s3"]),
        var=pd.DataFrame(index=["g0", "g1"]),
    )
    sp = SPFinder(adata)

    call_count = 0
    real_percentile = np.percentile

    def counting_percentile(*args, **kwargs):
        nonlocal call_count
        call_count += 1
        return real_percentile(*args, **kwargs)

    monkeypatch.setattr(spfinder_module.np, "percentile", counting_percentile)

    sp.get_genes_csr_array(min_cells=1, normalize=False, vmax=75.0)
    # Exactly once per gene (2 genes), not 3x per gene
    assert call_count == 2
    assert sp.csr_dict["g0"][1, 1] == pytest.approx(4.75)
    assert sp.csr_dict["g1"][1, 1] == pytest.approx(9.5)

    # vmax=100.0 skips percentile entirely
    call_count = 0
    sp.get_genes_csr_array(min_cells=1, normalize=False, vmax=100.0)
    assert call_count == 0
    assert sp.csr_dict["g0"][1, 1] == 10


def test_spatial_hvg_computes_percentile_once_and_preserves_fractional_global_cap(
    monkeypatch,
):
    # Row sums are [1, 2, 3, 10] -> 75th percentile is 4.75
    X = csr_matrix(np.array([[1], [2], [3], [10]], dtype=np.int32))
    adata = ad.AnnData(
        X=X,
        obs=pd.DataFrame({"x": [0, 0, 1, 1], "y": [0, 1, 0, 1]}, index=["s0", "s1", "s2", "s3"]),
        var=pd.DataFrame(index=["g0"]),
    )
    sp = SPFinder(adata)
    sp.get_genes_csr_array(min_cells=1, normalize=False, vmax=100.0)

    call_count = 0
    real_percentile = np.percentile

    def counting_percentile(*args, **kwargs):
        nonlocal call_count
        call_count += 1
        return real_percentile(*args, **kwargs)

    seen_global = []

    def fake_ot(global_mat, gene_mat):
        seen_global.append(global_mat.copy())
        return 1.0

    monkeypatch.setattr(spfinder_module.np, "percentile", counting_percentile)
    monkeypatch.setattr(spfinder_module, "calculate_ot_distance", fake_ot)

    sp.spatial_high_variable_genes(vmax=75.0, thread=1)
    assert call_count == 1
    assert len(seen_global) == 1
    assert seen_global[0][1, 1] == pytest.approx(4.75)
