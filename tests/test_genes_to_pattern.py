"""Correctness, edge-case, and memory tests for SPFinder._genes_to_pattern."""

import tracemalloc

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from STMiner import SPFinder


def _make_sp(X, x, y, var_names):
    adata = ad.AnnData(
        X=X,
        obs=pd.DataFrame({"x": x, "y": y}, index=[f"s{i}" for i in range(len(x))]),
        var=pd.DataFrame(index=var_names),
    )
    return SPFinder(adata)


@pytest.mark.parametrize("matrix_fmt", ["csr", "csc", "dense"])
def test_genes_to_pattern_vote_rate_and_scaling(matrix_fmt):
    raw = np.array(
        [
            [2.0, 4.0, 0.0],  # (0, 0): expressed in g0, g1 (2/3)
            [2.0, 0.0, 0.0],  # (1, 2): expressed in g0 only (1/3)
            [0.0, 0.0, 5.0],  # (2, 1): expressed in g2 only (1/3)
        ],
        dtype=np.float32,
    )
    if matrix_fmt == "csr":
        X = sparse.csr_matrix(raw)
    elif matrix_fmt == "csc":
        X = sparse.csc_matrix(raw)
    else:
        X = raw

    sp = _make_sp(X, x=[0, 1, 2], y=[0, 2, 1], var_names=["g0", "g1", "g2"])

    # vote_rate=0.0 keeps all nonzero coordinates
    binary0, total0 = sp._genes_to_pattern(["g0", "g1", "g2"], vote_rate=0.0)
    expected0 = np.zeros((3, 3), dtype=np.float64)
    expected0[0, 0] = 50.0 + 100.0  # g0 contributes 50, g1 contributes 100
    expected0[1, 2] = 50.0          # g0 contributes 50
    expected0[2, 1] = 100.0         # g2 contributes 100
    np.testing.assert_allclose(total0, expected0)
    np.testing.assert_array_equal(binary0, (expected0 != 0).astype(np.float64))
    assert total0.dtype == np.float64
    assert binary0.dtype == np.float64

    # vote_rate=0.5 keeps only coordinates present in >= 2/3 genes -> (0, 0)
    binary5, total5 = sp._genes_to_pattern(["g0", "g1", "g2"], vote_rate=0.5)
    expected5 = np.zeros((3, 3), dtype=np.float64)
    expected5[0, 0] = 150.0
    np.testing.assert_allclose(total5, expected5)
    np.testing.assert_array_equal(binary5, (expected5 != 0).astype(np.float64))

    # vote_rate=1.0 keeps nothing because no coord is in all 3 genes
    binary1, total1 = sp._genes_to_pattern(["g0", "g1", "g2"], vote_rate=1.0)
    np.testing.assert_array_equal(total1, np.zeros((3, 3)))
    np.testing.assert_array_equal(binary1, np.zeros((3, 3)))


def test_genes_to_pattern_handles_duplicate_coordinates():
    # Two spots share (0, 1) as happens after merge_bin()
    X = sparse.csr_matrix(
        np.array(
            [
                [1.0, 0.0],  # (0, 1)
                [3.0, 2.0],  # (0, 1) duplicate coord -> g0 sums to 4, g1 sums to 2
                [4.0, 0.0],  # (2, 0) -> g0=4, g1=0
            ],
            dtype=np.float32,
        )
    )
    sp = _make_sp(X, x=[0, 0, 2], y=[1, 1, 0], var_names=["g0", "g1"])

    binary, total = sp._genes_to_pattern(["g0", "g1"], vote_rate=1.0)
    # g0: (0,1)=4, (2,0)=4 -> scaled: (0,1)=50, (2,0)=50
    # g1: (0,1)=2 -> scaled: (0,1)=100
    # Only (0,1) passes vote_rate=1.0 (present in both genes)
    expected = np.zeros((3, 2), dtype=np.float64)
    expected[0, 1] = 150.0
    np.testing.assert_allclose(total, expected)
    np.testing.assert_array_equal(binary, (expected != 0).astype(np.float64))


def test_genes_to_pattern_handles_all_zero_gene():
    X = sparse.csr_matrix(
        np.array(
            [
                [0.0, 5.0],
                [0.0, 5.0],
            ],
            dtype=np.float32,
        )
    )
    sp = _make_sp(X, x=[0, 1], y=[0, 1], var_names=["zero_gene", "expr_gene"])

    binary, total = sp._genes_to_pattern(["zero_gene", "expr_gene"], vote_rate=0.5)
    expected = np.zeros((2, 2), dtype=np.float64)
    expected[0, 0] = 50.0
    expected[1, 1] = 50.0
    np.testing.assert_allclose(total, expected)
    np.testing.assert_array_equal(binary, (expected != 0).astype(np.float64))


def test_genes_to_pattern_rejects_empty_and_missing_genes():
    X = sparse.csr_matrix(np.array([[1.0, 2.0]], dtype=np.float32))
    sp = _make_sp(X, x=[0], y=[0], var_names=["g0", "g1"])

    with pytest.raises(ValueError, match="at least one"):
        sp._genes_to_pattern([], vote_rate=0.0)

    with pytest.raises(ValueError, match="not found in adata.var_names"):
        sp._genes_to_pattern(["missing_gene"], vote_rate=0.0)


def test_genes_to_pattern_avoids_python_tuple_memory_blowup():
    rng = np.random.default_rng(42)
    nx, ny = 40, 40
    n_obs = 1000
    n_genes = 400
    xs = rng.integers(0, nx, size=n_obs)
    ys = rng.integers(0, ny, size=n_obs)
    # ~50% nonzero density => ~200,000 nonzero entries across 400 genes.
    # Accumulating Python (x, y) tuples in a list + Counter uses > 20 MiB;
    # vectorized NumPy accumulation stays well under 5 MiB.
    dense = rng.integers(0, 3, size=(n_obs, n_genes), dtype=np.int16)
    X = sparse.csr_matrix(dense)
    var_names = [f"gene_{i}" for i in range(n_genes)]
    sp = _make_sp(X, x=xs, y=ys, var_names=var_names)

    tracemalloc.start()
    try:
        binary, total = sp._genes_to_pattern(var_names, vote_rate=0.2)
        _, peak_bytes = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()

    assert binary.shape == total.shape
    assert peak_bytes < 5 * 1024 * 1024, (
        f"Peak Python memory too high: {peak_bytes / (1024 * 1024):.2f} MiB"
    )
