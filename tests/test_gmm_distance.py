"""Correctness, numerical stability, edge-case, and performance tests for GMM distances."""

import time

import numpy as np
import pytest
from scipy.optimize import linear_sum_assignment
from sklearn.mixture import GaussianMixture

from STMiner.Algorithm.distance import (
    build_gmm_distance_array,
    compare_gmm_distance,
    distribution_distance,
    get_hellinger_distance,
)


def _fit_synthetic_gmm(n_comp, dim=2, seed=0, covariance_type="full"):
    rng = np.random.default_rng(seed)
    pts = rng.normal(loc=seed * 0.5, scale=2.0, size=(max(80, n_comp * 8), dim))
    return GaussianMixture(
        n_components=n_comp,
        covariance_type=covariance_type,
        random_state=seed,
        reg_covar=1e-3,
        max_iter=50,
    ).fit(pts)


def _make_manual_gmm(weights, means, covs):
    weights = np.asarray(weights, dtype=np.float64)
    means = np.asarray(means, dtype=np.float64)
    covs = np.asarray(covs, dtype=np.float64)
    gmm = GaussianMixture(n_components=len(weights))
    gmm.weights_ = weights
    gmm.means_ = means
    gmm.covariances_ = covs
    return gmm


def _reference_distribution_distance(gmm1, gmm2):
    w1, m1, c1 = gmm1.weights_, gmm1.means_, gmm1.covariances_
    w2, m2, c2 = gmm2.weights_, gmm2.means_, gmm2.covariances_
    assert len(w1) == len(w2)
    cost = np.zeros((len(w1), len(w2)), dtype=np.float64)
    for i in range(len(w1)):
        for j in range(len(w2)):
            mc = 0.5 * (c1[i] + c2[j])
            diff = m1[i] - m2[j]
            _, ld_m = np.linalg.slogdet(mc)
            _, ld_1 = np.linalg.slogdet(c1[i])
            _, ld_2 = np.linalg.slogdet(c2[j])
            db = (
                0.125 * float(diff.T @ np.linalg.solve(mc, diff))
                + 0.5 * ld_m
                - 0.25 * (ld_1 + ld_2)
            )
            hd = np.sqrt(max(0.0, -np.expm1(-db)))
            cost[i, j] = (w1[i] + w2[j]) * hd
    r, c = linear_sum_assignment(cost)
    return float(cost[r, c].sum())


@pytest.mark.parametrize("dim", [1, 2, 3, 5])
def test_distribution_distance_matches_analytical_formula(dim):
    g1 = _fit_synthetic_gmm(n_comp=6, dim=dim, seed=10 + dim)
    g2 = _fit_synthetic_gmm(n_comp=6, dim=dim, seed=20 + dim)
    actual = distribution_distance(g1, g2)
    expected = _reference_distribution_distance(g1, g2)
    assert actual == pytest.approx(expected, rel=1e-12, abs=1e-12)
    assert distribution_distance(g2, g1) == pytest.approx(actual, rel=1e-12, abs=1e-12)
    assert distribution_distance(g1, g1) == pytest.approx(0.0, abs=1e-14)


def test_unequal_component_counts_raise_explicit_value_error_in_both_directions():
    gmm_10 = _fit_synthetic_gmm(n_comp=10, dim=2, seed=1)
    gmm_5 = _fit_synthetic_gmm(n_comp=5, dim=2, seed=2)

    with pytest.raises(ValueError, match="component counts must match"):
        distribution_distance(gmm_10, gmm_5)

    with pytest.raises(ValueError, match="component counts must match"):
        distribution_distance(gmm_5, gmm_10)

    with pytest.raises(ValueError, match="component counts must match"):
        build_gmm_distance_array({"g10": gmm_10, "g5": gmm_5})

    with pytest.raises(ValueError, match="component counts must match"):
        compare_gmm_distance(gmm_5, {"g10": gmm_10})


def test_feature_dimension_mismatch_raises_value_error_without_oob_read():
    g_1d = _fit_synthetic_gmm(n_comp=3, dim=1, seed=1)
    g_2d = _fit_synthetic_gmm(n_comp=3, dim=2, seed=2)
    g_3d = _fit_synthetic_gmm(n_comp=3, dim=3, seed=3)

    for a, b in [(g_2d, g_1d), (g_1d, g_2d), (g_2d, g_3d), (g_3d, g_2d), (g_1d, g_3d)]:
        with pytest.raises(ValueError, match="dimension"):
            distribution_distance(a, b)

    with pytest.raises(ValueError):
        get_hellinger_distance(
            np.eye(2), np.zeros(2), np.eye(3), np.zeros(3)
        )
    with pytest.raises(ValueError):
        get_hellinger_distance(
            np.eye(2), np.zeros(2), np.eye(1), np.zeros(1)
        )


@pytest.mark.parametrize("bad_val", [np.nan, np.inf, -np.inf])
def test_nan_and_inf_parameters_raise_value_error_never_zero(bad_val):
    valid = _make_manual_gmm([1.0], [[0.0, 0.0]], [[[2.0, 0.5], [0.5, 2.0]]])

    bad_mean = _make_manual_gmm([1.0], [[bad_val, 0.0]], [[[2.0, 0.5], [0.5, 2.0]]])
    with pytest.raises(ValueError, match="finite"):
        distribution_distance(bad_mean, valid)

    bad_cov = _make_manual_gmm([1.0], [[0.0, 0.0]], [[[bad_val, 0.0], [0.0, 1.0]]])
    with pytest.raises(ValueError, match="finite"):
        distribution_distance(bad_cov, valid)

    bad_weight = _make_manual_gmm([bad_val], [[0.0, 0.0]], [[[1.0, 0.0], [0.0, 1.0]]])
    with pytest.raises(ValueError, match="finite"):
        distribution_distance(bad_weight, valid)

    with pytest.raises(ValueError):
        get_hellinger_distance(
            np.eye(2),
            np.array([bad_val, 0.0]),
            np.eye(2),
            np.zeros(2),
        )


@pytest.mark.parametrize(
    "bad_cov",
    [
        [[-1.0, 0.0], [0.0, -1.0]],  # negative-definite (det = +1 > 0, trace < 0)
        [[0.0, 0.0], [0.0, 1.0]],    # singular (det = 0)
        [[1.0, 2.0], [2.0, 1.0]],    # indefinite (det = -3 < 0)
        [[2.0, 1.5], [0.0, 2.0]],    # non-symmetric
    ],
)
def test_non_spd_covariances_raise_value_error(bad_cov):
    g_valid = _make_manual_gmm([1.0], [[0.0, 0.0]], [np.eye(2)])
    g_bad = _make_manual_gmm([1.0], [[5.0, 0.0]], [bad_cov])

    with pytest.raises(ValueError, match="positive-definite|symmetric"):
        distribution_distance(g_bad, g_valid)

    with pytest.raises(ValueError):
        get_hellinger_distance(
            np.asarray(bad_cov, dtype=np.float64),
            np.zeros(2),
            np.eye(2),
            np.ones(2),
        )


@pytest.mark.parametrize("scale", [1.0, 1e-153, 1e-220, 1e200])
def test_extreme_scale_covariances_preserve_scale_invariant_distance(scale):
    # Sigma1 = s * I_2, Sigma2 = 4*s * I_2 with identical means:
    # Exact Hellinger = sqrt(1 - 2 / 2.5) = sqrt(0.2); weighted sum = 2 * sqrt(0.2).
    expected_hd = np.sqrt(0.2)
    g1 = _make_manual_gmm([1.0], [[0.0, 0.0]], [scale * np.eye(2)])
    g2 = _make_manual_gmm([1.0], [[0.0, 0.0]], [4.0 * scale * np.eye(2)])

    assert distribution_distance(g1, g2) == pytest.approx(2.0 * expected_hd, rel=1e-12)
    assert get_hellinger_distance(
        scale * np.eye(2),
        np.zeros(2),
        4.0 * scale * np.eye(2),
        np.zeros(2),
    ) == pytest.approx(expected_hd, rel=1e-12)


def test_high_dimensional_small_variance_does_not_underflow_determinant():
    # D=40 with variance 1e-10 -> raw det = 1e-400 (underflows float64 det to 0.0),
    # while Cholesky log-det remains exact: H = sqrt(1 - (2/2.5)^(40/2)) = sqrt(1 - 0.8^20).
    dim = 40
    scale = 1e-10
    expected_hd = np.sqrt(1.0 - (0.8 ** (dim / 2.0)))
    g1 = _make_manual_gmm([1.0], [np.zeros(dim)], [scale * np.eye(dim)])
    g2 = _make_manual_gmm([1.0], [np.zeros(dim)], [4.0 * scale * np.eye(dim)])

    assert distribution_distance(g1, g2) == pytest.approx(2.0 * expected_hd, rel=1e-12)
    assert get_hellinger_distance(
        scale * np.eye(dim),
        np.zeros(dim),
        4.0 * scale * np.eye(dim),
        np.zeros(dim),
    ) == pytest.approx(expected_hd, rel=1e-12)


@pytest.mark.parametrize("cov_type", ["full", "tied", "diag", "spherical"])
def test_sklearn_covariance_types_supported(cov_type):
    g1 = _fit_synthetic_gmm(n_comp=4, dim=2, seed=11, covariance_type=cov_type)
    g2 = _fit_synthetic_gmm(n_comp=4, dim=2, seed=22, covariance_type=cov_type)
    dist = distribution_distance(g1, g2)
    assert np.isfinite(dist) and 0.0 <= dist <= 2.0
    assert distribution_distance(g1, g1) == pytest.approx(0.0, abs=1e-14)


def test_get_hellinger_distance_identical_gaussian_is_exact_zero():
    cov = np.array([[3.7, 1.3], [1.3, 2.9]], dtype=np.float64)
    mean = np.array([12.3, 45.6], dtype=np.float64)
    assert get_hellinger_distance(cov, mean, cov, mean) == 0.0


def test_build_and_compare_empty_and_single():
    assert build_gmm_distance_array({}).empty

    g1 = _fit_synthetic_gmm(n_comp=4, dim=2, seed=7)
    single_df = build_gmm_distance_array({"only": g1})
    assert list(single_df.index) == ["only"]
    assert single_df.loc["only", "only"] == 0.0

    empty_cmp = compare_gmm_distance(g1, {})
    assert empty_cmp.empty


def test_build_gmm_distance_array_performance_20_components():
    rng = np.random.default_rng(123)
    gmm_dict = {}
    for idx in range(80):
        w = rng.random(20)
        w /= w.sum()
        means = rng.uniform(0.0, 50.0, size=(20, 2))
        a = rng.normal(size=(20, 2, 2))
        covs = np.einsum("kij,klj->kil", a, a) + np.eye(2)[None, :, :] * 0.5
        gmm_dict[f"g{idx}"] = _make_manual_gmm(w, means, covs)

    _ = distribution_distance(gmm_dict["g0"], gmm_dict["g1"])

    t0 = time.perf_counter()
    df = build_gmm_distance_array(gmm_dict)
    elapsed = time.perf_counter() - t0

    assert df.shape == (80, 80)
    assert np.allclose(df.to_numpy(), df.to_numpy().T)
    assert elapsed < 0.6, f"build_gmm_distance_array too slow: {elapsed:.3f}s"
