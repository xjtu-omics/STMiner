import numpy as np
import ot
import pandas as pd
from numba import njit
from scipy.spatial.distance import cosine
from tqdm import tqdm

from STMiner.Algorithm.AlgUtils import get_exp_array
from STMiner.Algorithm.algorithm import linear_sum
from STMiner.Utils.utils import issparse


def _normalize_covariances(gmm, n_comp: int, dim: int) -> np.ndarray:
    cov_type = getattr(gmm, "covariance_type", "full")
    raw_covs = np.asarray(gmm.covariances_, dtype=np.float64)
    if not np.isfinite(raw_covs).all():
        raise ValueError("GMM parameters must be finite (no NaN or Inf).")

    if cov_type == "full":
        if raw_covs.shape != (n_comp, dim, dim):
            raise ValueError(
                f"Expected full covariance shape {(n_comp, dim, dim)}, got {raw_covs.shape}."
            )
        return np.ascontiguousarray(raw_covs, dtype=np.float64)
    if cov_type == "tied":
        if raw_covs.shape != (dim, dim):
            raise ValueError(
                f"Expected tied covariance shape {(dim, dim)}, got {raw_covs.shape}."
            )
        return np.ascontiguousarray(
            np.broadcast_to(raw_covs, (n_comp, dim, dim)).copy(), dtype=np.float64
        )
    if cov_type == "diag":
        if raw_covs.shape != (n_comp, dim):
            raise ValueError(
                f"Expected diag covariance shape {(n_comp, dim)}, got {raw_covs.shape}."
            )
        covs = np.zeros((n_comp, dim, dim), dtype=np.float64)
        idx = np.arange(dim)
        covs[:, idx, idx] = raw_covs
        return covs
    if cov_type == "spherical":
        if raw_covs.shape != (n_comp,):
            raise ValueError(
                f"Expected spherical covariance shape {(n_comp,)}, got {raw_covs.shape}."
            )
        return np.ascontiguousarray(
            raw_covs[:, None, None] * np.eye(dim, dtype=np.float64)[None, :, :],
            dtype=np.float64,
        )
    raise ValueError(f"Unsupported GMM covariance_type: {cov_type!r}.")


@njit
def _logdet_2d_sym(a, b, d):
    if 1e-120 <= a <= 1e120 and 1e-120 <= d <= 1e120:
        det = a * d - b * b
        if det <= 0.0:
            return -np.inf
        return np.log(det)
    s = a if a >= d else d
    if s <= 0.0:
        return -np.inf
    inv_s = 1.0 / s
    as_ = a * inv_s
    bs = b * inv_s
    ds = d * inv_s
    sdet = as_ * ds - bs * bs
    if sdet <= 0.0:
        return -np.inf
    return 2.0 * np.log(s) + np.log(sdet)


@njit
def _cholesky_logdets_nd(covs):
    n_comp = covs.shape[0]
    dim = covs.shape[1]
    out = np.empty(n_comp, dtype=np.float64)
    for i in range(n_comp):
        chol = np.linalg.cholesky(covs[i])
        acc = 0.0
        for r in range(dim):
            diag_r = chol[r, r]
            if diag_r <= 0.0:
                raise ValueError("GMM covariance matrices must be symmetric positive-definite.")
            acc += np.log(diag_r)
        out[i] = 2.0 * acc
    return out


def _extract_gmm_params(gmm):
    """Validate and extract contiguous float64 GMM parameters and exact log(det(cov))."""
    weights = np.ascontiguousarray(gmm.weights_, dtype=np.float64)
    means = np.ascontiguousarray(gmm.means_, dtype=np.float64)
    if not (np.isfinite(weights).all() and np.isfinite(means).all()):
        raise ValueError("GMM parameters must be finite (no NaN or Inf).")
    if (
        weights.ndim != 1
        or means.ndim != 2
        or weights.shape[0] != means.shape[0]
        or weights.shape[0] == 0
        or means.shape[1] == 0
    ):
        raise ValueError("Invalid GMM weights or means shape.")
    if np.any(weights < 0.0):
        raise ValueError("GMM component weights must be non-negative.")

    n_comp, dim = means.shape
    covs = _normalize_covariances(gmm, n_comp, dim)

    covs_t = np.swapaxes(covs, 1, 2)
    diag_vals = np.diagonal(covs, axis1=1, axis2=2)
    if not np.all(diag_vals > 0.0):
        raise ValueError("GMM covariance matrices must be symmetric positive-definite.")
    max_diag = np.max(diag_vals, axis=1)
    asym = np.max(np.abs(covs - covs_t), axis=(1, 2))
    if np.any(asym > 1e-6 * max_diag):
        raise ValueError("GMM covariance matrices must be symmetric positive-definite.")
    covs = np.ascontiguousarray(0.5 * (covs + covs_t), dtype=np.float64)

    if dim == 2:
        log_dets = np.empty(n_comp, dtype=np.float64)
        for k in range(n_comp):
            ld = _logdet_2d_sym(covs[k, 0, 0], covs[k, 0, 1], covs[k, 1, 1])
            if not np.isfinite(ld):
                raise ValueError(
                    "GMM covariance matrices must be symmetric positive-definite."
                )
            log_dets[k] = ld
    else:
        try:
            # First check SPD via NumPy, then compute log-dets with the identical
            # Numba Cholesky kernel used inside _gmm_cost_matrix_nd so self-distances
            # cancel to exact zero without BLAS implementation drift.
            np.linalg.cholesky(covs)
            log_dets = _cholesky_logdets_nd(covs)
        except Exception as exc:
            raise ValueError(
                "GMM covariance matrices must be symmetric positive-definite."
            ) from exc
    return weights, means, covs, log_dets


@njit
def _hellinger_2d_sym(a, b, d, ld1, ld2, dx, dy):
    """Exact 2D Hellinger distance for validated SPD components with mean cov [[a, b], [b, d]]."""
    if 1e-120 <= a <= 1e120 and 1e-120 <= d <= 1e120:
        det = a * d - b * b
        if det <= 0.0:
            return 1.0
        quad = (d * dx * dx - 2.0 * b * dx * dy + a * dy * dy) / det
        log_det = np.log(det)
    else:
        s = a if a >= d else d
        if s <= 0.0:
            return 1.0
        inv_s = 1.0 / s
        as_ = a * inv_s
        bs = b * inv_s
        ds = d * inv_s
        sdet = as_ * ds - bs * bs
        if sdet <= 0.0:
            return 1.0
        log_det = 2.0 * np.log(s) + np.log(sdet)
        inv_sqrt_s = 1.0 / np.sqrt(s)
        dxs = dx * inv_sqrt_s
        dys = dy * inv_sqrt_s
        quad = (ds * dxs * dxs - 2.0 * bs * dxs * dys + as_ * dys * dys) / sdet
    db = 0.125 * quad + 0.5 * log_det - 0.25 * (ld1 + ld2)
    if np.isnan(db):
        return np.nan
    if db <= 0.0:
        return 0.0
    return np.sqrt(-np.expm1(-db))


@njit
def _gmm_cost_matrix_2d(w1, m1, c1, ld1, w2, m2, c2, ld2, out):
    """Fill the (n, n) weighted Hellinger cost matrix for validated 2D Gaussian mixtures."""
    n1 = w1.shape[0]
    n2 = w2.shape[0]
    for i in range(n1):
        w1i = w1[i]
        m1x = m1[i, 0]
        m1y = m1[i, 1]
        c1_00 = c1[i, 0, 0]
        c1_01 = c1[i, 0, 1]
        c1_11 = c1[i, 1, 1]
        ld1i = ld1[i]
        for j in range(n2):
            a = 0.5 * (c1_00 + c2[j, 0, 0])
            b = 0.5 * (c1_01 + c2[j, 0, 1])
            d = 0.5 * (c1_11 + c2[j, 1, 1])
            hd = _hellinger_2d_sym(
                a, b, d, ld1i, ld2[j], m1x - m2[j, 0], m1y - m2[j, 1]
            )
            out[i, j] = (w1i + w2[j]) * hd


@njit
def _gmm_cost_matrix_nd(w1, m1, c1, ld1, w2, m2, c2, ld2, out):
    """Fill the (n, n) weighted Hellinger cost matrix for validated arbitrary-D mixtures via Cholesky."""
    n1 = w1.shape[0]
    n2 = w2.shape[0]
    dim = m1.shape[1]
    y_buf = np.empty(dim, dtype=np.float64)
    for i in range(n1):
        w1i = w1[i]
        m1i = m1[i]
        c1i = c1[i]
        ld1i = ld1[i]
        for j in range(n2):
            mean_cov = 0.5 * (c1i + c2[j])
            chol = np.linalg.cholesky(mean_cov)
            log_det_m = 0.0
            quad = 0.0
            for r in range(dim):
                diag_r = chol[r, r]
                log_det_m += np.log(diag_r)
                acc = m1i[r] - m2[j, r]
                for c_idx in range(r):
                    acc -= chol[r, c_idx] * y_buf[c_idx]
                val_y = acc / diag_r
                y_buf[r] = val_y
                quad += val_y * val_y
            log_det_m *= 2.0
            db = 0.125 * quad + 0.5 * log_det_m - 0.25 * (ld1i + ld2[j])
            if np.isnan(db):
                hd = np.nan
            elif db <= 0.0:
                hd = 0.0
            else:
                hd = np.sqrt(-np.expm1(-db))
            out[i, j] = (w1i + w2[j]) * hd


def _pair_distance_from_params(p1, p2, cost_buffers):
    w1, m1, c1, ld1 = p1
    w2, m2, c2, ld2 = p2
    if m1.shape[1] != m2.shape[1]:
        raise ValueError(
            f"GMM feature dimensions must match, got {m1.shape[1]} and {m2.shape[1]}."
        )
    if w1.shape[0] != w2.shape[0]:
        raise ValueError(
            f"GMM component counts must match for 1-to-1 linear assignment, "
            f"got {w1.shape[0]} and {w2.shape[0]}."
        )
    shape = (w1.shape[0], w2.shape[0])
    cost = cost_buffers.get(shape)
    if cost is None:
        cost = np.empty(shape, dtype=np.float64)
        cost_buffers[shape] = cost
    if m1.shape[1] == 2:
        _gmm_cost_matrix_2d(w1, m1, c1, ld1, w2, m2, c2, ld2, cost)
    else:
        _gmm_cost_matrix_nd(w1, m1, c1, ld1, w2, m2, c2, ld2, cost)
    return linear_sum(cost)


def distribution_distance(first_gmm, second_gmm):
    """
    Calculates the distance between gmm1 and gmm2
    :param first_gmm: The first GMM model
    :type first_gmm:
    :param second_gmm: The second GMM model
    :type second_gmm:
    :return: Distance between gmm1 and gmm2
    :rtype: np.float64
    """
    p1 = _extract_gmm_params(first_gmm)
    p2 = _extract_gmm_params(second_gmm)
    return _pair_distance_from_params(p1, p2, {})


def get_bh_distance(gmm1_covs, gmm1_means, gmm2_covs, gmm2_means):
    mean_cov = (gmm1_covs + gmm2_covs) / 2
    mean_cov_det = np.linalg.det(mean_cov)
    mean_cov_inv = np.linalg.inv(mean_cov)
    means_diff = gmm1_means - gmm2_means
    first_term = (means_diff.T @ mean_cov_inv @ means_diff) / 8
    second_term = np.log(mean_cov_det / (np.sqrt(np.linalg.det(gmm1_covs) * np.linalg.det(gmm2_covs)))) / 2
    result = first_term + second_term
    return result


@njit
def _validate_single_gaussian(cov, mean):
    dim = mean.shape[0]
    for r in range(dim):
        if not np.isfinite(mean[r]):
            raise ValueError("Gaussian parameters must be finite (no NaN or Inf).")
        for c in range(dim):
            if not np.isfinite(cov[r, c]):
                raise ValueError("Gaussian parameters must be finite (no NaN or Inf).")
    max_diag = 0.0
    for r in range(dim):
        if cov[r, r] <= 0.0:
            raise ValueError("Covariance matrices must be symmetric positive-definite.")
        if cov[r, r] > max_diag:
            max_diag = cov[r, r]
    tol = 1e-6 * max_diag
    for r in range(dim):
        for c in range(r + 1, dim):
            if abs(cov[r, c] - cov[c, r]) > tol:
                raise ValueError("Covariance matrices must be symmetric positive-definite.")


@njit
def get_hellinger_distance(gmm1_covs, gmm1_means, gmm2_covs, gmm2_means):
    """
    Calculates the distance between two Gaussian distributions by Hellinger distance.

    Ref:
     - https://en.wikipedia.org/wiki/Hellinger_distance
    """
    dim = gmm1_means.shape[0]
    if (
        dim == 0
        or gmm2_means.shape[0] != dim
        or gmm1_covs.shape != (dim, dim)
        or gmm2_covs.shape != (dim, dim)
    ):
        raise ValueError("Mismatched Gaussian mean or covariance shapes.")

    _validate_single_gaussian(gmm1_covs, gmm1_means)
    _validate_single_gaussian(gmm2_covs, gmm2_means)

    if dim == 2:
        c1_00 = gmm1_covs[0, 0]
        c1_11 = gmm1_covs[1, 1]
        c1_01 = 0.5 * (gmm1_covs[0, 1] + gmm1_covs[1, 0])
        s1 = c1_00 if c1_00 >= c1_11 else c1_11
        sdet1 = (c1_00 / s1) * (c1_11 / s1) - (c1_01 / s1) * (c1_01 / s1)
        if sdet1 <= 0.0:
            raise ValueError("Covariance matrices must be symmetric positive-definite.")
        ld1 = 2.0 * np.log(s1) + np.log(sdet1)

        c2_00 = gmm2_covs[0, 0]
        c2_11 = gmm2_covs[1, 1]
        c2_01 = 0.5 * (gmm2_covs[0, 1] + gmm2_covs[1, 0])
        s2 = c2_00 if c2_00 >= c2_11 else c2_11
        sdet2 = (c2_00 / s2) * (c2_11 / s2) - (c2_01 / s2) * (c2_01 / s2)
        if sdet2 <= 0.0:
            raise ValueError("Covariance matrices must be symmetric positive-definite.")
        ld2 = 2.0 * np.log(s2) + np.log(sdet2)

        return _hellinger_2d_sym(
            0.5 * (c1_00 + c2_00),
            0.5 * (c1_01 + c2_01),
            0.5 * (c1_11 + c2_11),
            ld1,
            ld2,
            gmm1_means[0] - gmm2_means[0],
            gmm1_means[1] - gmm2_means[1],
        )

    sym1 = 0.5 * (gmm1_covs + gmm1_covs.T)
    sym2 = 0.5 * (gmm2_covs + gmm2_covs.T)
    chol1 = np.linalg.cholesky(sym1)
    chol2 = np.linalg.cholesky(sym2)
    mean_cov = 0.5 * (sym1 + sym2)
    chol_m = np.linalg.cholesky(mean_cov)

    ld1 = 0.0
    ld2 = 0.0
    ld_m = 0.0
    y_buf = np.empty(dim, dtype=np.float64)
    quad = 0.0
    for r in range(dim):
        ld1 += np.log(chol1[r, r])
        ld2 += np.log(chol2[r, r])
        diag_m = chol_m[r, r]
        ld_m += np.log(diag_m)
        acc = gmm1_means[r] - gmm2_means[r]
        for c_idx in range(r):
            acc -= chol_m[r, c_idx] * y_buf[c_idx]
        val_y = acc / diag_m
        y_buf[r] = val_y
        quad += val_y * val_y

    db = 0.125 * quad + ld_m - 0.5 * (ld1 + ld2)
    if np.isnan(db):
        return np.nan
    if db <= 0.0:
        return 0.0
    return np.sqrt(-np.expm1(-db))


def build_gmm_distance_array(gmm_dict):
    """
    Generate a distance matrix by the given gmm dictionary.
    :param gmm_dict: gmm dictionary, key is gene name, value is GMM model.
    :type gmm_dict: dict
    :return: distance array
    :rtype: pd.DataFrame
    """
    gene_list = list(gmm_dict.keys())
    gene_counts = len(gene_list)
    if gene_counts == 0:
        return pd.DataFrame(dtype=np.float64)
    params = [_extract_gmm_params(gmm_dict[gene]) for gene in gene_list]
    distance_array = np.zeros((gene_counts, gene_counts), dtype=np.float64)
    cost_buffers = {}
    for i in tqdm(range(gene_counts), desc='Building distance array...'):
        pi = params[i]
        for j in range(i + 1, gene_counts):
            distance = _pair_distance_from_params(pi, params[j], cost_buffers)
            distance_array[i, j] = distance
            distance_array[j, i] = distance
    return pd.DataFrame(distance_array, index=gene_list, columns=gene_list)


def compare_gmm_distance(gmm, gmm_dict):
    p1 = _extract_gmm_params(gmm)
    gene_list = list(gmm_dict.keys())
    gene_counts = len(gene_list)
    if gene_counts == 0:
        return pd.DataFrame(columns=[0], dtype=np.float64)
    cost_buffers = {}
    distance_dict = {}
    for idx in tqdm(range(gene_counts), desc='Comparing distance...'):
        gene = gene_list[idx]
        p2 = _extract_gmm_params(gmm_dict[gene])
        distance_dict[gene] = _pair_distance_from_params(p1, p2, cost_buffers)
    df = pd.DataFrame.from_dict(distance_dict, orient='index')
    sorted_df = df.sort_values(0)
    return sorted_df


def build_cosine_similarity_array(adata, gene_list):
    gene_arr_dict = {}
    gene_list = list(gene_list)
    for gene in gene_list:
        gene_arr_dict[gene] = get_exp_array(adata, gene)
    gene_counts = len(gene_list)
    distance_array = np.zeros((gene_counts, gene_counts), dtype=np.float64)
    for i in tqdm(range(gene_counts), desc='Building distance array...'):
        for j in range(gene_counts):
            if i != j:
                distance = cosine(gene_arr_dict[gene_list[i]].flatten(),
                                  gene_arr_dict[gene_list[j]].flatten())
                distance_array[i, j] = distance
    return pd.DataFrame(distance_array, index=gene_list, columns=gene_list)


def build_mse_distance_array(adata, gene_list):
    gene_arr_dict = {}
    gene_list = list(gene_list)
    for gene in gene_list:
        gene_arr_dict[gene] = get_exp_array(adata, gene)
    gene_counts = len(gene_list)
    distance_array = np.zeros((gene_counts, gene_counts), dtype=np.float64)
    for i in tqdm(range(gene_counts), desc='Building distance array...'):
        for j in range(gene_counts):
            if i != j:
                arr_i = gene_arr_dict[gene_list[i]]
                arr_j = gene_arr_dict[gene_list[j]]
                distance = mse(arr_i, arr_j)
                distance_array[i, j] = distance
    return pd.DataFrame(distance_array, index=gene_list, columns=gene_list)


@njit()
def mse(arr_i, arr_j):
    return np.mean(np.square(arr_i - arr_j))


def build_mix_distance_array(adata, gmm_dict):
    """

    :param adata:
    :type adata:
    :param gmm_dict:
    :type gmm_dict:
    :return:
    :rtype:
    """
    gene_list = list(gmm_dict.keys())
    gene_counts = len(gene_list)
    distance_array = np.zeros((gene_counts, gene_counts), dtype=np.float64)
    for i in tqdm(range(gene_counts), desc='Building distance array...'):
        for j in range(gene_counts):
            if i != j:
                diff = adata[:, [gene_list[i]]].X - adata[:, [gene_list[j]]].X
                if issparse(diff):
                    mse_distance = np.mean(np.square(diff.todense()))
                else:
                    mse_distance = np.mean(np.square(diff))
                gmm_distance = distribution_distance(gmm_dict[gene_list[i]],
                                                     gmm_dict[gene_list[j]])
                distance_array[i, j] = mse_distance + gmm_distance
    return pd.DataFrame(distance_array, index=gene_list, columns=gene_list)


def build_ot_distance_array(csr_dict, gene_list=None):
    genes_to_build = gene_list if gene_list is not None else list(csr_dict.keys())
    gene_counts = len(genes_to_build)
    distance_array = np.zeros((gene_counts, gene_counts), dtype=np.float64)
    for i in tqdm(range(gene_counts), desc='Building distance array...'):
        for j in range(i + 1, gene_counts):
            distance = calculate_ot_distance(csr_dict[genes_to_build[i]], csr_dict[genes_to_build[j]])
            distance_array[i, j] = distance
            distance_array[j, i] = distance
    return pd.DataFrame(distance_array, index=genes_to_build, columns=genes_to_build)


def calculate_ot_distance(source, target) -> float:
    xsd = source.data
    xtd = target.data
    xs = np.array(source.nonzero()).T
    xt = np.array(target.nonzero()).T
    # uniform distribution on samples
    a = source.data[source.data > 0] / xsd.sum()
    b = target.data[target.data > 0] / xtd.sum()
    # loss matrix
    loss_matrix = ot.dist(xs, xt)
    distance = ot.emd2(a, b, loss_matrix, numItermax=200000)
    return distance
