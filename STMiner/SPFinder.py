import logging
import multiprocessing
from collections.abc import Iterable
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
import scanpy as sc
from anndata import AnnData
from scipy.sparse import csr_matrix, issparse
from scipy.stats import zscore
from sklearn import mixture
from tqdm import tqdm

from STMiner.Algorithm.AlgUtils import get_exp_array
from STMiner.Algorithm.distance import calculate_ot_distance, compare_gmm_distance
from STMiner.Algorithm.distribution import get_gmm, array_to_list
from STMiner.Algorithm.distribution import view_gmm, fit_gmms, get_gmm_from_image
from STMiner.IO.IOUtil import merge_bin_coordinate, require_positive_int
from STMiner.Plot import Plot
from STMiner.services import (
    build_distance_array_for_spfinder,
    cluster_gene_for_spfinder,
    read_bmk_dir_for_spfinder,
    read_gem_for_spfinder,
    read_h5ad_for_spfinder,
)

logger = logging.getLogger(__name__)

_MP_GLOBAL_MATRIX: Optional[csr_matrix] = None


def _init_ot_worker(global_matrix: csr_matrix) -> None:
    global _MP_GLOBAL_MATRIX
    _MP_GLOBAL_MATRIX = global_matrix


def _ot_distance_worker(item: Tuple[str, csr_matrix]) -> Tuple[str, Optional[float]]:
    key, gene_matrix = item
    try:
        return key, calculate_ot_distance(_MP_GLOBAL_MATRIX, gene_matrix)
    except Exception:
        logger.error(
            "Failed to compute OT distance for gene %s.",
            key,
            exc_info=True,
        )
        return key, None


def _normalize_gene_list(gene_list: Iterable[str], name: str = "gene_list") -> List[str]:
    if isinstance(gene_list, (str, bytes)):
        raise ValueError(f"{name} must be a sequence of gene names, not a string.")
    try:
        return list(gene_list)
    except TypeError as exc:
        raise ValueError(f"{name} must be a sequence of gene names.") from exc


def scale_array(exp_matrix: np.ndarray, total_count: np.ndarray) -> np.ndarray:
    total_sum = np.sum(exp_matrix)
    if total_sum == 0:
        return np.zeros_like(total_count)
    scale_factor = 100 / total_sum
    scaled_matrix = exp_matrix * scale_factor
    return scaled_matrix


class SPFinder:
    """
    SPFinder is a class for spatial pattern discovery and analysis in spatial transcriptomics data.
    This class provides methods for reading, preprocessing, and analyzing spatial transcriptomics data,
    including gene expression matrix handling, spatial binning, pattern extraction using Gaussian Mixture Models (GMMs),
    distance calculations (e.g., optimal transport, cosine similarity, mean squared error), clustering,
    and visualization of spatial gene expression patterns.

    - This class is designed for spatial transcriptomics data analysis and requires AnnData and related dependencies.
    - Some methods rely on external utility functions and classes (e.g., Plot, fit_gmms, calculate_ot_distance).
    - Multiprocessing is supported for some distance calculations.
    """

    def __init__(self, adata: Optional[AnnData] = None):
        self.adata = None
        self._invalidate_data_results()
        self.plot = Plot(self)
        if adata is not None:
            self.set_adata(adata)

    def _invalidate_data_results(self) -> None:
        """Discard results before changing expression data or spatial coordinates.

        Direct external mutations of adata are not tracked. Call set_adata()
        again after such edits to invalidate derived results.
        """
        self.patterns = None
        self.image_gmm = None
        self.global_distance = None
        self.custom_pattern = None
        self.csr_dict = {}
        self._highly_variable_genes = []
        self._gene_expression_edge = {}
        self._scope = None
        self._invalidate_distance_results()

    def _invalidate_distance_results(self) -> None:
        """Discard the distance matrix and everything derived from it."""
        self.genes_distance_array = None
        self._invalidate_cluster_results()

    def _invalidate_cluster_results(self) -> None:
        """Discard clustering results while retaining their upstream inputs."""
        self.filtered_distance_array = None
        self.genes_labels = None
        self.kmeans_fit_result = None
        self.mds_features = None
        self._invalidate_pattern_arrays()

    def _invalidate_pattern_arrays(self) -> None:
        """Discard both pattern representations and their derived labels."""
        self.patterns_matrix_dict = {}
        self.patterns_binary_matrix_dict = {}
        self.all_labels = None

    def set_adata(self, adata: AnnData) -> None:
        """
        Assigns the provided AnnData object and invalidates all derived results.

        The object is retained by reference. Call this method again after editing
        its expression data or coordinates externally, even for the same object.

        Args:
            adata (AnnData): The annotated data matrix to be set for the instance.
        """
        self._invalidate_data_results()
        self.adata = None
        has_obs_coordinates = "x" in adata.obs and "y" in adata.obs
        if has_obs_coordinates:
            if "spatial" not in adata.obsm:
                adata.obsm["spatial"] = adata.obs[["x", "y"]].to_numpy()
        elif "spatial" in adata.obsm:
            position = np.asarray(adata.obsm["spatial"])
            if position.ndim != 2 or position.shape[1] < 2:
                raise ValueError('adata.obsm["spatial"] must be a 2D array with at least two columns.')
            if position.shape[0] > 0:
                x_min = position[:, 0].min()
                y_min = position[:, 1].min()
                adata.obs["x"] = merge_bin_coordinate(position[:, 0], x_min, bin_size=1)
                adata.obs["y"] = merge_bin_coordinate(position[:, 1], y_min, bin_size=1)
            else:
                adata.obs["x"] = np.array([], dtype=int)
                adata.obs["y"] = np.array([], dtype=int)
        else:
            raise ValueError('AnnData must contain either obs["x"] and obs["y"] or obsm["spatial"].')
        self.adata = adata
        self._scope = (
            (0, max(self.adata.obs["y"].max(), self.adata.obs["x"].max()))
            if self.adata.n_obs > 0
            else None
        )

    def read_h5ad(self, file: str, amplification: int = 1, bin_size: int = 1, merge_bin: bool = False) -> None:
        """
        Reads an h5ad file and sets the object's adata attribute with the loaded data.

        Args:
            file (str): Path to the h5ad file to be read.
            amplification (int, optional): Amplification factor to apply to the data. Defaults to 1.
            bin_size (int, optional): Size of the bin for binning the data. Defaults to 1.
            merge_bin (bool, optional): Whether to merge bins during reading. Defaults to False.

        Returns:
            None
        """
        return read_h5ad_for_spfinder(
            self,
            file=file,
            amplification=amplification,
            bin_size=bin_size,
            merge_bin=merge_bin,
        )

    def read_bmk_dir(self, file: str, bin_size: int = 1) -> None:
        return read_bmk_dir_for_spfinder(self, file=file, bin_size=bin_size)

    def read_gem(self, file: str, bin_size: int = 40) -> None:
        return read_gem_for_spfinder(self, file=file, bin_size=bin_size)

    def merge_bin(self, bin_width: int) -> None:
        """
        Merge spatial coordinates into bins of a specified width.

        This method updates the 'x' and 'y' columns in `self.adata.obs` by grouping their values into bins of size `bin_width`.
        The binning is performed using the `merge_bin_coordinate` function, starting from the minimum value of each coordinate.

        Args:
            bin_width (int or float): The width of each bin to merge coordinates into.

        Returns:
            None

        Notes:
            - Assumes `self.adata.obs` is a pandas DataFrame with 'x' and 'y' columns.
            - The `merge_bin_coordinate` function should accept a coordinate array, a minimum value, and a bin size.
        """
        if self.adata is None or self.adata.n_obs == 0:
            raise ValueError("Please load non-empty ST data first.")
        bin_width = require_positive_int(bin_width, "bin_width")
        self._invalidate_data_results()
        self.adata.obs["x"] = merge_bin_coordinate(
            self.adata.obs["x"], self.adata.obs["x"].min(), bin_size=bin_width
        )
        self.adata.obs["y"] = merge_bin_coordinate(
            self.adata.obs["y"], self.adata.obs["y"].min(), bin_size=bin_width
        )
        self._scope = (0, max(self.adata.obs["y"].max(), self.adata.obs["x"].max()))

    def load_marked_image(self, file: str, n_components: int = 10) -> None:
        if self.adata is None:
            raise ValueError("Please load ST data first.")
        self.image_gmm = get_gmm_from_image(file, self.adata, n_components=n_components)

    # def compare_image_to_genes(self):
    #     """
    #     Compares the GMM between the marked image and the gene expression matrix.

    #     Returns:
    #         pd.DataFrame
    #     """
    #     return compare_gmm_distance(self.image_gmm, self.patterns)

    def compare_gene_to_genes(self, gene_name: str) -> pd.DataFrame:
        """
        Compares the Gaussian Mixture Model (GMM) of a specified gene to the GMMs of all genes in the current patterns.

        Args:
            gene_name (str): The name of the gene whose GMM will be compared to others.

        Returns:
            pd.DataFrame: A DataFrame containing the sorted distances between the specified gene's GMM and all genes in the patterns.
        """
        if not self.patterns:
            raise ValueError("Gene GMM patterns are missing. Run fit_pattern() first.")
        if gene_name not in self.patterns:
            raise KeyError(f"Gene {gene_name!r} is not in fitted patterns.")
        gene_gmm = self.patterns[gene_name]
        return compare_gmm_distance(gene_gmm, self.patterns)

    def get_genes_csr_array(
        self,
        min_cells: int,
        min_genes: int = 1,
        normalize: bool = True,
        exclude_highly_expressed: bool = False,
        log1p: bool = False,
        vmax: float = 100.0,
        gene_list: Optional[List[str]] = None,
    ) -> None:
        """
        Generates a dictionary of compressed sparse row (CSR) matrices for gene expression data.
        This method processes the AnnData object (`self.adata`) to extract gene expression arrays
        for each gene, optionally normalizing, excluding highly expressed genes, and applying log1p
        transformation. The resulting matrices are stored in `self.csr_dict` with gene names as keys.

        Args:
            min_cells : int
                Minimum number of cells a gene must be expressed in to be included.
            min_genes : int, optional
                Minimum number of genes a cell must express to be included (default: 1).
            normalize : bool, optional
                Whether to normalize the data before processing (default: True).
            exclude_highly_expressed : bool, optional
                Whether to exclude highly expressed genes (default: False).
            log1p : bool, optional
                Whether to apply log1p transformation to the data (default: False).
            vmax : float, optional
                Percentile value to cap gene expression values (default: 100).
            gene_list : list, optional
                List of gene names to process. If None, all genes in `self.adata` are used (default: None).

        Returns:
            None
        """

        if self.adata is None:
            raise ValueError("Please load ST data first.")
        if gene_list is not None:
            requested_genes = _normalize_gene_list(gene_list)
        else:
            requested_genes = None

        error_gene_list = []
        self.preprocess(
            normalize,
            exclude_highly_expressed,
            log1p,
            min_cells,
            min_genes,
            n_top_genes=0,
        )
        var_names_set = set(self.adata.var.index)
        if requested_genes is not None:
            arr_list = []
            for gene in requested_genes:
                if gene in var_names_set:
                    arr_list.append(gene)
                else:
                    logger.warning(
                        "Gene [%s] is not in filtered adata.var_names, skip.", gene
                    )
        else:
            arr_list = list(self.adata.var.index)
        for gene in tqdm(arr_list, desc="Parsing distance array..."):
            gene_adata = self.adata[:, gene]
            # Sometimes more than 1 genes has same name.
            if gene_adata.var.shape[0] != 1:
                if gene not in error_gene_list:
                    error_gene_list.append(gene)
                    logger.warning(
                        "Gene [%s] has more than one index, skip.", gene
                    )
                continue
            row_indices = np.array(gene_adata.obs["x"].values).flatten()
            column_indices = np.array(gene_adata.obs["y"].values).flatten()
            try:
                data = np.array(gene_adata.X.todense()).flatten()
            except AttributeError:
                data = np.array(gene_adata.X).flatten()
            try:
                if vmax < 100.0:
                    cap = np.percentile(data, vmax)
                    if cap > 0:
                        if np.issubdtype(data.dtype, np.floating):
                            data[data > cap] = cap
                        else:
                            data = np.minimum(data, cap)
                gene_csr = csr_matrix((data, (row_indices, column_indices)))
                self.csr_dict[gene] = gene_csr
            except Exception:
                logger.error(
                    "Error when parsing gene %s.", gene, exc_info=True
                )

    def spatial_high_variable_genes(self, vmax: float = 100.0, thread: int = 1) -> None:
        """
        Identifies spatially high variable genes by comparing each gene's spatial expression pattern
        to a global expression matrix using optimal transport (OT) distance.
        This method processes the spatial transcriptomics data to create a global sparse matrix,
        then computes the OT distance between the global matrix and each gene-specific matrix.
        The results are stored in a DataFrame with gene names, distances, and z-scores of the
        log-transformed distances. Optionally, multiprocessing can be used to speed up computation.

        Args:
            vmax: float, optional
                The upper percentile threshold for capping expression values in the global matrix (default is 100).
            thread: int, optional
                The number of threads to use for multiprocessing. If thread <= 1, computation is done serially (default is 1).

        Returns:
            None

        Notes:
            - Requires `self.csr_dict` to be populated; otherwise, it will be generated.
            - Uses tqdm for progress display and multiprocessing for parallel computation if `thread > 1`.
            - Handles exceptions during OT distance calculation and prints the gene key and error.
            - The results are stored in the `self.global_distance` attribute as a pandas DataFrame with columns: "Gene": Gene names. | "Distance": OT distance to the global matrix. | "z-score": Z-score of the log-transformed distances.
        """
        if self.adata is None:
            raise ValueError("Please load ST data first.")
        if len(self.csr_dict) == 0:
            self.get_genes_csr_array(min_cells=50, vmax=vmax, normalize=True)
        # Process data and create global sparse matrix
        data = np.array(self.adata.X.sum(axis=1)).flatten()
        if vmax < 100.0:
            cap = np.percentile(data, vmax)
            if np.issubdtype(data.dtype, np.floating):
                data[data > cap] = cap
            else:
                data = np.minimum(data, cap)
        row_indices = np.array(self.adata.obs["x"].values).flatten()
        column_indices = np.array(self.adata.obs["y"].values).flatten()
        global_matrix = csr_matrix((data, (row_indices, column_indices)))
        # Compare ot distance
        if isinstance(thread, bool) or (not isinstance(thread, int)) or (thread <= 1):
            distance_dict = {}
            for key in tqdm(
                list(self.csr_dict.keys()), desc="Computing ot distances..."
            ):
                try:
                    distance_dict[key] = calculate_ot_distance(
                        global_matrix, self.csr_dict[key]
                    )
                except Exception:
                    logger.error(
                        "Failed to compute OT distance for gene %s.",
                        key,
                        exc_info=True,
                    )
        else:
            logger.info("Using multiprocessing, thread is %s.", thread)
            with multiprocessing.Pool(
                processes=thread,
                initializer=_init_ot_worker,
                initargs=(global_matrix,),
            ) as pool:
                results = pool.map(_ot_distance_worker, list(self.csr_dict.items()))
            distance_dict = {key: dist for key, dist in results if dist is not None}

        if not distance_dict:
            self.global_distance = pd.DataFrame(
                columns=["Gene", "Distance", "z-score"]
            )
            return

        self.global_distance = pd.DataFrame(
            list(distance_dict.items()), columns=["Gene", "Distance"]
        ).sort_values(by="Distance", ascending=False)
        self.global_distance["z-score"] = zscore(
            np.log1p(self.global_distance["Distance"])
        )

    def _mpl_worker(
        self,
        global_matrix: csr_matrix,
        key: str,
        csr_dict: Dict[str, csr_matrix],
    ) -> Tuple[str, float]:
        res = calculate_ot_distance(global_matrix, csr_dict[key])
        return key, res

    def fit_pattern(
        self,
        n_top_genes: int = -1,
        n_comp: int = 20,
        normalize: bool = False,
        exclude_highly_expressed: bool = False,
        log1p: bool = False,
        min_cells: int = 20,
        gene_list: Optional[List[str]] = None,
        remove_low_exp_spots: bool = False,
    ) -> None:
        """
        Fits gene expression patterns using Gaussian Mixture Models (GMMs) on selected genes.
        This method preprocesses the data and fits GMMs to the expression profiles of specified genes,
        allowing for the identification of spatial patterns in gene expression.

        Args:
            n_top_genes : int, optional (default: -1)
                Number of top highly variable genes to use. If -1, use all genes.
            n_comp : int, optional (default: 20)
                Number of GMM components to fit for each gene.
            normalize : bool, optional (default: False)
                Whether to normalize the data before fitting.
            exclude_highly_expressed : bool, optional (default: False)
                Whether to exclude highly expressed genes during preprocessing.
            log1p : bool, optional (default: False)
                Whether to apply log1p transformation to the data.
            min_cells : int, optional (default: 20)
                Minimum number of cells a gene must be expressed in to be included.
            gene_list : list, optional (default: None)
                List of gene names to fit patterns for. If None, uses top genes or all genes.
            remove_low_exp_spots : bool, optional (default: False)
                Whether to remove spots with low expression before fitting.

        Notes:
            The fitted patterns are stored in the `self.patterns` attribute.
        """
        if self.adata is None:
            raise ValueError("Please load ST data first.")
        requested_genes = None
        if gene_list is not None:
            requested_genes = _normalize_gene_list(gene_list)
            if not requested_genes:
                raise ValueError("gene_list must contain at least one gene.")

        hvg_top_genes = 0 if requested_genes is not None else n_top_genes
        self.preprocess(
            normalize=normalize,
            exclude_highly_expressed=exclude_highly_expressed,
            log1p=log1p,
            min_cells=min_cells,
            min_genes=1,
            n_top_genes=hvg_top_genes,
        )
        if requested_genes is not None:
            var_names_set = set(self.adata.var.index)
            gene_to_fit = []
            for gene in requested_genes:
                if gene in var_names_set:
                    gene_to_fit.append(gene)
                else:
                    logger.warning(
                        "Gene [%s] is not in filtered adata.var_names, skip.", gene
                    )
            if not gene_to_fit:
                raise ValueError("None of the provided genes exist in adata.var_names.")
        else:
            if n_top_genes > 0:
                gene_to_fit = self._highly_variable_genes
            else:
                gene_to_fit = list(self.adata.var.index)
        try:
            self.patterns = fit_gmms(
                self.adata,
                gene_to_fit,
                n_comp=n_comp,
                remove_low_exp_spots=remove_low_exp_spots,
            )
        except Exception:
            logger.error("Failed to fit patterns.", exc_info=True)

    def preprocess(
        self,
        normalize: bool,
        exclude_highly_expressed: bool,
        log1p: bool,
        min_cells: int,
        min_genes: int,
        n_top_genes: int = 2000,
    ) -> None:
        # Invalidate first: preprocessing can mutate data before raising an error.
        self._invalidate_data_results()
        sc.pp.filter_genes(self.adata, min_cells=min_cells)
        sc.pp.filter_cells(self.adata, min_genes=min_genes)
        self._scope = (
            (0, max(self.adata.obs["y"].max(), self.adata.obs["x"].max()))
            if self.adata.n_obs > 0
            else None
        )
        if n_top_genes is not None and n_top_genes > 0:
            sc.pp.highly_variable_genes(
                self.adata, flavor="seurat_v3", n_top_genes=n_top_genes
            )
            self._highly_variable_genes = list(
                self.adata.var[self.adata.var["highly_variable"]].index
            )
        if normalize:
            sc.pp.normalize_total(
                self.adata, exclude_highly_expressed=exclude_highly_expressed
            )
        if log1p:
            sc.pp.log1p(self.adata)

    def build_distance_array(self, method: str = "gmm", gene_list: Optional[List[str]] = None) -> None:
        """
        Build a distance array for genes based on the specified method.

        This function supports four distance calculation methods: "gmm" (Gaussian Mixture Model),
        "mse" (Mean Squared Error), "cs" (Cosine Similarity), and "ot" (Optimal Transport).
        If no gene list is provided, all genes are used.

        Args:
            method (str): The distance calculation method to use. Default is "gmm".
            gene_list (list): A list of specific genes to use. If not provided, all genes are used.

        Returns:
            No direct return value, but updates the `self.genes_distance_array` attribute with the calculated distances.
        """
        return build_distance_array_for_spfinder(self, method=method, gene_list=gene_list)

    def enrich_patterns(self, *, organism, labels=None, background=None, **kwargs):
        """Enrich each pattern via g:Profiler, retaining pattern and hit identity.

        ``organism`` is explicit (e.g. hsapiens, mmusculus, drerio).
        The default background is adata.var_names; pass the genes eligible for
        selection when that universe is narrower. Other options are forwarded to
        KEGGFinder.enrich_gene_set(). Returns a DataFrame accepted by
        sp.plot.plot_pathways(); get_pattern_array() is not required.
        """
        from STMiner.services.pathways import enrich_patterns

        return enrich_patterns(
            self, organism=organism, labels=labels, background=background, **kwargs
        )

    def score_pathways(self, enrichment, **kwargs):
        """Return (spot_scores, terms) for the mean expression of pathway hits.

        Options include labels, sources, term_ids, top_n (2), min_genes (2),
        p_value_cutoff (0.05), layer, gene_map, and pattern_map. This is a
        descriptive expression summary, not a calibrated pathway activity score.
        No normalization or mutation of adata is performed.
        """
        from STMiner.services.pathways import score_pathways

        return score_pathways(self, enrichment, **kwargs)

    def get_pattern_array(self, vote_rate: float = 0.0, mode: str = "vote") -> None:
        if mode == "test":
            raise NotImplementedError("mode='test' is not yet implemented; use mode='vote'.")
        if mode != "vote":
            raise ValueError("mode should be vote or test")
        if self.genes_labels is None or self.genes_labels.empty:
            raise ValueError("Gene clusters are missing. Run cluster_gene() first.")
        self._invalidate_pattern_arrays()
        matrices = {}
        binary_matrices = {}
        label_list = set(self.genes_labels["labels"])
        for label in label_list:
            gene_list = list(
                self.genes_labels[self.genes_labels["labels"] == label]["gene_id"]
            )
            binary_arr, total_count = self._genes_to_pattern(gene_list, vote_rate)
            matrices[label] = total_count
            binary_matrices[label] = binary_arr
        # Publish only a complete pair of representations.
        self.patterns_matrix_dict = matrices
        self.patterns_binary_matrix_dict = binary_matrices

    @staticmethod
    def _accumulate_gene_pattern(
        rows: np.ndarray,
        vals: np.ndarray,
        flat_idx: np.ndarray,
        has_duplicate_coords: bool,
        exp_flat: Optional[np.ndarray],
        total_count_flat: np.ndarray,
        vote_count_flat: np.ndarray,
    ) -> None:
        nz = vals != 0
        if not nz.any():
            return
        pos = flat_idx[rows[nz]]
        v = vals[nz]
        if has_duplicate_coords:
            np.add.at(exp_flat, pos, v)
            touched = np.unique(pos)
            v = exp_flat[touched]
            exp_flat[touched] = 0
            nz_after = v != 0
            if not nz_after.any():
                return
            pos = touched[nz_after]
            v = v[nz_after]
        total_sum = int(v.sum(dtype=np.int64))
        vote_count_flat[pos] += 1
        if total_sum != 0:
            total_count_flat[pos] += v * (100.0 / total_sum)

    def _genes_to_pattern(self, gene_list: List[str], vote_rate: float) -> Tuple[np.ndarray, np.ndarray]:
        if not gene_list:
            raise ValueError("gene_list must contain at least one valid gene.")
        if self.adata is None or self.adata.n_obs == 0:
            raise ValueError("A non-empty AnnData must be loaded first.")

        var_names = self.adata.var_names
        if var_names.is_unique:
            col_indices = var_names.get_indexer(gene_list)
            missing = [gene for gene, idx in zip(gene_list, col_indices) if idx < 0]
        else:
            first_index: Dict[str, int] = {}
            for idx, name in enumerate(var_names):
                if name not in first_index:
                    first_index[name] = idx
            missing = [gene for gene in gene_list if gene not in first_index]
            col_indices = np.array(
                [first_index[gene] for gene in gene_list if gene in first_index],
                dtype=np.intp,
            )
        if missing:
            raise ValueError(
                f"Genes not found in adata.var_names: {missing[:5]}."
            )

        x = np.asarray(self.adata.obs["x"], dtype=np.intp)
        y = np.asarray(self.adata.obs["y"], dtype=np.intp)
        nx = int(x.max()) + 1
        ny = int(y.max()) + 1
        exp_shape = (nx, ny)
        flat_idx = x * ny + y

        total_count_flat = np.zeros(nx * ny, dtype=np.float64)
        vote_count_flat = np.zeros(nx * ny, dtype=np.int32)

        # Detect whether multiple spots share the same (x, y) grid cell
        vote_count_flat[flat_idx] = 1
        has_duplicate_coords = int(vote_count_flat.sum()) < len(flat_idx)
        vote_count_flat[flat_idx] = 0

        exp_flat = (
            np.zeros(nx * ny, dtype=np.int16) if has_duplicate_coords else None
        )

        matrix = self.adata.X
        if issparse(matrix):
            chunk_size = 512
            pbar = tqdm(
                total=len(col_indices), desc="Accumulating gene expression..."
            )
            try:
                for start_col in range(0, len(col_indices), chunk_size):
                    chunk_cols = col_indices[start_col : start_col + chunk_size]
                    sub_csc = matrix[:, chunk_cols].tocsc()
                    sub_csc.sum_duplicates()
                    indptr = sub_csc.indptr
                    indices = sub_csc.indices
                    data = sub_csc.data
                    for j in range(len(chunk_cols)):
                        s, e = indptr[j], indptr[j + 1]
                        if s < e:
                            rows = indices[s:e]
                            vals = data[s:e].astype(np.int16, copy=False)
                            self._accumulate_gene_pattern(
                                rows,
                                vals,
                                flat_idx,
                                has_duplicate_coords,
                                exp_flat,
                                total_count_flat,
                                vote_count_flat,
                            )
                        pbar.update(1)
            finally:
                pbar.close()
        else:
            dense_x = np.asarray(matrix)
            for col_idx in tqdm(col_indices, desc="Accumulating gene expression..."):
                col = dense_x[:, col_idx].astype(np.int16, copy=False)
                rows = np.nonzero(col)[0]
                if rows.size:
                    self._accumulate_gene_pattern(
                        rows,
                        col[rows],
                        flat_idx,
                        has_duplicate_coords,
                        exp_flat,
                        total_count_flat,
                        vote_count_flat,
                    )

        total_count = total_count_flat.reshape(exp_shape)
        vote_count = vote_count_flat.reshape(exp_shape)
        vote_mask = (vote_count > 0) & ((vote_count / len(gene_list)) >= vote_rate)
        total_count *= vote_mask

        binary_arr = np.where(total_count != 0, 1, total_count)
        return binary_arr, total_count

    def get_custom_pattern(
        self,
        gene_list: List[str],
        n_components: int = 20,
        vote_rate: float = 0.0,
        mode: str = "vote",
    ) -> None:
        """
        Generates a custom pattern model based on a list of genes using either a voting mechanism or a test mode.

        Args:
            gene_list (list): List of gene identifiers to be used for pattern extraction.
            n_components (int, optional): Number of components for the Gaussian Mixture Model (GMM). Defaults to 20.
            vote_rate (float, optional): Threshold for voting mechanism in pattern extraction. Defaults to 0.
            mode (str, optional): Mode of operation, either "vote" for GMM-based pattern extraction or "test" for statistical testing. Defaults to "vote".

        Raises:
            ValueError: If the mode is not "vote" or "test".

        Notes:
            - In "vote" mode, fits a Gaussian Mixture Model to the gene pattern data.
            - In "test" mode, statistical testing is intended but not yet implemented.
        """
        if mode == "vote":
            _, total_count = self._genes_to_pattern(gene_list, vote_rate)
            points = array_to_list(np.round(total_count).astype(np.int32))
            if points.shape[0] == 0 or len(np.unique(points, axis=0)) < n_components:
                raise ValueError(
                    f"Not enough unique expressed coordinates to fit a GMM with n_components={n_components}."
                )
            _gmm = mixture.GaussianMixture(n_components=n_components, reg_covar=1e-3)
            _gmm.fit(points)
            self.custom_pattern = _gmm
        elif mode == "test":
            raise NotImplementedError("mode='test' is not yet implemented; use mode='vote'.")
        else:
            raise ValueError("mode should be vote or test")

    def cluster_gene(
        self,
        n_clusters: int,
        mds_components: int = 20,
        use_highly_variable_gene: bool = False,
        n_top_genes: int = 500,
    ) -> None:
        return cluster_gene_for_spfinder(
            self,
            n_clusters=n_clusters,
            mds_components=mds_components,
            use_highly_variable_gene=use_highly_variable_gene,
            n_top_genes=n_top_genes,
        )

    def plot_gmm(self, gene_name: str, cmap: Optional[str] = None) -> None:
        """
        Plots the Gaussian Mixture Model (GMM) for a specified gene.

        Args:
            gene_name (str): The name of the gene whose GMM is to be plotted.
            cmap (str or matplotlib.colors.Colormap, optional): Colormap to use for plotting. Defaults to None.

        Returns:
            None
        """

        if not self.patterns:
            raise ValueError("Gene GMM patterns are missing. Run fit_pattern() first.")
        if gene_name not in self.patterns:
            raise KeyError(f"Gene {gene_name!r} is not in fitted patterns.")
        gmm = self.patterns[gene_name]
        view_gmm(gmm, scope=self._scope, cmap=cmap)

    def get_all_labels(self, n_comp: Optional[int] = None) -> None:
        if not self.patterns_binary_matrix_dict:
            raise ValueError(
                "Pattern matrices are missing. Run get_pattern_array() first."
            )
        if not self.patterns:
            raise ValueError(
                "Gene GMM patterns are missing. Run fit_pattern() first."
            )
        if n_comp is None:
            sample_gmm = next(iter(self.patterns.values()))
            n_comp = int(sample_gmm.weights_.size)
        df_list = []
        for label, binary_matrix in self.patterns_binary_matrix_dict.items():
            gmm = get_gmm(binary_matrix, n_comp=n_comp)
            df = compare_gmm_distance(gmm, self.patterns)
            df.rename(columns={0: label}, inplace=True)
            df_list.append(df)
        total = pd.concat(df_list, axis=1)
        all_labels = pd.DataFrame(
            {"label": total.idxmin(axis=1), "value": total.min(axis=1)}
        )
        self.all_labels = all_labels

    def get_pattern_of_given_genes(self, gene_list: List[str], n_comp: int = 20) -> None:
        """
        Extract a combined spatial expression pattern for a user-provided gene list.

        Args:
            gene_list (list): Gene names to extract patterns for.
            n_comp (int, optional): Number of GMM components used to fit the combined gene pattern.
                Defaults to 20.

        Returns:
            None

        Notes:
            - Genes not present in `self.adata.var.index` are ignored when at least one valid gene remains.
            - A ValueError is raised when the input is empty or none of the provided genes exist.
            - The extracted patterns are stored by `get_custom_pattern`.
        """
        if self.adata is None:
            raise ValueError("Please load ST data first.")

        genes_seq = _normalize_gene_list(gene_list)
        if not genes_seq:
            raise ValueError("gene_list must contain at least one gene.")

        # Keep only genes that exist in the loaded AnnData object.
        var_index = set(self.adata.var.index)
        _genes = [gene for gene in genes_seq if gene in var_index]
        if not _genes:
            raise ValueError("None of the provided genes exist in adata.var_names.")

        # Build GMM-based spatial patterns for the filtered gene set.
        self.get_custom_pattern(gene_list=_genes, n_components=n_comp, vote_rate=0)

    
    def gui(self) -> None:
        """Launch a Gradio interface for the main SPFinder workflow."""
        from STMiner.gui import launch_spfinder_gui

        return launch_spfinder_gui(self)
