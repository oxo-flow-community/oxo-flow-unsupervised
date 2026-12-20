#### load knn graph from UMAP (pyNNDescent) and perform Leiden clustering on the graph ####

#### libraries
import argparse
import os
import pickle

# Leiden algorithm (loaded in main; helps unit-test graph helpers on their own)
# import umap
# import leidenalg as la
# from igraph import Graph
# from scipy.sparse import csr_matrix
# import pandas as pd


# helper function adapted from here: https://dynamo-release.readthedocs.io/en/latest/_modules/dynamo/tools/connectivity.html
def knn_to_adj(knn_indices, knn_weights):
    """Convert a knn graph's indices and connectivities to an adjacency matrix.

    Args:
        knn_indices: the matrix (n x n_neighbors) storing the indices for each node's n_neighbors nearest neighbors in
            the knn graph.
        knn_weights: the matrix (n x n_neighbors) storing the edge connectivities/similarities on the edges for each
            node's n_neighbors in the knn graph.  These MUST be similarities (higher = stronger edge), never distances.

    Returns:
        The converted adjacency matrix (n x n) of the corresponding nearest neighbor graph.
    """
    import numpy as np
    from scipy.sparse import csr_matrix

    knn_indices = np.asarray(knn_indices)
    knn_weights = np.asarray(knn_weights)
    if knn_indices.ndim != 2:
        raise ValueError("knn_indices must be 2D, got shape %r" % (knn_indices.shape,))
    if knn_weights.shape != knn_indices.shape:
        raise ValueError(
            "knn_weights shape %r does not match knn_indices shape %r"
            % (knn_weights.shape, knn_indices.shape)
        )
    n_obs, n_neighbors = knn_indices.shape
    if n_obs > 0 and n_neighbors > 0 and (knn_indices.min() < 0 or knn_indices.max() >= n_obs):
        raise ValueError("knn_indices contains out-of-range node indices")
    if not np.isfinite(knn_weights).all() or (knn_weights < 0).any():
        raise ValueError("knn_weights must be finite non-negative connectivities")

    # Row i of knn_indices lists the neighbors of node i. Use the row index
    # as the source node explicitly instead of assuming the first column is
    # the node itself (true for pinned umap-learn 0.5.6 / pynndescent 0.5.11
    # graphs, but an implicit invariant upstream relies on).
    adj = csr_matrix(
        (
            knn_weights.flatten(),
            (
                np.repeat(np.arange(n_obs), n_neighbors),
                knn_indices.flatten(),
            ),
        )
    )
    adj.eliminate_zeros()

    return adj


def load_knn_pickle(path):
    """Load the (knn_indices, knn_dists, knn_search_index) tuple written by umap_graph.py."""
    with open(path, "rb") as fh:
        knn = pickle.load(fh)
    if not isinstance(knn, (tuple, list)) or len(knn) < 2:
        raise ValueError("kNN pickle must contain (knn_indices, knn_dists, ...) ")
    return knn[0], knn[1]


def fuzzy_adjacency_from_knn(data, knn_indices, knn_dists, n_neighbors=None,
                             metric="euclidean", random_state=42):
    """Build the UMAP fuzzy-simplicial adjacency matrix from a precomputed kNN graph.

    UMAP's ``nearest_neighbors`` returns distances, not edge weights.  Passing
    distances as weights to Leiden makes farther neighbors heavier than closer
    ones.  We therefore run the same fuzzy-simplicial-set construction UMAP
    uses for ``umap_obj.graph_`` in the small-data path, with the same
    ``set_op_mix_ratio`` and ``local_connectivity`` defaults.  The result is a
    symmetric sparse matrix of connectivities in (0, 1] (0 on the diagonal).
    """
    import numpy as np
    from umap.umap_ import fuzzy_simplicial_set

    idx = np.asarray(knn_indices)
    dists = np.asarray(knn_dists, dtype=np.float32)
    if idx.ndim != 2:
        raise ValueError("knn_indices must be 2D, got shape %r" % (idx.shape,))
    if dists.shape != idx.shape:
        raise ValueError(
            "knn_dists shape %r does not match knn_indices shape %r"
            % (dists.shape, idx.shape)
        )
    n_obs, k = idx.shape
    if n_obs == 0 or k == 0:
        raise ValueError("knn graph must not be empty")
    if n_neighbors is None:
        n_neighbors = k
    if int(n_neighbors) != k:
        raise ValueError(
            "n_neighbors (%s) does not match kNN graph width (%d)"
            % (n_neighbors, k)
        )
    if idx.min() < 0 or idx.max() >= n_obs:
        raise ValueError("knn_indices contains out-of-range node indices")
    if not np.isfinite(dists).all() or (dists < 0).any():
        raise ValueError("knn_dists must be finite non-negative distances")

    x = data.to_numpy(copy=False) if hasattr(data, "to_numpy") else np.asarray(data)
    if x.shape[0] != n_obs:
        raise ValueError(
            "data rows (%d) do not match kNN graph rows (%d)"
            % (x.shape[0], n_obs)
        )

    graph, _, _ = fuzzy_simplicial_set(
        x,
        int(n_neighbors),
        np.random.RandomState(random_state),
        metric,
        knn_indices=idx,
        knn_dists=dists,
        angular=False,
        set_op_mix_ratio=1.0,
        local_connectivity=1.0,
        apply_set_operations=True,
        verbose=False,
        return_dists=None,
    )
    graph = graph.tocsr()
    if graph.shape != (n_obs, n_obs):
        raise ValueError(
            "fuzzy graph shape %r does not match (%d, %d)"
            % (graph.shape, n_obs, n_obs)
        )
    if graph.nnz and (not np.isfinite(graph.data).all() or (graph.data < 0).any()):
        raise ValueError("fuzzy graph contains invalid connectivities")
    return graph


def adjacency_to_igraph(adjacency, n_obs):
    """Convert a sparse connectivity matrix to a simple undirected igraph Graph.

    UMAP connectivities are symmetric; take the upper triangle so each
    undirected edge is represented once, drop self-loops, and sort edges
    deterministically before building the weighted graph.
    """
    import numpy as np
    from scipy.sparse import csr_matrix, triu
    from igraph import Graph

    adj = csr_matrix(adjacency)
    if adj.shape != (n_obs, n_obs):
        raise ValueError(
            "adjacency shape %r does not match (%d, %d)"
            % (adj.shape, n_obs, n_obs)
        )
    if adj.nnz and (not np.isfinite(adj.data).all() or (adj.data < 0).any()):
        raise ValueError("adjacency contains invalid edge connectivities")
    adj = adj.maximum(adj.T)
    adj.setdiag(0)
    adj.eliminate_zeros()
    upper = triu(adj, k=1).tocoo()
    if upper.nnz:
        order = np.lexsort((upper.col, upper.row))
        rows = upper.row[order].tolist()
        cols = upper.col[order].tolist()
        weights = upper.data[order].tolist()
    else:
        rows, cols, weights = [], [], []
    graph = Graph(n=n_obs, edges=list(zip(rows, cols)), directed=False)
    graph.es["weight"] = weights
    return graph


def parse_args(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", required=True)
    parser.add_argument("--graph", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--samples-by-features", required=True)
    parser.add_argument("--metric", required=True)
    parser.add_argument("--n-neighbors", required=True)
    parser.add_argument("--partition-type", required=True)
    parser.add_argument("--resolution", required=True)
    parser.add_argument("--n-iterations", required=True)
    return parser.parse_args(argv)


def main(argv=None):
    # Leiden algorithm
    import pandas as pd
    import umap
    import leidenalg as la

    args = parse_args(argv)

    data_path = os.path.join(args.data)
    graph_path = os.path.join(args.graph)
    result_path = os.path.join(args.out)

    # UMAP parameters for small data (<11 observations)
    samples_by_features = int(args.samples_by_features)
    metric = args.metric
    n_neighbors = int(args.n_neighbors)

    # Leiden algorithm parameters
    n_iterations = int(args.n_iterations)
    # Get the partition method from the leidenalg module
    partition_type = getattr(la, str(args.partition_type))
    # Get the kwargs from the config dict
    if str(args.partition_type) in [
        "RBConfigurationVertexPartition",
        "RBERVertexPartition",
        "CPMVertexPartition",
    ]:
        la_kwargs = {"resolution_parameter": float(args.resolution)}
    else:
        la_kwargs = {}

    result_dir = os.path.dirname(result_path)
    # make directory if not existing
    if not os.path.exists(result_dir):
        os.makedirs(result_dir, exist_ok=True)

    ### load data
    # check data orientation to fit: samples/observations x features
    if samples_by_features == 1:
        data = pd.read_csv(data_path, index_col=0)
    else:
        data = pd.read_csv(data_path, index_col=0).T

    # if less than 11 datapoints there is no pre-computed KNN graph
    if data.shape[0] < 11:
        # run UMAP; graph_ is the fuzzy-simplicial connectivity graph
        umap_obj = umap.umap_.UMAP(
            n_neighbors=n_neighbors,
            n_components=2,
            metric=metric,
            metric_kwds=None,
            output_metric="euclidean",
            output_metric_kwds=None,
            n_epochs=None,
            learning_rate=1.0,
            init="spectral",
            min_dist=0.1,
            spread=1.0,
            low_memory=True,
            n_jobs=-1,
            set_op_mix_ratio=1.0,
            local_connectivity=1.0,
            repulsion_strength=1.0,
            negative_sample_rate=5,
            transform_queue_size=4.0,
            a=None,
            b=None,
            random_state=42,
            angular_rp_forest=False,
            target_n_neighbors=-1,
            target_metric="categorical",
            target_metric_kwds=None,
            target_weight=0.5,
            transform_seed=42,
            transform_mode="embedding",
            force_approximation_algorithm=False,
            verbose=False,
            tqdm_kwds=None,
            unique=False,
            densmap=False,
            dens_lambda=2.0,
            dens_frac=0.3,
            dens_var_shift=0.1,
            output_dens=False,
            disconnection_distance=None,
            precomputed_knn=(None, None, None),
        ).fit(data)
        adjacency = umap_obj.graph_
    else:
        # load pre-computed KNN graph and build UMAP fuzzy connectivities
        knn_indices, knn_dists = load_knn_pickle(graph_path)
        adjacency = fuzzy_adjacency_from_knn(
            data,
            knn_indices,
            knn_dists,
            n_neighbors=n_neighbors,
            metric=metric,
            random_state=42,
        )

    # Convert the connectivity matrix to a deterministic weighted undirected graph.
    graph = adjacency_to_igraph(adjacency, data.shape[0])

    # Perform Leiden clustering
    partition = la.find_partition(
        graph=graph,
        partition_type=partition_type,
        initial_membership=None,  # default
        weights="weight",  # connectivity weights
        n_iterations=n_iterations,
        max_comm_size=0,
        seed=42,
        **la_kwargs
    )

    # save clustering as CSV
    clustering_name = os.path.splitext(os.path.basename(result_path))[0]
    pd.DataFrame({clustering_name: partition.membership}, index=data.index).to_csv(
        result_path, index=True
    )


if __name__ == "__main__":
    main()
