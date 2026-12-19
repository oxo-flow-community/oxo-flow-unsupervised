#### load all the internal indices of all clusterings and metadata and apply the MCDM/A method TOPSIS to rank them ####

#### libraries
import argparse
import os

#### configurations

# Canonical internal indices and their TOPSIS optimization types:
# 1 = benefit (maximize), -1 = cost (minimize). The first three cluster
# indices are maximized; C_index, Davies_Bouldin and BIC are minimized.
# Upstream hard-codes [1, 1, 1, -1, -1, -1] for this exact column order;
# mapping by column name keeps weights/types aligned when inputs are
# reordered and fails closed if the expected column set changes.
INDEX_TYPES = {
    "Silhouette": 1,
    "Calinski_Harabasz": 1,
    "Dunn": 1,
    "C_index": -1,
    "Davies_Bouldin": -1,
    "BIC": -1,
}
EXPECTED_ORDER = list(INDEX_TYPES)


def validate_and_align_columns(columns):
    """Validate internal-index columns and return them in canonical order.

    Fails closed when any expected column is missing, an unknown column is
    present, or a column appears more than once.
    """
    columns = list(columns)
    seen = set()
    duplicates = []
    for col in columns:
        if col in seen and col not in duplicates:
            duplicates.append(col)
        seen.add(col)
    missing = [c for c in EXPECTED_ORDER if c not in seen]
    unknown = [c for c in columns if c not in INDEX_TYPES]
    if duplicates or missing or unknown:
        raise ValueError(
            "invalid internal index columns: expected exactly %s; "
            "missing=%s unknown=%s duplicates=%s"
            % (EXPECTED_ORDER, missing, unknown, duplicates)
        )
    return EXPECTED_ORDER


def topsis_types(columns):
    """Return TOPSIS benefit/cost types in canonical column order."""
    order = validate_and_align_columns(columns)
    return [INDEX_TYPES[col] for col in order]


def rank_internal_indices(indices_paths, indices_ranked_path):
    """Load per-index CSVs, validate columns, rank with TOPSIS, write CSV."""
    import numpy as np
    import pandas as pd
    from pymcdm.methods import TOPSIS

    # load the internal indices and aggregate
    idx_dfs = []
    for idx_path in indices_paths:
        idx_dfs.append(pd.read_csv(os.path.join(idx_path), index_col=0))

    indices = pd.concat(idx_dfs, axis=1)

    # remove rows with NA
    indices = indices.dropna()

    # align columns to the canonical order used by INDEX_TYPES (fails closed
    # on missing/unknown/duplicate columns)
    indices = indices.loc[:, validate_and_align_columns(indices.columns)]
    if indices.empty:
        raise ValueError("no complete rows remain after dropping rows with NA")

    # perform TOPSIS

    # give all scores equal weights as they are supposed to be complementary
    weights = np.full(indices.shape[1], 1.0 / indices.shape[1])
    # derive benefit/cost types from the validated column names
    types = np.array(topsis_types(indices.columns))
    # create object with defaults
    topsis = TOPSIS()
    # run TOPSIS
    pref = topsis(indices.to_numpy(), weights, types)

    # sort by TOPSIS results
    indices_ranked = indices.iloc[pref.argsort()[::-1]]

    # save ranked indices
    indices_ranked.to_csv(indices_ranked_path)


#### configurations

# inputs/outputs/parameters are passed as CLI arguments in this port
# (upstream: snakemake object)
def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--inputs", required=True, nargs="+")
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    rank_internal_indices(args.inputs, os.path.join(args.out))


if __name__ == "__main__":
    main()
