#### subset data for usage as metadata in subsequent feature plots ####

#### libraries
# general
import argparse
import re

DEFAULT_FALLBACK_FEATURES = 10
ALL_FEATURES = "ALL"


def parse_feature_list(raw):
    """Parse a feature request from CLI/config input.

    oxo-flow renders list-valued config keys as space-separated argv values
    (e.g. ``["CD3D", "MS4A1"]`` -> ``CD3D MS4A1``), while users may also pass a
    comma-separated string.  Accept both forms and return ordered, de-duplicated
    names so column selection is deterministic (no hash-randomized set order).
    """
    if raw is None:
        return []
    if isinstance(raw, (list, tuple)):
        out = []
        for item in raw:
            for name in parse_feature_list(item):
                if name not in out:
                    out.append(name)
        return out
    tokens = [t.strip() for t in re.split(r"[,\s]+", str(raw)) if t.strip()]
    out = []
    seen = set()
    for token in tokens:
        if token not in seen:
            seen.add(token)
            out.append(token)
    return out


def select_feature_columns(columns, requested):
    """Return the ordered data columns to subset.

    Empty request preserves the upstream default (first 10 data columns).
    ``ALL`` selects every column.  Explicitly requested names must all exist:
    silently falling back to unrelated columns would make feature plots
    scientifically wrong.
    """
    columns = list(columns)
    requested = parse_feature_list(requested)
    if not requested:
        return columns[:DEFAULT_FALLBACK_FEATURES]
    if ALL_FEATURES in requested:
        if len(requested) != 1:
            raise ValueError(
                "'%s' cannot be combined with other requested features: %s"
                % (ALL_FEATURES, ", ".join(requested))
            )
        return columns
    available = set(columns)
    missing = [name for name in requested if name not in available]
    if missing:
        raise ValueError(
            "requested feature(s) not found in data: %s"
            % ", ".join(missing)
        )
    return requested


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--data", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--samples-by-features", required=True)
    parser.add_argument("--features", default="")
    args = parser.parse_args(argv)

    # Imported after argument parsing so the pure selection helpers above are
    # importable/testable without pandas (CI and lightweight tooling).
    import pandas as pd

    data_path = args.data
    metadata_features_path = args.out

    samples_by_features = int(args.samples_by_features)
    requested = parse_feature_list(args.features)

    ### load data

    # check data orientation to fit: samples/observations x features
    if samples_by_features == 1:
        data = pd.read_csv(data_path, index_col=0)
    else:
        data = pd.read_csv(data_path, index_col=0).T

    ### check if "ALL" features should be plotted and overlap with columns & subset data
    try:
        selected = select_feature_columns(data.columns, requested)
    except ValueError as exc:
        raise SystemExit("subset_data.py: %s" % exc)
    if not requested:
        print(
            "features_to_plot is empty; using the first %d data columns instead"
            % DEFAULT_FALLBACK_FEATURES
        )

    # subset data
    data = data.loc[:, selected]

    # save data
    data.to_csv(metadata_features_path)


if __name__ == "__main__":
    main()
