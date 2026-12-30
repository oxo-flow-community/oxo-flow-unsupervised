#!/usr/bin/env python3
"""Behavioral regression tests for the port's analysis-script fixes.

Stdlib-only core assertions run everywhere. Tests that need the pinned
scientific runtimes (pymcdm/numpy/pandas, Rscript packages) skip with a
clear message on local machines when those are unavailable; run with the
pinned environments to execute them (see README). CI installs the pinned
Python deps and R closure and sets OXOFLOW_STRICT_TEST_DEPS=1, which turns a
missing R dependency into a failure instead of a skip.

Run from anywhere: python3 test/test_behavioral_fixes.py
"""
import csv
import functools
import importlib.util
import math
import os
import pickle
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RSCRIPT = shutil.which("Rscript")
STRICT_TEST_DEPS = os.environ.get("OXOFLOW_STRICT_TEST_DEPS") == "1"


def load_script_module(rel, name):
    spec = importlib.util.spec_from_file_location(name, ROOT / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def have_python_modules(*names):
    import contextlib
    import io
    for name in names:
        try:
            with contextlib.redirect_stderr(io.StringIO()), contextlib.redirect_stdout(io.StringIO()):
                __import__(name)
        except Exception:
            return False
    return True


def have_r_packages(*names):
    if not RSCRIPT:
        return False
    expr = "cat(all(sapply(c(%s), requireNamespace, quietly=TRUE)))" % ", ".join(
        '"%s"' % n for n in names
    )
    proc = subprocess.run([RSCRIPT, "-e", expr], capture_output=True, text=True)
    return proc.returncode == 0 and proc.stdout.strip().endswith("TRUE")


def require_r(available, reason):
    """Gate an R-runtime test.

    Local dev without the optional R runtime keeps the honest skip with its
    explicit reason. In CI (OXOFLOW_STRICT_TEST_DEPS=1, set by ci.yml after
    installing the Ubuntu R closure plus pinned clustree/clusterCrit) a
    missing dependency fails the test instead of silently skipping it.
    """
    def decorate(fn):
        if available:
            return fn

        @functools.wraps(fn)
        def missing_runtime(self, *args, **kwargs):
            if STRICT_TEST_DEPS:
                self.fail(
                    "CI is missing a required test dependency (%s); "
                    "ci.yml must install the pinned test dependency closures"
                    % reason)
            self.skipTest(reason)

        return missing_runtime

    return decorate


def write_csv(path, header, rows):
    with open(str(path), "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        writer.writerows(rows)


def png_size(path):
    with open(str(path), "rb") as fh:
        head = fh.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        raise AssertionError("%s is not a PNG" % path)
    return struct.unpack(">II", head[16:24])


def readme_csv_example(header):
    """Return the non-comment lines of a ```csv README example by header row."""
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    for block in re.findall(r"(?ms)^```csv\s*\n(.*?)^```\s*$", readme):
        lines = [
            line for line in block.splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        ]
        parsed = list(csv.reader(lines))
        if parsed and parsed[0] == header:
            return lines, parsed
    raise AssertionError("README CSV example with header %r not found" % (header,))


def write_sklearn_metrics_stub(root):
    """Create a tiny sklearn.metrics stub for validation_external tests."""
    pkg = Path(root) / "sklearn"
    pkg.mkdir(parents=True, exist_ok=True)
    (pkg / "__init__.py").write_text("from . import metrics\n", encoding="utf-8")
    (pkg / "metrics.py").write_text(
        "def adjusted_mutual_info_score(a, b): return 0.11\n"
        "def adjusted_rand_score(a, b): return 0.22\n"
        "def fowlkes_mallows_score(a, b): return 0.33\n"
        "def homogeneity_completeness_v_measure(a, b): return (0.44, 0.55, 0.66)\n",
        encoding="utf-8",
    )


def write_plotly_stub(root):
    """Create a minimal plotly.express stub so plot_interactive can execute."""
    pkg = Path(root) / "plotly"
    pkg.mkdir(parents=True, exist_ok=True)
    (pkg / "__init__.py").write_text("from . import express\n", encoding="utf-8")
    (pkg / "express.py").write_text(
        "class FakeFig:\n"
        "    def __init__(self, data=None, **kwargs):\n"
        "        cols = kwargs.get('custom_data') or []\n"
        "        self._custom = data[list(cols)].values.tolist() if cols else []\n"
        "    def __getitem__(self, key):\n"
        "        if key == 'data':\n"
        "            return [{'customdata': self._custom}]\n"
        "        raise KeyError(key)\n"
        "    def update_traces(self, **kwargs): return self\n"
        "    def update_layout(self, **kwargs): return self\n"
        "    def to_html(self): return '<html><body>ok</body></html>'\n"
        "def scatter(data=None, **kwargs): return FakeFig(data, **kwargs)\n"
        "def scatter_3d(data=None, **kwargs): return FakeFig(data, **kwargs)\n",
        encoding="utf-8",
    )


def run_script(script, args, env=None, timeout=120):
    run_env = os.environ.copy()
    if env:
        run_env.update(env)
    return subprocess.run(
        [sys.executable, str(ROOT / "scripts" / script)] + [str(a) for a in args],
        capture_output=True, text=True, env=run_env, timeout=timeout,
    )


def check_validation_sampling_source(src):
    """Static requirements for deterministic sampling in validation_internal.R.

    Raises AssertionError naming the missing property; used on the real script
    and on mutated copies by the negative self-test.
    """
    if 'RNGkind(kind = "Mersenne-Twister"' not in src:
        raise AssertionError("RNGkind kind is not pinned to Mersenne-Twister")
    if 'sample.kind = "Rejection"' not in src:
        raise AssertionError("RNGkind sample.kind is not pinned to Rejection")
    call = "select_data_rows(data_mtx, sample_proportion)"
    if call not in src:
        raise AssertionError("select_data_rows() call is missing")
    if re.search(
        r"set\.seed\(42\)\s*\n\s*data_mtx <- data_mtx\[" + re.escape(call),
        src,
    ) is None:
        raise AssertionError(
            "set.seed(42) must immediately precede data_mtx subsampling"
        )
    if re.search(
        r'order\(\s*rownames\(data_mtx\)\s*,\s*method\s*=\s*"radix"\s*\)',
        src,
    ) is None:
        raise AssertionError('rownames are not ordered with method = "radix"')
    if re.search(r"order\(\s*rownames\(data_mtx\)\s*\)", src):
        raise AssertionError("locale-sensitive order(rownames(data_mtx)) present")
    return True


def _topsis_scores(weighted, types):
    """TOPSIS scores from a weighted matrix; best/worst are type-aware."""
    n_rows = len(weighted)
    n_cols = len(weighted[0])
    best = [
        max(weighted[i][j] for i in range(n_rows))
        if types[j] == 1
        else min(weighted[i][j] for i in range(n_rows))
        for j in range(n_cols)
    ]
    worst = [
        min(weighted[i][j] for i in range(n_rows))
        if types[j] == 1
        else max(weighted[i][j] for i in range(n_rows))
        for j in range(n_cols)
    ]
    scores = []
    for row in weighted:
        d_best = math.sqrt(sum((row[j] - best[j]) ** 2 for j in range(n_cols)))
        d_worst = math.sqrt(sum((row[j] - worst[j]) ** 2 for j in range(n_cols)))
        scores.append(d_worst / (d_best + d_worst))
    return scores


def reference_topsis_minmax(matrix, types):
    """Independent TOPSIS oracle matching pymcdm 1.1.0's default normalization.

    pymcdm.methods.TOPSIS() defaults to normalizations.minmax_normalization:
    benefit columns scale to [0, 1], cost columns invert to
    (max - x) / (max - min) (constant columns become all ones), then the
    weighted rows are scored against ideal best/worst vectors. This is the
    primary oracle for the script's ranking and preference scores.
    """
    n_rows = len(matrix)
    n_cols = len(matrix[0])
    weights = [1.0 / n_cols] * n_cols
    weighted = []
    for i in range(n_rows):
        row = []
        for j in range(n_cols):
            column = [r[j] for r in matrix]
            lo, hi = min(column), max(column)
            if hi == lo:
                norm = 1.0
            elif types[j] == 1:
                norm = (matrix[i][j] - lo) / (hi - lo)
            else:
                norm = (hi - matrix[i][j]) / (hi - lo)
            row.append(weights[j] * norm)
        weighted.append(row)
    # cost columns are already inverted, so every column is maximized
    return _topsis_scores(weighted, [1] * n_cols)


def reference_topsis_vector(matrix, types):
    """Secondary TOPSIS oracle using vector (L2) normalization.

    Kept as a normalization-independent ranking cross-check; its scores match
    pymcdm's non-default vector_normalization (cost criteria handled through
    min/max selection). pymcdm 1.1.0's TOPSIS default is min-max, so the
    primary oracle is reference_topsis_minmax.
    """
    n_rows = len(matrix)
    n_cols = len(matrix[0])
    norms = [math.sqrt(sum(row[j] ** 2 for row in matrix)) for j in range(n_cols)]
    weights = [1.0 / n_cols] * n_cols
    weighted = [
        [weights[j] * matrix[i][j] / norms[j] for j in range(n_cols)]
        for i in range(n_rows)
    ]
    return _topsis_scores(weighted, types)


class TestMcdmTopsis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = load_script_module("scripts/mcdm_topsis.py", "mcdm_topsis")

    def test_expected_order_and_types(self):
        expected = [
            "Silhouette", "Calinski_Harabasz", "Dunn",
            "C_index", "Davies_Bouldin", "BIC",
        ]
        self.assertEqual(self.mod.EXPECTED_ORDER, expected)
        self.assertEqual(
            [self.mod.INDEX_TYPES[c] for c in expected],
            [1, 1, 1, -1, -1, -1],
        )

    def test_reordered_columns_are_aligned(self):
        cols = ["BIC", "Dunn", "Silhouette", "Davies_Bouldin", "C_index", "Calinski_Harabasz"]
        self.assertEqual(self.mod.validate_and_align_columns(cols), self.mod.EXPECTED_ORDER)
        self.assertEqual(self.mod.topsis_types(cols), [1, 1, 1, -1, -1, -1])

    def test_missing_unknown_duplicate_fail_closed(self):
        base = list(self.mod.EXPECTED_ORDER)
        for bad in (
            base[:-1],
            base[:-1] + ["AIC"],
            base + ["BIC"],
        ):
            with self.assertRaises(ValueError):
                self.mod.validate_and_align_columns(bad)

    @unittest.skipUnless(
        have_python_modules("numpy", "pandas", "pymcdm"),
        "numpy/pandas/pymcdm not installed; run with pinned pymcdm env",
    )
    def test_numeric_topsis_and_reordered_inputs(self):
        names = list(self.mod.EXPECTED_ORDER)
        data = {
            "Silhouette": [0.9, 0.5, 0.1, 0.7],
            "Calinski_Harabasz": [100, 50, 10, 80],
            "Dunn": [2.0, 1.0, 0.2, 1.5],
            "C_index": [0.05, 0.2, 0.8, 0.1],
            "Davies_Bouldin": [0.3, 0.8, 2.0, 0.5],
            "BIC": [100, 200, 400, 150],
        }
        rows = ["cl1", "cl2", "cl3", "cl4"]

        def run(paths, out_path):
            subprocess.run(
                [sys.executable, str(ROOT / "scripts/mcdm_topsis.py"),
                 "--inputs"] + paths + ["--out", str(out_path)],
                check=True,
            )
            with open(str(out_path), newline="") as fh:
                reader = list(csv.reader(fh))
            return reader[0], [r[0] for r in reader[1:]], reader[1:]

        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            paths = []
            for name in names:
                p = td / (name + ".csv")
                write_csv(p, ["", name], [[r, data[name][i]] for i, r in enumerate(rows)])
                paths.append(str(p))
            header, order, values = run(paths, td / "ranked.csv")
            self.assertEqual(header[1:], names)
            matrix = [[data[n][i] for n in names] for i in range(len(rows))]
            types = [self.mod.INDEX_TYPES[n] for n in names]
            ref_scores = reference_topsis_minmax(matrix, types)
            ref_order = [rows[i] for i in sorted(range(len(rows)),
                                                 key=lambda k: -ref_scores[k])]
            vector_scores = reference_topsis_vector(matrix, types)
            vector_order = [rows[i] for i in sorted(range(len(rows)),
                                                    key=lambda k: -vector_scores[k])]
            self.assertEqual(order, ref_order)
            # secondary oracle (vector normalization) agrees on the ranking
            self.assertEqual(order, vector_order)
            self.assertEqual(order, ["cl1", "cl4", "cl2", "cl3"])

            # numeric cross-check against pinned pymcdm 1.1.0: TOPSIS() defaults
            # to min-max normalization; vector normalization is the explicit
            # secondary cross-check.
            import numpy as np
            from pymcdm import normalizations
            from pymcdm.methods import TOPSIS
            matrix_arr = np.array(matrix, dtype=float)
            weights = np.full(len(names), 1.0 / len(names))
            types_arr = np.array(types)
            pymcdm_minmax = TOPSIS()(matrix_arr, weights, types_arr)
            pymcdm_vector = TOPSIS(
                normalization_function=normalizations.vector_normalization
            )(matrix_arr, weights, types_arr)
            for got, expected in zip(pymcdm_minmax, ref_scores):
                self.assertAlmostEqual(float(got), expected, places=12)
            for got, expected in zip(pymcdm_vector, vector_scores):
                self.assertAlmostEqual(float(got), expected, places=12)
            self.assertEqual(
                [rows[i] for i in pymcdm_minmax.argsort()[::-1]], order
            )

            # mutation check: wrong benefit/cost signs change the ranking
            flipped = reference_topsis_minmax(matrix, [-t for t in types])
            flipped_order = [rows[i] for i in sorted(range(len(rows)),
                                                     key=lambda k: -flipped[k])]
            self.assertNotEqual(flipped_order, ref_order)
            # same data with reversed input file order gives byte-identical output
            header2, order2, values2 = run(list(reversed(paths)), td / "ranked2.csv")
            self.assertEqual((header2, order2, values2), (header, order, values))

    def test_expand_inputs_order_matches_expected(self):
        src = (ROOT / "main.oxoflow").read_text(encoding="utf-8")
        block = src.split('name = "aggregate_rank_internal"', 1)[1].split("[[rules]]", 1)[0]
        ordered = [
            "Silhouette", "Calinski_Harabasz", "Dunn",
            "C_index", "Davies_Bouldin", "BIC",
        ]
        positions = [block.index("internal_index_%s.csv" % n) for n in ordered]
        self.assertEqual(positions, sorted(positions))


class TestLeidenKnnToAdj(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = load_script_module("scripts/leiden_cluster.py", "leiden_cluster")

    @unittest.skipUnless(have_python_modules("numpy", "scipy"),
                         "numpy/scipy not installed")
    def test_self_first_invariant_and_robust_source_rows(self):
        import numpy as np
        from scipy.sparse import csr_matrix

        idx = np.array([[0, 1, 2], [1, 0, 2], [2, 1, 0]])
        weights = np.array([[0, 1, 2], [0, 1, 3], [0, 3, 2]], dtype=float)
        got = self.mod.knn_to_adj(idx, weights).toarray()
        expected = np.array([[0, 1, 2], [1, 0, 3], [2, 3, 0]], dtype=float)
        self.assertTrue(np.array_equal(got, expected))
        # identical to upstream expression when its self-first assumption holds
        old_rows = np.repeat(idx[:, 0], idx.shape[1])
        new_rows = np.repeat(np.arange(idx.shape[0]), idx.shape[1])
        self.assertTrue(np.array_equal(old_rows, new_rows))

        # non-self-first first column: row index is still the source node
        idx2 = np.array([[1, 2], [0, 2], [0, 1]])
        w2 = np.ones((3, 2))
        got2 = self.mod.knn_to_adj(idx2, w2).toarray()
        expected2 = np.ones((3, 3)) - np.eye(3)
        self.assertTrue(np.array_equal(got2, expected2))
        old_adj = csr_matrix(
            (w2.flatten(), (np.repeat(idx2[:, 0], 2), idx2.flatten()))
        ).toarray()
        self.assertFalse(np.array_equal(old_adj, expected2))

    def test_invalid_shapes_fail_closed(self):
        if not have_python_modules("numpy", "scipy"):
            self.skipTest("numpy/scipy not installed")
        import numpy as np
        with self.assertRaises(ValueError):
            self.mod.knn_to_adj(np.zeros(3), np.zeros(3))
        with self.assertRaises(ValueError):
            self.mod.knn_to_adj(np.zeros((2, 2), dtype=int), np.zeros((2, 3)))
        with self.assertRaises(ValueError):
            self.mod.knn_to_adj(np.array([[0, 5], [1, 0]]), np.ones((2, 2)))

    def test_static_no_first_neighbor_source(self):
        src = (ROOT / "scripts/leiden_cluster.py").read_text(encoding="utf-8")
        self.assertNotIn("knn_indices[:, 0]", src)
        self.assertIn("np.repeat(np.arange(n_obs), n_neighbors)", src)


class TestUmapGraphSmallDataBranch(unittest.TestCase):
    @unittest.skipUnless(have_python_modules("pandas"), "pandas not installed")
    def test_lt11_sentinel_and_11_observation_boundary(self):
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            stub = td / "stub"
            pkg = stub / "umap"
            pkg.mkdir(parents=True)
            (pkg / "__init__.py").write_text("", encoding="utf-8")
            (pkg / "umap_.py").write_text(
                "def nearest_neighbors(data, **kwargs):\n"
                "    return {\n"
                "        'shape': list(data.shape),\n"
                "        'n_neighbors': kwargs['n_neighbors'],\n"
                "        'metric': kwargs['metric'],\n"
                "    }\n",
                encoding="utf-8",
            )
            env = {
                "PYTHONPATH": str(stub) + os.pathsep
                + os.environ.get("PYTHONPATH", "")
            }

            def run_case(n_obs, out_name):
                data_path = td / ("data_%d.csv" % n_obs)
                write_csv(
                    data_path,
                    ["", "f1", "f2"],
                    [[str(i), "%.2f" % (i * 0.1), "%.2f" % (i * 0.2)]
                     for i in range(n_obs)],
                )
                out = td / out_name
                proc = run_script("umap_graph.py", [
                    "--data", data_path,
                    "--out", out,
                    "--samples-by-features", "1",
                    "--metric", "euclidean",
                    "--n-neighbors", "5",
                ], env=env)
                self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
                return out

            # <11 observations: explicit zero-byte sentinel, umap not called
            tiny_out = run_case(5, "tiny_graph.pickle")
            self.assertTrue(tiny_out.is_file())
            self.assertEqual(tiny_out.stat().st_size, 0)

            # 11 observations: real graph path runs and is pickle-serialized
            boundary_out = run_case(11, "boundary_graph.pickle")
            self.assertGreater(boundary_out.stat().st_size, 0)
            with open(str(boundary_out), "rb") as fh:
                payload = pickle.load(fh)
            self.assertEqual(payload, {
                "shape": [11, 2],
                "n_neighbors": 5,
                "metric": "euclidean",
            })


class TestRArgsHelpers(unittest.TestCase):
    @require_r(RSCRIPT, "Rscript not installed")
    def test_args_parsing_and_single_metadata_contract(self):
        script = r'''
source("scripts/args.R")
stopifnot(identical(get_arg(c("--a", "x"), "--a"), "x"))
stopifnot(is.null(get_arg(c("--a", "--b", "x"), "--a")))
stopifnot(is.null(get_arg(c("--a"), "--a")))
stopifnot(identical(get_arg_list(c("--m", "target", "batch", "--s", "1"), "--m"), c("target", "batch")))
stopifnot(identical(get_arg_list(c("--m", "target,batch", "--s", "1"), "--m"), c("target", "batch")))
stopifnot(identical(get_arg_list(c("--m", "--s", "1"), "--m"), character(0)))
stopifnot(identical(get_arg_list(c("--s", "1", "--m"), "--m"), character(0)))
stopifnot(identical(resolve_single_metadata_col(c("--m", "target", "--s", "1"), "--m", "plot"), "target"))
msg <- capture.output(v <- resolve_single_metadata_col(c("--m", "target", "batch", "--s", "1"), "--m", "plot"), type = "message")
stopifnot(identical(v, "target"))
stopifnot(any(grepl("first metadata_of_interest column", msg, fixed = TRUE)))
stopifnot(any(grepl("ignoring: batch", msg, fixed = TRUE)))
stopifnot(is.null(resolve_single_metadata_col(c("--m", "--s", "1"), "--m", "plot")))
cat("ARGS_HELPERS_OK\n")
'''
        proc = subprocess.run(
            [RSCRIPT, "-e", script], cwd=str(ROOT), capture_output=True, text=True
        )
        self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
        self.assertIn("ARGS_HELPERS_OK", proc.stdout)

    @require_r(RSCRIPT, "Rscript not installed")
    def test_align_rows_by_id_helper(self):
        script = r'''
source("scripts/args.R")
target <- data.frame(x = 1:3, row.names = c("a", "b", "c"))
source_df <- data.frame(g = c("C", "A", "B"), row.names = c("c", "a", "b"))
aligned <- align_rows_by_id(target, source_df, "target", "source")
stopifnot(identical(rownames(aligned), c("a", "b", "c")))
stopifnot(identical(aligned$g, c("A", "B", "C")))

expect_error <- function(expr, pattern) {
  err <- tryCatch({ force(expr); NULL }, error = function(e) conditionMessage(e))
  stopifnot(!is.null(err), grepl(pattern, err, fixed = TRUE))
}

expect_error(
  align_rows_by_id(target, source_df[c("c", "a"), , drop = FALSE], "target", "source"),
  "missing 1 ID"
)
extra <- data.frame(g = c("C", "A", "B", "D"), row.names = c("c", "a", "b", "d"))
expect_error(align_rows_by_id(target, extra, "target", "source"), "1 ID(s) not present")
dup <- matrix(1:3, nrow = 3, dimnames = list(c("c", "a", "a"), NULL))
expect_error(align_rows_by_id(target, dup, "target", "source"), "duplicated IDs")
expect_error(align_rows_by_id(target, matrix(1:3, nrow = 3), "target", "source"),
             "no usable IDs")
m2 <- matrix(1:3, nrow = 3, dimnames = list(c("a", "", "c"), NULL))
expect_error(align_rows_by_id(target, m2, "target", "source"), "no usable IDs")

# downsampled consumers may keep extra source rows but must have every target ID
sub <- align_rows_to_ids(c("c", "a"), extra, "ids", "data", allow_extra = TRUE)
stopifnot(identical(rownames(sub), c("c", "a")))
sub_df <- align_rows_by_id(target, extra, "target", "source", allow_extra = TRUE)
stopifnot(identical(rownames(sub_df), c("a", "b", "c")))
stopifnot(identical(sub_df$g, c("A", "B", "C")))
expect_error(
  align_rows_to_ids(c("a", "z"), extra, "ids", "data", allow_extra = TRUE),
  "missing 1 ID"
)
cols <- data.frame(a = 1, b = 2, c = 3, row.names = "r")
aligned_cols <- align_cols_to_ids(c("c", "a"), cols, "ids", "data", allow_extra = TRUE)
stopifnot(identical(colnames(aligned_cols), c("c", "a")))
cat("ALIGN_HELPERS_OK\n")
'''
        proc = subprocess.run(
            [RSCRIPT, "-e", script], cwd=str(ROOT), capture_output=True, text=True
        )
        self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
        self.assertIn("ALIGN_HELPERS_OK", proc.stdout)


class TestValidationSampling(unittest.TestCase):
    @require_r(RSCRIPT, "Rscript not installed")
    def test_select_data_rows_reproducible_and_order_independent(self):
        script = r'''
exprs <- parse("scripts/validation_internal.R")
env <- new.env(parent = globalenv())
for (e in exprs) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("select_data_rows"))) {
    eval(e, envir = env)
  }
}
f <- get("select_data_rows", envir = env)
m <- matrix(seq_len(20), nrow = 10, dimnames = list(as.character(0:9), NULL))
stopifnot(identical(f(m, 1), 1:10))
set.seed(42); a <- f(m, 0.25)
stopifnot(length(a) == 3)
set.seed(42); b <- f(m, 0.25)
stopifnot(identical(a, b))
m2 <- m[rev(seq_len(10)), , drop = FALSE]
set.seed(42); c <- f(m2, 0.25)
stopifnot(identical(sort(rownames(m)[a]), sort(rownames(m2)[c])))
m3 <- matrix(0, nrow = 1797, ncol = 1, dimnames = list(as.character(seq_len(1797)), NULL))
set.seed(42); d <- f(m3, 0.1)
stopifnot(length(d) == 180)
stopifnot(length(f(m, 0)) == 0)
cat("SAMPLING_HELPER_OK\n")
'''
        proc = subprocess.run(
            [RSCRIPT, "-e", script], cwd=str(ROOT), capture_output=True, text=True
        )
        self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
        self.assertIn("SAMPLING_HELPER_OK", proc.stdout)

    @require_r(RSCRIPT, "Rscript not installed")
    def test_select_data_rows_locale_independent_mixed_case(self):
        script = r'''
exprs <- parse("scripts/validation_internal.R")
env <- new.env(parent = globalenv())
for (e in exprs) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("select_data_rows"))) {
    eval(e, envir = env)
  }
}
f <- get("select_data_rows", envir = env)
mix_names <- c("a", "B", "c", "D", "e", "F", "g", "H", "i", "J")
mix <- matrix(seq_len(10), nrow = 10, dimnames = list(mix_names, NULL))
mix_rev <- mix[rev(seq_len(10)), , drop = FALSE]
set.seed(42); sel <- f(mix, 0.5)
set.seed(42); sel_rev <- f(mix_rev, 0.5)
stopifnot(length(sel) == 5, length(sel_rev) == 5)
set.seed(42); pos <- sample.int(10, 5)
expected <- mix_names[order(mix_names, method = "radix")[pos]]
stopifnot(identical(rownames(mix)[sel], expected))
stopifnot(identical(rownames(mix_rev)[sel_rev], expected))
cat("locale=", Sys.getlocale("LC_COLLATE"), "\n", sep = "")
cat("default=", paste(mix_names[order(mix_names)], collapse = ","), "\n", sep = "")
cat("radix=", paste(mix_names[order(mix_names, method = "radix")], collapse = ","), "\n", sep = "")
cat("selected=", paste(rownames(mix)[sel], collapse = ","), "\n", sep = "")
cat("selected_rev=", paste(rownames(mix_rev)[sel_rev], collapse = ","), "\n", sep = "")
'''

        def run(locale):
            env = dict(os.environ)
            env["LC_ALL"] = locale
            proc = subprocess.run(
                [RSCRIPT, "-e", script], cwd=str(ROOT),
                capture_output=True, text=True, env=env,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            values = {}
            for line in proc.stdout.splitlines():
                if "=" in line:
                    key, value = line.split("=", 1)
                    values[key.strip()] = value.strip()
            return values

        expected_radix = "B,D,F,H,J,a,c,e,g,i"
        c_res = run("C")
        self.assertEqual(c_res["radix"], expected_radix)
        # in the C locale default order is bytewise too; the alternate locale
        # below demonstrates the collation hazard when it is available.
        self.assertEqual(c_res["default"], expected_radix)
        self.assertEqual(c_res["selected"], c_res["selected_rev"])
        alt_res = None
        for locale in ("en_US.UTF-8", "en_US.utf8"):
            res = run(locale)
            self.assertEqual(res["radix"], expected_radix)
            self.assertEqual(res["selected"], res["selected_rev"])
            self.assertEqual(res["selected"], c_res["selected"])
            if res["locale"].upper().startswith("EN_US"):
                alt_res = res
                break
        if alt_res is not None:
            # en_US collation really differs from C here: default order() would
            # have selected different rows, while radix keeps the subset stable.
            self.assertNotEqual(alt_res["default"], expected_radix)
            self.assertNotEqual(alt_res["default"], c_res["default"])

    @require_r(have_r_packages("clusterCrit", "data.table"),
               "R packages clusterCrit/data.table not installed")
    def test_validation_internal_metadata_and_subsampling(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            n = 40
            write_csv(td / "pca.csv", ["", "PC_1", "PC_2"],
                      [[str(i), round(math.sin(i / 4.0), 4), round(math.cos(i / 5.0), 4)]
                       for i in range(n)])
            write_csv(td / "pca_shuffled.csv", ["", "PC_1", "PC_2"],
                      [[str(i), round(math.sin(i / 4.0), 4), round(math.cos(i / 5.0), 4)]
                       for i in reversed(range(n))])
            write_csv(td / "pca_var.csv", ["", "var"], [["1", "0.6"], ["2", "0.4"]])
            write_csv(td / "clusterings.csv", ["", "c1", "c2"],
                      [[str(i), i % 2 + 1, i % 3 + 1] for i in range(n)])
            metadata_rows = [[str(i), "A" if i % 2 else "B", "x" if i % 3 else "y"]
                             for i in range(n)]
            write_csv(td / "metadata.csv", ["", "target", "batch"], metadata_rows)
            # same ID->value mapping, reversed row order: must produce
            # byte-identical output via ID-based alignment
            write_csv(td / "metadata_reversed.csv", ["", "target", "batch"],
                      list(reversed(metadata_rows)))
            # non-complementary value change for two IDs (row order unchanged):
            # positional attachment would change the metadata_* index values
            swapped_rows = [row[:] for row in metadata_rows]
            swapped_rows[0][1], swapped_rows[3][1] = (
                swapped_rows[3][1], swapped_rows[0][1])
            write_csv(td / "metadata_swapped.csv", ["", "target", "batch"],
                      swapped_rows)
            write_csv(td / "metadata_missing.csv", ["", "target", "batch"],
                      metadata_rows[:-1])
            write_csv(td / "metadata_extra.csv", ["", "target", "batch"],
                      metadata_rows + [["999", "A", "x"]])
            write_csv(td / "clusterings_missing.csv", ["", "c1", "c2"],
                      [[str(i), i % 2 + 1, i % 3 + 1] for i in range(n - 1)])

            def run(pca_name, out_name, prop,
                    metadata_name="metadata.csv",
                    clusterings_name="clusterings.csv"):
                out = td / out_name
                subprocess.run(
                    [
                        RSCRIPT, str(ROOT / "scripts/validation_internal.R"),
                        "--metadata", str(td / metadata_name),
                        "--clusterings", str(td / clusterings_name),
                        "--pca", str(td / pca_name),
                        "--pca-var", str(td / "pca_var.csv"),
                        "--out", str(out),
                        "--internal-index", "Silhouette",
                        "--sample-proportion", str(prop),
                        "--metadata-of-interest", "target", "batch",
                    ],
                    check=True, capture_output=True, text=True,
                )
                return out.read_text(encoding="utf-8")

            def run_fail(out_name, metadata_name, clusterings_name):
                out = td / out_name
                proc = subprocess.run(
                    [
                        RSCRIPT, str(ROOT / "scripts/validation_internal.R"),
                        "--metadata", str(td / metadata_name),
                        "--clusterings", str(td / clusterings_name),
                        "--pca", str(td / "pca.csv"),
                        "--pca-var", str(td / "pca_var.csv"),
                        "--out", str(out),
                        "--internal-index", "Silhouette",
                        "--sample-proportion", "1",
                        "--metadata-of-interest", "target", "batch",
                    ],
                    capture_output=True, text=True,
                )
                return proc, out

            def selected_row_names(pca_name, prop):
                script = r'''
library(data.table)
pca <- data.frame(fread(Sys.getenv("AUDIT_PCA"), header = TRUE), row.names = 1)
prop <- as.numeric(Sys.getenv("AUDIT_PROP"))
exprs <- parse("scripts/validation_internal.R")
env <- new.env(parent = globalenv())
for (e in exprs) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("select_data_rows"))) {
    eval(e, envir = env)
  }
}
f <- get("select_data_rows", envir = env)
if (getRversion() >= "3.6.0") {
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
} else {
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion")
}
set.seed(42)
sel <- f(as.matrix(pca), prop)
cat(paste(rownames(pca)[sel], collapse = ","), "\n")
'''
                env = dict(os.environ)
                env["AUDIT_PCA"] = str(td / pca_name)
                env["AUDIT_PROP"] = str(prop)
                proc = subprocess.run(
                    [RSCRIPT, "-e", script], cwd=str(ROOT),
                    capture_output=True, text=True, check=True, env=env,
                )
                lines = [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]
                return lines[-1].split(",") if lines else []

            full = run("pca.csv", "full.csv", 1)
            self.assertIn("metadata_target", full)
            self.assertIn("metadata_batch", full)
            full_rev = run("pca.csv", "full_rev.csv", 1,
                           metadata_name="metadata_reversed.csv")
            self.assertEqual(full_rev, full)
            full_swapped = run("pca.csv", "full_swapped.csv", 1,
                               metadata_name="metadata_swapped.csv")
            self.assertNotEqual(full_swapped, full)
            # extra source rows are allowed: PCA may be a pre-subsampled view
            # of the full metadata/clusterings tables
            full_extra = run("pca.csv", "full_extra.csv", 1,
                             metadata_name="metadata_extra.csv")
            self.assertEqual(full_extra, full)
            half_a = run("pca.csv", "half_a.csv", 0.5)
            half_b = run("pca.csv", "half_b.csv", 0.5)
            half_shuf = run("pca_shuffled.csv", "half_shuf.csv", 0.5)
            half_rev = run("pca.csv", "half_rev.csv", 0.5,
                           metadata_name="metadata_reversed.csv")
            # deterministic repeat + row-order independence (byte-identical)
            self.assertEqual(half_a, half_b)
            self.assertEqual(half_a, half_shuf)
            self.assertEqual(half_a, half_rev)

            for label, meta_name, clust_name in (
                ("meta_missing", "metadata_missing.csv", "clusterings.csv"),
                ("clust_missing", "metadata.csv", "clusterings_missing.csv"),
            ):
                proc, out = run_fail("fail_%s.csv" % label, meta_name, clust_name)
                self.assertNotEqual(proc.returncode, 0, label)
                self.assertIn("cannot align by ID", proc.stderr + proc.stdout, label)
                self.assertFalse(out.exists(), label)

            # explicit subsample count and identity: ceiling(0.5 * 40) == 20 rows
            selected = selected_row_names("pca.csv", 0.5)
            self.assertEqual(len(selected), 20)
            self.assertEqual(len(set(selected)), 20)
            self.assertTrue(all(r in {str(i) for i in range(n)} for r in selected))
            write_csv(
                td / "pca_half_selected.csv", ["", "PC_1", "PC_2"],
                [[r, round(math.sin(int(r) / 4.0), 4),
                  round(math.cos(int(r) / 5.0), 4)] for r in selected],
            )
            # a run over exactly those 20 rows matches the 0.5 subsample output
            half_explicit = run("pca_half_selected.csv", "half_explicit.csv", 1)
            self.assertEqual(half_explicit, half_a)
            self.assertNotEqual(half_a, full)


class TestClustreeRuntime(unittest.TestCase):
    @require_r(
        have_r_packages("clustree", "patchwork", "data.table"),
        "R packages clustree/patchwork/data.table not installed",
    )
    def test_metadata_multi_column_and_string_aggregations(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            n = 60
            write_csv(td / "clusterings.csv", ["", "c1", "c2", "c3"],
                      [[str(i), i % 2 + 1, i % 3 + 1, i % 4 + 1] for i in range(n)])
            write_csv(td / "metadata.csv", ["", "target", "batch", "score"],
                      [[str(i), "A" if i % 3 == 0 else ("B" if i % 3 == 1 else "C"),
                        "x" if i % 2 == 0 else "y", round(math.sin(i), 3)]
                       for i in range(n)])

            def run(out, content, *extra):
                subprocess.run(
                    [
                        RSCRIPT, str(ROOT / "scripts/clustree.R"),
                        "--clusterings", str(td / "clusterings.csv"),
                        "--metadata", str(td / "metadata.csv"),
                        "--out", str(out), "--content", content,
                        "--count-filter", "0", "--prop-filter", "0.1",
                        "--layout", "tree", "--cat-label", "majority",
                        "--num-aggr", "mean",
                    ] + list(extra),
                    check=True, capture_output=True, text=True,
                )

            out_dir = td / "meta_plots"
            run(out_dir, "metadata", "--custom-metadata", "target")
            for name in ("target.png", "batch.png", "score.png"):
                self.assertTrue((out_dir / name).is_file(), name)

            run(td / "default.png", "default", "--custom-metadata", "target")
            run(td / "custom1.png", "custom", "--custom-metadata", "target")
            run(td / "custom2.png", "custom", "--custom-metadata", "target", "batch")
            run(td / "custom_empty.png", "custom", "--custom-metadata")
            w1, h1 = png_size(td / "custom1.png")
            w2, h2 = png_size(td / "custom2.png")
            self.assertEqual((w1, h1), (1200, 1800))
            self.assertEqual((w2, h2), (1200, 2100))
            self.assertTrue((td / "custom_empty.png").is_file())

    @require_r(
        have_r_packages("clustree", "patchwork", "data.table"),
        "R packages clustree/patchwork/data.table not installed",
    )
    def test_metadata_alignment_by_id_and_fail_closed(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            n = 60
            ids = [str(i) for i in range(n)]
            write_csv(td / "clusterings.csv", ["", "c1", "c2", "c3"],
                      [[obs, i % 2 + 1, i % 3 + 1, i % 4 + 1]
                       for i, obs in enumerate(ids)])
            mapping = {obs: ("A" if i % 3 == 0 else ("B" if i % 3 == 1 else "C"))
                       for i, obs in enumerate(ids)}
            aligned_rows = [[obs, mapping[obs]] for obs in ids]
            reversed_rows = list(reversed(aligned_rows))
            swapped_rows = [row[:] for row in aligned_rows]
            swapped_rows[0][1], swapped_rows[1][1] = (
                swapped_rows[1][1], swapped_rows[0][1])
            for name, rows in (
                ("aligned", aligned_rows),
                ("reversed", reversed_rows),
                ("swapped", swapped_rows),
                ("missing", aligned_rows[:-1]),
                ("extra", aligned_rows + [["999", "A"]]),
            ):
                write_csv(td / ("meta_%s.csv" % name), ["", "target"], rows)

            def run(meta_name, out_name, check=True):
                out = td / out_name
                proc = subprocess.run(
                    [
                        RSCRIPT, str(ROOT / "scripts/clustree.R"),
                        "--clusterings", str(td / "clusterings.csv"),
                        "--metadata", str(td / ("meta_%s.csv" % meta_name)),
                        "--out", str(out), "--content", "custom",
                        "--count-filter", "0", "--prop-filter", "0.1",
                        "--layout", "tree", "--cat-label", "majority",
                        "--num-aggr", "mean",
                        "--custom-metadata", "target",
                    ],
                    check=check, capture_output=True, text=True,
                )
                return proc, out

            _, out_aligned = run("aligned", "custom_aligned.png")
            _, out_reversed = run("reversed", "custom_reversed.png")
            _, out_swapped = run("swapped", "custom_swapped.png")
            aligned_png = out_aligned.read_bytes()
            self.assertEqual(out_reversed.read_bytes(), aligned_png)
            self.assertNotEqual(out_swapped.read_bytes(), aligned_png)

            for name in ("missing", "extra"):
                proc, out = run(name, "fail_%s.png" % name, check=False)
                self.assertNotEqual(proc.returncode, 0, name)
                self.assertIn("cannot align by ID", proc.stderr + proc.stdout, name)
                self.assertFalse(out.exists(), name)


class TestPlot2DRuntime(unittest.TestCase):
    @require_r(
        have_r_packages("ggplot2", "patchwork", "data.table"),
        "R packages ggplot2/patchwork/data.table not installed",
    )
    def test_all_metadata_columns_plotted(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            n = 12
            write_csv(td / "data.csv", ["", "PC_1", "PC_2"],
                      [[str(i), round(math.sin(i), 3), round(math.cos(i), 3)]
                       for i in range(n)])
            write_csv(td / "axes.csv", ["", "label"], [["1", "PC1"], ["2", "PC2"]])
            write_csv(td / "meta_single.csv", ["", "target"],
                      [[str(i), "A" if i % 2 else "B"] for i in range(n)])
            write_csv(td / "meta_multi.csv", ["", "target", "batch"],
                      [[str(i), "A" if i % 2 else "B", "x" if i % 3 else "y"]
                       for i in range(n)])

            def run(meta, out):
                subprocess.run(
                    [
                        RSCRIPT, str(ROOT / "scripts/plot_2d.R"),
                        "--data", str(td / "data.csv"),
                        "--axes", str(td / "axes.csv"),
                        "--metadata", str(td / meta),
                        "--out", str(out),
                        "--size", "1", "--alpha", "1", "--coord-fixed", "0",
                    ],
                    check=True, capture_output=True, text=True,
                )
                return sorted(p.name for p in out.iterdir())

            single = run("meta_single.csv", td / "out_single")
            multi = run("meta_multi.csv", td / "out_multi")
            self.assertEqual(single, ["target.png"])
            self.assertEqual(multi, ["batch.png", "target.png"])

    @require_r(
        have_r_packages("ggplot2", "patchwork", "data.table"),
        "R packages ggplot2/patchwork/data.table not installed",
    )
    def test_metadata_alignment_by_id_is_order_independent_and_fails_closed(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            n = 8
            ids = ["obs_%d" % i for i in range(n)]
            write_csv(td / "data.csv", ["", "PC_1", "PC_2"],
                      [[obs, round(math.sin(i), 3), round(math.cos(i), 3)]
                       for i, obs in enumerate(ids)])
            write_csv(td / "axes.csv", ["", "label"], [["1", "PC1"], ["2", "PC2"]])
            mapping = {obs: ("A" if i % 3 == 0 else ("B" if i % 3 == 1 else "C"))
                       for i, obs in enumerate(ids)}
            aligned_rows = [[obs, mapping[obs]] for obs in ids]
            reversed_rows = list(reversed(aligned_rows))
            # swap values for two IDs while keeping row order (positional join
            # would silently attach the wrong metadata)
            swapped_rows = [row[:] for row in aligned_rows]
            swapped_rows[0][1], swapped_rows[1][1] = (
                swapped_rows[1][1], swapped_rows[0][1])
            for name, rows in (
                ("aligned", aligned_rows),
                ("reversed", reversed_rows),
                ("swapped", swapped_rows),
                ("missing", aligned_rows[:-1]),
                ("extra", aligned_rows + [["obs_extra", "A"]]),
                ("dup", aligned_rows + [aligned_rows[0]]),
            ):
                write_csv(td / ("meta_%s.csv" % name), ["", "target"], rows)

            def run(meta_name, out_name, check=True):
                out = td / out_name
                proc = subprocess.run(
                    [
                        RSCRIPT, str(ROOT / "scripts/plot_2d.R"),
                        "--data", str(td / "data.csv"),
                        "--axes", str(td / "axes.csv"),
                        "--metadata", str(td / ("meta_%s.csv" % meta_name)),
                        "--out", str(out),
                        "--size", "1", "--alpha", "1", "--coord-fixed", "0",
                    ],
                    check=check, capture_output=True, text=True,
                )
                return proc, out

            _, out_aligned = run("aligned", "out_aligned")
            _, out_reversed = run("reversed", "out_reversed")
            _, out_swapped = run("swapped", "out_swapped")
            aligned_png = (out_aligned / "target.png").read_bytes()
            reversed_png = (out_reversed / "target.png").read_bytes()
            swapped_png = (out_swapped / "target.png").read_bytes()
            self.assertEqual(reversed_png, aligned_png)
            self.assertNotEqual(swapped_png, aligned_png)

            for name, message in (
                ("missing", "cannot align by ID"),
                ("extra", "cannot align by ID"),
                ("dup", None),
            ):
                proc, out = run(name, "fail_%s" % name, check=False)
                self.assertNotEqual(proc.returncode, 0, name)
                if message is not None:
                    self.assertIn(message, proc.stderr + proc.stdout, name)
                self.assertEqual(list(out.glob("*.png")), [], name)


class TestPlotPcaRuntime(unittest.TestCase):
    @require_r(
        have_r_packages("ggplot2", "patchwork", "GGally", "ggrepel", "data.table"),
        "R packages ggplot2/patchwork/GGally/ggrepel/data.table not installed",
    )
    def test_metadata_alignment_raw_ids_and_fail_closed(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            n = 8
            ids = ["obs_%d" % i for i in range(n)]
            cols = ["PC_1", "PC_2", "PC_3"]

            def data_rows(obs_ids):
                return [
                    [obs, round(math.sin(i + 1), 3),
                     round(math.cos(i + 1), 3), round((i + 1) * 0.1, 3)]
                    for i, obs in enumerate(obs_ids)
                ]

            write_csv(td / "data.csv", [""] + cols, data_rows(ids))
            write_csv(td / "data_rawX.csv", [""] + cols,
                      data_rows(["X"] + ids[1:]))
            write_csv(td / "data_rawempty.csv", [""] + cols,
                      data_rows([""] + ids[1:]))
            write_csv(td / "var.csv", ["", "0"],
                      [["0", "0.6"], ["1", "0.3"], ["2", "0.1"]])
            write_csv(td / "axes.csv", ["", "label"],
                      [["0", "PC1 (60%)"], ["1", "PC2 (30%)"], ["2", "PC3 (10%)"]])
            write_csv(
                td / "loadings.csv",
                [""] + cols,
                [["f%02d" % j, round(math.sin(j + 1), 3),
                  round(math.cos(j + 1), 3), round((j % 5 - 2) * 0.1, 3)]
                 for j in range(12)],
            )

            mapping = {obs: ("A" if i < 4 else "B") for i, obs in enumerate(ids)}
            aligned = [[obs, mapping[obs]] for obs in ids]
            reversed_rows = list(reversed(aligned))
            swapped = [row[:] for row in aligned]
            swapped[0][1], swapped[4][1] = swapped[4][1], swapped[0][1]
            for name, rows in (
                ("aligned", aligned),
                ("reversed", reversed_rows),
                ("swapped", swapped),
                ("missing", aligned[:-1]),
                ("extra", aligned + [["obs_extra", "A"]]),
            ):
                write_csv(td / ("meta_%s.csv" % name), ["", "target"], rows)
            write_csv(td / "meta_rawX.csv", ["", "target"],
                      [["X", "A"]] + aligned[1:])
            write_csv(td / "meta_rawempty.csv", ["", "target"],
                      [["", "A"]] + aligned[1:])

            output_names = (
                "variance.png", "pairs.png", "loadings.png",
                "loadings_lollipop.png",
            )

            def run(data_name, meta_name, out_name, check=True):
                outdir = td / out_name
                outdir.mkdir()
                proc = subprocess.run(
                    [
                        RSCRIPT, str(ROOT / "scripts/plot_pca.R"),
                        "--data", str(td / data_name),
                        "--var", str(td / "var.csv"),
                        "--axes", str(td / "axes.csv"),
                        "--loadings", str(td / "loadings.csv"),
                        "--metadata", str(td / ("meta_%s.csv" % meta_name)),
                        "--out-variance", str(outdir / "variance.png"),
                        "--out-pairs", str(outdir / "pairs.png"),
                        "--out-loadings", str(outdir / "loadings.png"),
                        "--out-lollipop", str(outdir / "loadings_lollipop.png"),
                        "--metadata-of-interest", "target",
                        "--size", "10", "--alpha", "2",
                    ],
                    capture_output=True, text=True,
                )
                if check and proc.returncode != 0:
                    self.fail(
                        "plot_pca.R failed (exit %d)\nSTDOUT:\n%s\nSTDERR:\n%s"
                        % (proc.returncode, proc.stdout, proc.stderr)
                    )
                return proc, outdir

            _, out_aligned = run("data.csv", "aligned", "out_aligned")
            _, out_reversed = run("data.csv", "reversed", "out_reversed")
            _, out_swapped = run("data.csv", "swapped", "out_swapped")
            for name in output_names:
                self.assertTrue((out_aligned / name).is_file(), name)
                width, height = png_size(out_aligned / name)
                self.assertGreater(width, 0, name)
                self.assertGreater(height, 0, name)
            aligned_pairs = (out_aligned / "pairs.png").read_bytes()
            self.assertEqual(
                (out_reversed / "pairs.png").read_bytes(), aligned_pairs
            )
            self.assertNotEqual(
                (out_swapped / "pairs.png").read_bytes(), aligned_pairs
            )

            # Missing/extra IDs and empty raw IDs must fail closed. The raw
            # empty ID cases would have passed before validation because
            # make.names("") rewrites the ID to "X".
            for label, data_name, meta_name in (
                ("missing", "data.csv", "missing"),
                ("extra", "data.csv", "extra"),
                ("data_rawempty", "data_rawempty.csv", "rawX"),
                ("meta_rawempty", "data_rawX.csv", "rawempty"),
            ):
                proc, outdir = run(data_name, meta_name,
                                   "fail_%s" % label, check=False)
                self.assertNotEqual(proc.returncode, 0, label)
                self.assertIn(
                    "cannot align by ID", proc.stderr + proc.stdout, label
                )
                self.assertEqual(
                    [p.name for p in outdir.iterdir() if p.suffix == ".png"],
                    [], label,
                )


class TestReadmeOwnDataExamples(unittest.TestCase):
    @unittest.skipUnless(have_python_modules("pandas"), "pandas not installed")
    def test_sbf0_example_ids_match_labels_in_pandas_and_subset_data(self):
        labels_lines, labels_rows = readme_csv_example(["", "group", "batch"])
        data_lines, data_rows = readme_csv_example(["", "sampleA", "sampleB"])
        label_ids = [row[0] for row in labels_rows[1:]]
        self.assertEqual(data_rows[0][1:], label_ids)
        for lines in (labels_lines, data_lines):
            for line in lines:
                for cell in line.split(","):
                    self.assertEqual(cell, cell.strip(), line)
        import pandas as pd
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            (td / "labels.csv").write_text(
                "\n".join(labels_lines) + "\n", encoding="utf-8")
            (td / "data.csv").write_text(
                "\n".join(data_lines) + "\n", encoding="utf-8")
            data = pd.read_csv(str(td / "data.csv"), index_col=0).T
            labels = pd.read_csv(str(td / "labels.csv"), index_col=0)
            self.assertEqual(list(data.index), label_ids)
            self.assertEqual(list(data.index), list(labels.index))
            self.assertEqual(list(data.columns), ["feature1", "feature2"])
            self.assertEqual(
                (float(data.loc["sampleA", "feature1"]),
                 float(data.loc["sampleB", "feature2"])),
                (1.2, 2.1),
            )
            proc = run_script("subset_data.py", [
                "--data", td / "data.csv", "--out", td / "features.csv",
                "--samples-by-features", "0", "--features", "",
            ])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertIn("using the first 10 data columns", proc.stdout)
            features = pd.read_csv(str(td / "features.csv"), index_col=0)
            self.assertEqual(list(features.index), label_ids)
            self.assertEqual(list(features.columns), ["feature1", "feature2"])
            self.assertEqual(float(features.loc["sampleA", "feature1"]), 1.2)

    @require_r(
        RSCRIPT and have_r_packages("data.table"),
        "Rscript/data.table not installed",
    )
    def test_sbf0_example_headers_agree_with_fread(self):
        data_lines, _ = readme_csv_example(["", "sampleA", "sampleB"])
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "data.csv"
            path.write_text("\n".join(data_lines) + "\n", encoding="utf-8")
            env = dict(os.environ)
            env["DATA_PATH"] = str(path)
            proc = subprocess.run(
                [RSCRIPT, "-e",
                 'library(data.table); d <- fread(Sys.getenv("DATA_PATH")); '
                 'cat(paste(names(d), collapse="|"))'],
                capture_output=True, text=True, env=env,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            names = proc.stdout.strip().split("|")
            self.assertEqual([n.strip() for n in names], names)
            self.assertEqual(names[1:], ["sampleA", "sampleB"])


class TestFeaturePlotFallbackRuntime(unittest.TestCase):
    @unittest.skipUnless(have_python_modules("pandas"), "pandas not installed")
    def test_empty_features_falls_back_to_first_ten_columns(self):
        cols = ["f%02d" % i for i in range(1, 13)]
        ids = ["obs%d" % i for i in range(1, 5)]
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            write_csv(
                td / "data.csv", [""] + cols,
                [[obs] + [round(i * 0.1 + j * 0.01, 2) for j in range(12)]
                 for i, obs in enumerate(ids)],
            )
            proc = run_script("subset_data.py", [
                "--data", td / "data.csv", "--out", td / "features.csv",
                "--samples-by-features", "1", "--features", "",
            ])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertIn("using the first 10 data columns", proc.stdout)
            import pandas as pd
            out = pd.read_csv(str(td / "features.csv"), index_col=0)
            self.assertEqual(list(out.index), ids)
            self.assertEqual(list(out.columns), cols[:10])

    @require_r(
        have_python_modules("pandas") and RSCRIPT
        and have_r_packages("ggplot2", "patchwork", "data.table"),
        "pandas or R packages ggplot2/patchwork/data.table not installed",
    )
    def test_empty_features_plot_2d_produces_ten_feature_pngs(self):
        cols = ["f%02d" % i for i in range(1, 13)]
        ids = ["obs%d" % i for i in range(1, 5)]
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            write_csv(
                td / "data.csv", [""] + cols,
                [[obs] + [round(i * 0.1 + j * 0.01, 2) for j in range(12)]
                 for i, obs in enumerate(ids)],
            )
            proc = run_script("subset_data.py", [
                "--data", td / "data.csv", "--out", td / "features.csv",
                "--samples-by-features", "1", "--features", "",
            ])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            write_csv(
                td / "pca_data.csv", ["", "PC_1", "PC_2"],
                [[obs, round(math.sin(i), 3), round(math.cos(i), 3)]
                 for i, obs in enumerate(ids)],
            )
            write_csv(td / "axes.csv", ["", "label"],
                      [["1", "PC1"], ["2", "PC2"]])
            out_dir = td / "plots"
            proc = subprocess.run(
                [RSCRIPT, str(ROOT / "scripts/plot_2d.R"),
                 "--data", str(td / "pca_data.csv"),
                 "--axes", str(td / "axes.csv"),
                 "--metadata", str(td / "features.csv"),
                 "--out", str(out_dir), "--size", "1", "--alpha", "1",
                 "--coord-fixed", "0"],
                capture_output=True, text=True, timeout=120,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            got = sorted(p.name for p in out_dir.iterdir())
            self.assertEqual(got, sorted("%s.png" % c for c in cols[:10]))
            for name in got:
                self.assertGreater(png_size(out_dir / name)[0], 0, name)


class TestIdAlignmentFailClosed(unittest.TestCase):
    @unittest.skipUnless(have_python_modules("pandas", "numpy"),
                         "pandas/numpy not installed")
    def test_validation_external_mismatch_fails_closed_and_dash_normalizes(self):
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            stub = td / "stub"
            write_sklearn_metrics_stub(stub)
            env = dict(os.environ)
            env["PYTHONPATH"] = str(stub) + (
                os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else ""
            )

            def run_case(prefix, meta_ids, clustering_ids):
                meta = td / (prefix + "_meta.csv")
                clust = td / (prefix + "_cl.csv")
                write_csv(meta, ["", "group", "batch"],
                          [[obs, "A", "x"] for obs in meta_ids])
                write_csv(clust, ["", "cl1"],
                          [[obs, 1] for obs in clustering_ids])
                outs = [
                    td / (prefix + "_external_index_%s.csv" % idx)
                    for idx in ("AMI", "ARI", "FMI", "Homogeneity",
                                "Completeness", "V")
                ]
                proc = run_script("validation_external.py", [
                    "--metadata", meta, "--clusterings", clust,
                    "--outputs", *outs,
                ], env=env)
                return proc, outs

            proc, outs = run_case(
                "space", ["sampleA", "sampleB"], [" sampleA", " sampleB"])
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("observation IDs do not match",
                          proc.stderr + proc.stdout)
            self.assertTrue(all(not p.exists() for p in outs))

            proc, outs = run_case(
                "dash", ["sample-A", "sample-B"], ["sample.A", "sample.B"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            for path in outs:
                self.assertTrue(path.exists(), path)
            lines = outs[0].read_text(encoding="utf-8").splitlines()
            self.assertEqual(lines[0], ",group,batch")
            self.assertEqual(lines[1], "cl1,0.11,0.11")

    @unittest.skipUnless(have_python_modules("pandas", "numpy", "matplotlib"),
                         "pandas/numpy/matplotlib not installed")
    def test_plot_interactive_mismatch_fails_closed_and_dash_normalizes(self):
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            stub = td / "stub"
            write_plotly_stub(stub)
            env = dict(os.environ)
            env["PYTHONPATH"] = str(stub) + (
                os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else ""
            )
            env["MPLCONFIGDIR"] = str(td / "mpl")

            def run_case(prefix, data_ids, meta_ids,
                         feature_ids=None, clustering_ids=None):
                feature_ids = feature_ids or data_ids
                clustering_ids = clustering_ids or data_ids
                data = td / (prefix + "_data.csv")
                meta = td / (prefix + "_meta.csv")
                feats = td / (prefix + "_features.csv")
                clust = td / (prefix + "_cl.csv")
                write_csv(data, ["", "PC_1", "PC_2"],
                          [[obs, 0.1 * i, 0.2 * i]
                           for i, obs in enumerate(data_ids)])
                write_csv(meta, ["", "group", "batch"],
                          [[obs, "A" if i % 2 else "B", "x" if i % 2 else "y"]
                           for i, obs in enumerate(meta_ids)])
                write_csv(feats, ["", "f1", "f2"],
                          [[obs, 1.0 + i, 2.0 + i]
                           for i, obs in enumerate(feature_ids)])
                write_csv(clust, ["", "cl1"],
                          [[obs, 1] for obs in clustering_ids])
                out = td / (prefix + "_plot.html")
                proc = run_script("plot_interactive.py", [
                    "--data", data, "--metadata", meta, "--features", feats,
                    "--clusterings", clust, "--out", out,
                    "--n-components", "2", "--size", "1", "--alpha", "1",
                ], env=env)
                return proc, out

            proc, out = run_case("ok", ["sampleA", "sampleB"],
                                 ["sampleA", "sampleB"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertTrue(out.is_file())
            self.assertIn("<html>", out.read_text(encoding="utf-8"))

            proc, out = run_case("meta_bad", ["sampleA", "sampleB"],
                                 [" sampleA", " sampleB"])
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("observation IDs do not match",
                          proc.stderr + proc.stdout)
            self.assertIn("metadata", proc.stderr + proc.stdout)
            self.assertFalse(out.exists())

            # unequal row counts must hit the friendly fail-closed guard, not
            # pandas' generic "Lengths must match to compare" ValueError
            proc, out = run_case("len_bad", ["sampleA", "sampleB"],
                                 ["sampleA", "sampleB", "sampleC"])
            self.assertNotEqual(proc.returncode, 0)
            combined = proc.stderr + proc.stdout
            self.assertIn("observation IDs do not match", combined)
            self.assertIn("metadata (3 rows)", combined)
            self.assertNotIn("Lengths must match", combined)
            self.assertFalse(out.exists())

            # same ID set but duplicated row counts -> dedicated message
            proc, out = run_case("dup_bad", ["sampleA", "sampleA"],
                                 ["sampleA"])
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("duplicated or missing observation IDs",
                          proc.stderr + proc.stdout)
            self.assertFalse(out.exists())

            proc, out = run_case(
                "dash", ["sample.A", "sample.B"],
                ["sample-A", "sample-B"])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertTrue(out.is_file())

            proc, out = run_case(
                "feat_bad", ["sampleA", "sampleB"],
                ["sampleA", "sampleB"],
                feature_ids=[" sampleA", " sampleB"])
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("metadata_features", proc.stderr + proc.stdout)
            self.assertFalse(out.exists())

            proc, out = run_case(
                "clust_bad", ["sampleA", "sampleB"],
                ["sampleA", "sampleB"],
                clustering_ids=[" sampleA", " sampleB"])
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("clusterings", proc.stderr + proc.stdout)
            self.assertFalse(out.exists())


class TestStaticContracts(unittest.TestCase):
    def test_single_column_consumers_use_helper(self):
        for rel, label in (("scripts/plot_pca.R", "PCA pairs plot"),
                           ("scripts/plot_heatmap.R", "ComplexHeatmap annotation")):
            src = (ROOT / rel).read_text(encoding="utf-8")
            self.assertIn("resolve_single_metadata_col", src)
            self.assertIn(label, src)

    def test_clustree_string_aggregation_names_and_definitions(self):
        src = (ROOT / "scripts/clustree.R").read_text(encoding="utf-8")
        self.assertIn("numerical_aggregation <- function", src)
        self.assertIn("categorical_labeler <- function", src)
        self.assertIn('"numerical_aggregation"', src)
        self.assertIn('"categorical_labeler"', src)
        self.assertIn("r-clustree=0.5.0", src)

    def test_metadata_alignment_contract_catches_mutations(self):
        check_static = load_script_module(
            "test/check_static.py", "check_static_alignment_contract"
        )
        for rel in check_static.ALIGNMENT_CONTRACTS:
            src = (ROOT / rel).read_text(encoding="utf-8")
            self.assertEqual(check_static.metadata_alignment_errors(rel, src), [], rel)
            removed = re.sub(
                r"(?m)^.*(?:align_(?:rows|cols)_(?:by_id|to_ids)\(|"
                r"check_observation_ids\(rownames).*$",
                "# alignment removed",
                src,
            )
            self.assertNotEqual(removed, src, rel)
            self.assertTrue(
                check_static.metadata_alignment_errors(rel, removed),
                rel,
            )
            # moving the alignment call after the join must also be rejected
            snippets = [
                snippet
                for contract in check_static.ALIGNMENT_CONTRACTS[rel]
                for snippet in contract["snippets"]
            ]
            moved = src
            for snippet in snippets:
                line = next(
                    (ln for ln in src.splitlines() if snippet in ln), None
                )
                if line is None:
                    continue
                moved = moved.replace(line, "", 1)
                moved = moved + "\n" + line + "\n"
            self.assertNotEqual(moved, src, rel)
            self.assertTrue(
                check_static.metadata_alignment_errors(rel, moved),
                rel,
            )

    def test_pca_loading_order_contract_catches_mutations(self):
        check_static = load_script_module(
            "test/check_static.py", "check_static_pca_loading_order"
        )
        rel = "scripts/plot_pca.R"
        src = (ROOT / rel).read_text(encoding="utf-8")
        self.assertEqual(check_static.pca_loading_order_errors(src), [])
        removed = src
        for line in (
            '  loadings_x <- data_loadings[[paste0("PC_", tmp_x)]]\n',
            '  loadings_y <- data_loadings[[paste0("PC_", tmp_y)]]\n',
            '  loadings_i <- data_loadings[[paste0("PC_", i)]]\n',
        ):
            self.assertIn(line, removed)
            removed = removed.replace(line, "", 1)
        self.assertNotEqual(removed, src)
        self.assertTrue(check_static.pca_loading_order_errors(removed))
        direct = src.replace(
            '  loadings_i <- data_loadings[[paste0("PC_", i)]]\n'
            '  top_features <- rownames(data_loadings)[order(-abs(loadings_i))][1:10]',
            '  top_features <- rownames(data_loadings)[order(-abs(data_loadings[paste0("PC_", i)]))][1:10]',
            1,
        )
        self.assertNotEqual(direct, src)
        self.assertTrue(check_static.pca_loading_order_errors(direct))

    def test_validation_sampling_rng_pinned(self):
        src = (ROOT / "scripts/validation_internal.R").read_text(encoding="utf-8")
        check_validation_sampling_source(src)

    def test_validation_sampling_static_check_catches_mutations(self):
        src = (ROOT / "scripts/validation_internal.R").read_text(encoding="utf-8")
        mutations = {
            "remove all seeding": src.replace("set.seed(42)", ""),
            "remove immediate re-seed before sampling": src.replace(
                "set.seed(42)\ndata_mtx <- data_mtx[select_data_rows(",
                "data_mtx <- data_mtx[select_data_rows(",
            ),
            "remove radix ordering": src.replace(', method = "radix"', ""),
            "remove RNGkind pin": src.replace(
                'RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")',
                "",
            ),
        }
        for label, mutated in mutations.items():
            with self.subTest(mutation=label):
                self.assertNotEqual(mutated, src, "mutation was a no-op")
                with self.assertRaises(AssertionError):
                    check_validation_sampling_source(mutated)

    def test_readme_documents_locale_independent_sampling_and_script_fixes(self):
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        note3 = readme.split(
            "3. **Snakemake runtime object**", 1
        )[1].split("4. **Aggregation rules**", 1)[0]
        self.assertNotIn("analysis code is unchanged", note3)
        self.assertIn("robustness and determinism fixes", note3)
        self.assertIn("leiden_cluster.py", note3)
        note9 = readme.split(
            "9. **Internal validation sampling**", 1
        )[1].split("10. **TOPSIS index types**", 1)[0]
        self.assertIn('method = "radix"', note9)
        self.assertIn("LC_COLLATE", note9)
        self.assertIn("locale", note9)
        self.assertIn("set.seed(42)", note9)
        main = (ROOT / "main.oxoflow").read_text(encoding="utf-8")
        self.assertNotIn("the analysis code is unchanged", main)
        self.assertIn("robustness/determinism fixes", main)

    def test_ci_engine_pinned_with_sha256(self):
        src = (ROOT / ".github/workflows/ci.yml").read_text(encoding="utf-8")
        self.assertIn(
            "releases/download/v0.36.1/oxo-flow-v0.36.1-x86_64-unknown-linux-gnu.tar.gz",
            src,
        )
        self.assertIn(
            "bd5bd067a211aea105c5c8ddb33ab4e17fa243f7a1b9669b13aed504775b158f",
            src,
        )
        self.assertIn("sha256sum -c -", src)
        self.assertIn("r-cran-ggally", src)
        self.assertNotIn("releases/latest/download", src)

    def test_readme_documents_metadata_contract(self):
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("first** listed metadata column", readme)
        self.assertIn("**all** listed columns", readme)


if __name__ == "__main__":
    unittest.main(verbosity=2)
