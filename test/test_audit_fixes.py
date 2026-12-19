#!/usr/bin/env python3
"""Behavioral tests for the live-audit nit fixes.

Stdlib-only core assertions run everywhere. Tests that need the pinned
scientific runtimes (pymcdm/numpy/pandas, Rscript packages) are skipped with a
clear message when those are unavailable; run with the pinned environments to
execute them (see README).

Run from anywhere: python3 test/test_audit_fixes.py
"""
import csv
import importlib.util
import math
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RSCRIPT = shutil.which("Rscript")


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


def reference_topsis(matrix, types):
    """Independent TOPSIS implementation for numeric verification."""
    n_rows = len(matrix)
    n_cols = len(matrix[0])
    norms = [math.sqrt(sum(row[j] ** 2 for row in matrix)) for j in range(n_cols)]
    weights = [1.0 / n_cols] * n_cols
    weighted = [
        [weights[j] * matrix[i][j] / norms[j] for j in range(n_cols)]
        for i in range(n_rows)
    ]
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
            ref_scores = reference_topsis(matrix, types)
            ref_order = [rows[i] for i in sorted(range(len(rows)),
                                                 key=lambda k: -ref_scores[k])]
            self.assertEqual(order, ref_order)
            self.assertEqual(order, ["cl1", "cl4", "cl2", "cl3"])
            # mutation check: wrong benefit/cost signs change the ranking
            flipped = reference_topsis(matrix, [-t for t in types])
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


class TestRArgsHelpers(unittest.TestCase):
    @unittest.skipUnless(RSCRIPT, "Rscript not installed")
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


class TestValidationSampling(unittest.TestCase):
    @unittest.skipUnless(RSCRIPT, "Rscript not installed")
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

    @unittest.skipUnless(have_r_packages("clusterCrit", "data.table"),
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
            write_csv(td / "metadata.csv", ["", "target", "batch"],
                      [[str(i), "A" if i % 2 else "B", "x" if i % 3 else "y"]
                       for i in range(n)])

            def run(pca_name, out_name, prop):
                out = td / out_name
                subprocess.run(
                    [
                        RSCRIPT, str(ROOT / "scripts/validation_internal.R"),
                        "--metadata", str(td / "metadata.csv"),
                        "--clusterings", str(td / "clusterings.csv"),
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

            full = run("pca.csv", "full.csv", 1)
            self.assertIn("metadata_target", full)
            self.assertIn("metadata_batch", full)
            half_a = run("pca.csv", "half_a.csv", 0.5)
            half_b = run("pca.csv", "half_b.csv", 0.5)
            half_shuf = run("pca_shuffled.csv", "half_shuf.csv", 0.5)
            self.assertEqual(half_a, half_b)
            self.assertEqual(half_a, half_shuf)


class TestClustreeRuntime(unittest.TestCase):
    @unittest.skipUnless(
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


class TestPlot2DRuntime(unittest.TestCase):
    @unittest.skipUnless(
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

    def test_validation_sampling_rng_pinned(self):
        src = (ROOT / "scripts/validation_internal.R").read_text(encoding="utf-8")
        self.assertIn('RNGkind(kind = "Mersenne-Twister"', src)
        self.assertIn('sample.kind = "Rejection"', src)
        self.assertIn("select_data_rows(data_mtx, sample_proportion)", src)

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
        self.assertNotIn("releases/latest/download", src)

    def test_readme_documents_metadata_contract(self):
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertIn("first** listed metadata column", readme)
        self.assertIn("**all** listed columns", readme)


if __name__ == "__main__":
    unittest.main(verbosity=2)
