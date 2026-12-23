#!/usr/bin/env python3
"""Executed regression tests for scientific-numerics fixes.

These tests are deliberately executable without the heavy scientific runtimes:
pure parsing/selection helpers and source contracts run always; tests that
exercise NumPy/SciPy, R, or renderers skip with a clear message on local
machines when the corresponding runtime is absent.  The optional runtime tests
are the ones run with the pinned environments (see README). CI installs the
pinned Python deps and R closure and sets OXOFLOW_STRICT_TEST_DEPS=1, which
turns a missing R dependency into a failure instead of a skip.

Run from anywhere: python3 test/test_numerics_fixes.py
"""
import csv
import functools
import importlib.util
import os
import re
import shutil
import subprocess
import sys
import tempfile
import types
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


class TestSubsetDataFixes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = load_script_module("scripts/subset_data.py", "subset_data_g4")

    def test_parse_engine_space_tokens_and_comma_values(self):
        self.assertEqual(self.mod.parse_feature_list("c11 c2 c3"), ["c11", "c2", "c3"])
        self.assertEqual(self.mod.parse_feature_list("c3,c1,c2"), ["c3", "c1", "c2"])
        self.assertEqual(self.mod.parse_feature_list(""), [])
        self.assertEqual(self.mod.parse_feature_list(["c2", "c1"]), ["c2", "c1"])
        self.assertEqual(self.mod.parse_feature_list("c1 c2,c1"), ["c1", "c2"])

    def test_selection_preserves_requested_order_and_fails_closed(self):
        cols = ["c%d" % i for i in range(1, 15)]
        self.assertEqual(self.mod.select_feature_columns(cols, ["c11", "c2", "c3"]),
                         ["c11", "c2", "c3"])
        self.assertEqual(self.mod.select_feature_columns(cols, ["c11", "c2", "c3"]),
                         self.mod.select_feature_columns(cols, ["c11", "c2", "c3"]))
        self.assertEqual(self.mod.select_feature_columns(cols, "c11 c2"),
                         ["c11", "c2"])
        self.assertEqual(self.mod.select_feature_columns(cols, ["ALL"]), cols)
        with self.assertRaises(ValueError):
            self.mod.select_feature_columns(cols, ["c2", "not_a_feature"])
        # Legacy comma-only parsing turned the engine's space-separated list into
        # one token, missed all columns, and silently used the first 10 columns.
        legacy_requested = set("c11 c2".split(","))
        self.assertEqual(list(legacy_requested.intersection(set(cols))), [])
        # Default empty request keeps the upstream first-10-column behavior.
        self.assertEqual(self.mod.select_feature_columns(cols, []), cols[:10])

    @unittest.skipUnless(have_python_modules("pandas"), "pandas not installed")
    def test_cli_space_list_order_hashseed_and_missing_feature(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            cols = ["c%d" % i for i in range(1, 15)]
            write_csv(td / "data.csv", [""] + cols,
                      [[str(r)] + [str(r * 100 + c) for c in range(1, 15)]
                       for r in range(3)])

            def run(features, out, seed="0"):
                env = dict(os.environ)
                env["PYTHONHASHSEED"] = seed
                return subprocess.run(
                    [sys.executable, str(ROOT / "scripts/subset_data.py"),
                     "--data", str(td / "data.csv"), "--out", str(out),
                     "--samples-by-features", "1", "--features", features],
                    capture_output=True, text=True, env=env,
                )

            a = run("c11 c2 c3", td / "a.csv", "1")
            b = run("c11 c2 c3", td / "b.csv", "2")
            self.assertEqual(a.returncode, 0, a.stderr)
            self.assertEqual(b.returncode, 0, b.stderr)
            self.assertEqual((td / "a.csv").read_bytes(), (td / "b.csv").read_bytes())
            header = (td / "a.csv").read_text().splitlines()[0].split(",")
            self.assertEqual(header, ["", "c11", "c2", "c3"])

            comma = run("c3,c1", td / "comma.csv")
            self.assertEqual(comma.returncode, 0, comma.stderr)
            self.assertEqual((td / "comma.csv").read_text().splitlines()[0].split(","),
                             ["", "c3", "c1"])

            bad = run("c2 nope", td / "bad.csv")
            self.assertNotEqual(bad.returncode, 0)
            self.assertIn("not found", bad.stderr)
            self.assertFalse((td / "bad.csv").exists())

            empty = run("", td / "empty.csv")
            self.assertEqual(empty.returncode, 0, empty.stderr)
            self.assertEqual((td / "empty.csv").read_text().splitlines()[0].split(","),
                             [""] + cols[:10])


def check_leiden_source(src):
    if "fuzzy_simplicial_set" not in src:
        raise AssertionError("Leiden no longer builds UMAP fuzzy connectivities")
    if "fuzzy_adjacency_from_knn" not in src:
        raise AssertionError("Leiden lacks the connectivity builder")
    if re.search(r"knn_to_adj\s*\(\s*knn\[0\]\s*,\s*knn\[1\]", src):
        raise AssertionError("Leiden still passes KNN distances as adjacency weights")
    if "knn_to_adj(" in src.split("def main(", 1)[-1]:
        raise AssertionError("Leiden main still calls knn_to_adj with raw kNN values")
    if "knn_dists=dists" not in src:
        raise AssertionError("fuzzy_simplicial_set is not given the KNN distances")
    return True


def check_bic_source(src):
    if "return(NA_real_)" not in src:
        raise AssertionError("single-cluster BIC is not NA_real_")
    if re.search(r"return\s*\(\s*Inf\s*\)", src):
        raise AssertionError("single-cluster BIC still returns Inf")
    return True


class TestLeidenConnectivityFixes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = load_script_module("scripts/leiden_cluster.py", "leiden_g4")

    def test_source_uses_fuzzy_connectivities_not_raw_distances(self):
        src = (ROOT / "scripts/leiden_cluster.py").read_text(encoding="utf-8")
        check_leiden_source(src)
        old_logic = src.replace("fuzzy_simplicial_set", "knn_to_adj").replace(
            "fuzzy_adjacency_from_knn", "knn_to_adj")
        with self.assertRaises(AssertionError):
            check_leiden_source(old_logic)
        no_dists = src.replace("knn_dists=dists", "knn_dists=None")
        self.assertNotEqual(no_dists, src)
        with self.assertRaises(AssertionError):
            check_leiden_source(no_dists)

    @unittest.skipUnless(have_python_modules("numpy", "scipy"), "numpy/scipy not installed")
    def test_fuzzy_adjacency_uses_distances_to_make_similarity_weights(self):
        import numpy as np
        from scipy.sparse import coo_matrix

        calls = []

        def fake_fuzzy(X, n_neighbors, random_state, metric, **kwargs):
            calls.append({"X": X, "n_neighbors": n_neighbors, "metric": metric,
                          "kwargs": kwargs})
            idx = kwargs["knn_indices"]
            dists = kwargs["knn_dists"]
            rows = np.repeat(np.arange(idx.shape[0]), idx.shape[1])
            vals = 1.0 / (1.0 + np.asarray(dists, dtype=float).flatten())
            mat = coo_matrix((vals, (rows, idx.flatten())),
                             shape=(X.shape[0], X.shape[0])).tocsr()
            mat = mat.maximum(mat.T)
            mat.setdiag(0)
            mat.eliminate_zeros()
            return mat, None, None

        umap_mod = types.ModuleType("umap")
        umap_mod.__path__ = []
        sub = types.ModuleType("umap.umap_")
        sub.fuzzy_simplicial_set = fake_fuzzy
        umap_mod.umap_ = sub
        old_umap = sys.modules.get("umap")
        old_sub = sys.modules.get("umap.umap_")
        sys.modules["umap"] = umap_mod
        sys.modules["umap.umap_"] = sub
        try:
            data = np.zeros((3, 2))
            idx = np.array([[0, 1, 2], [1, 0, 2], [2, 0, 1]])
            dists = np.array([[0.0, 0.1, 2.0], [0.1, 0.0, 2.0], [2.0, 2.0, 0.0]])
            adj = self.mod.fuzzy_adjacency_from_knn(data, idx, dists,
                                                    n_neighbors=3, metric="euclidean")
            self.assertEqual(calls[0]["n_neighbors"], 3)
            self.assertEqual(calls[0]["metric"], "euclidean")
            self.assertTrue(calls[0]["kwargs"].get("apply_set_operations"))
            self.assertTrue(np.allclose(calls[0]["kwargs"]["knn_dists"], dists))
            self.assertGreater(adj[0, 1], adj[0, 2])
            self.assertEqual(adj[0, 0], 0)
            self.assertTrue(np.allclose(adj.toarray(), adj.T.toarray()))
            # Legacy behavior used distances directly as positive weights,
            # making the far neighbor 20x heavier than the near neighbor.
            old = self.mod.knn_to_adj(idx, dists).toarray()
            self.assertLess(old[0, 1], old[0, 2])
        finally:
            if old_umap is None:
                sys.modules.pop("umap", None)
            else:
                sys.modules["umap"] = old_umap
            if old_sub is None:
                sys.modules.pop("umap.umap_", None)
            else:
                sys.modules["umap.umap_"] = old_sub

    @unittest.skipUnless(have_python_modules("numpy", "scipy"), "numpy/scipy not installed")
    def test_adjacency_to_igraph_deduplicates_and_keeps_similarity_weights(self):
        import numpy as np
        from scipy.sparse import coo_matrix

        class FakeGraph:
            def __init__(self, n=None, edges=None, directed=None):
                self.n = n
                self.edges = list(edges)
                self.directed = directed
                self.es = {}

        igraph_mod = types.ModuleType("igraph")
        igraph_mod.Graph = FakeGraph
        old_igraph = sys.modules.get("igraph")
        sys.modules["igraph"] = igraph_mod
        try:
            mat = coo_matrix(([0.9, 0.9, 0.3, 0.3, 0.3, 0.3],
                              ([0, 1, 0, 2, 1, 2], [1, 0, 2, 0, 2, 1])),
                             shape=(3, 3))
            graph = self.mod.adjacency_to_igraph(mat, 3)
            self.assertEqual(graph.n, 3)
            self.assertEqual(len(graph.edges), 3)
            self.assertEqual(sorted(graph.edges), [(0, 1), (0, 2), (1, 2)])
            weights = dict(zip(graph.edges, graph.es["weight"]))
            self.assertAlmostEqual(weights[(0, 1)], 0.9)
            self.assertAlmostEqual(weights[(0, 2)], 0.3)
        finally:
            if old_igraph is None:
                sys.modules.pop("igraph", None)
            else:
                sys.modules["igraph"] = old_igraph

    @unittest.skipUnless(have_python_modules("numpy", "scipy", "pandas"),
                         "numpy/scipy/pandas not installed")
    def test_main_end_to_end_uses_fuzzy_connectivities_with_stubs(self):
        import pickle
        import numpy as np
        from scipy.sparse import coo_matrix

        class FakeGraph:
            def __init__(self, n=None, edges=None, directed=None):
                self.n = n
                self.edges = list(edges)
                self.directed = directed
                self.es = {}

        class FakePartition:
            membership = [0] * 12

        calls = {}

        def fake_fuzzy(X, n_neighbors, random_state, metric, **kwargs):
            idx = kwargs["knn_indices"]
            dists = np.asarray(kwargs["knn_dists"], dtype=float)
            rows = np.repeat(np.arange(idx.shape[0]), idx.shape[1])
            vals = 1.0 / (1.0 + dists.flatten())
            mat = coo_matrix((vals, (rows, idx.flatten())),
                             shape=(X.shape[0], X.shape[0])).tocsr()
            mat = mat.maximum(mat.T)
            mat.setdiag(0)
            mat.eliminate_zeros()
            calls["dists"] = dists.copy()
            return mat, None, None

        def fake_find_partition(graph, partition_type, **kwargs):
            calls["graph"] = graph
            calls["partition_type"] = partition_type
            return FakePartition()

        class FakeLA:
            RBConfigurationVertexPartition = object
            find_partition = staticmethod(fake_find_partition)

        class FakeUmap:
            pass

        umap_mod = types.ModuleType("umap")
        umap_mod.umap_ = FakeUmap()
        sub = types.ModuleType("umap.umap_")
        sub.fuzzy_simplicial_set = fake_fuzzy
        igraph_mod = types.ModuleType("igraph")
        igraph_mod.Graph = FakeGraph
        la_mod = types.ModuleType("leidenalg")
        la_mod.RBConfigurationVertexPartition = object
        la_mod.find_partition = fake_find_partition
        old = {k: sys.modules.get(k) for k in ("umap", "umap.umap_", "igraph", "leidenalg")}
        sys.modules.update({"umap": umap_mod, "umap.umap_": sub,
                            "igraph": igraph_mod, "leidenalg": la_mod})
        try:
            with tempfile.TemporaryDirectory() as td:
                td = Path(td)
                n = 12
                write_csv(td / "data.csv", ["", "f1", "f2"],
                          [[str(i), str(i + 1), str(2 * i + 1)] for i in range(n)])
                idx = np.array([[i, (i + 1) % n, (i + 2) % n] for i in range(n)])
                dists = np.tile(np.array([0.0, 0.1, 2.0]), (n, 1))
                graph_path = td / "graph.pickle"
                with open(graph_path, "wb") as fh:
                    pickle.dump((idx, dists, None), fh)
                out = td / "Leiden_test.csv"
                self.mod.main([
                    "--data", str(td / "data.csv"), "--graph", str(graph_path),
                    "--out", str(out), "--samples-by-features", "1",
                    "--metric", "euclidean", "--n-neighbors", "3",
                    "--partition-type", "RBConfigurationVertexPartition",
                    "--resolution", "1", "--n-iterations", "2",
                ])
                self.assertTrue(out.is_file())
                self.assertEqual(len(calls["graph"].edges), 24)
                weights = calls["graph"].es["weight"]
                self.assertTrue(all(w > 0 for w in weights))
                self.assertTrue(np.allclose(calls["dists"], dists))
        finally:
            for k, v in old.items():
                if v is None:
                    sys.modules.pop(k, None)
                else:
                    sys.modules[k] = v

    def test_bad_pickle_fails_closed(self):
        with tempfile.TemporaryDirectory() as td:
            import pickle
            p = Path(td) / "bad.pickle"
            with open(p, "wb") as fh:
                pickle.dump(("not-a-tuple",), fh)
            with self.assertRaises(ValueError):
                self.mod.load_knn_pickle(str(p))


class TestLeidenConfigCoherence(unittest.TestCase):
    def test_leiden_graph_uses_umap_metric_and_neighbors(self):
        src = (ROOT / "main.oxoflow").read_text(encoding="utf-8")
        self.assertNotIn("leiden_metric", src)
        self.assertNotIn("leiden_n_neighbors", src)
        blocks = re.split(r"(?m)^\[\[rules\]\]\s*$", src)[1:]
        seen = 0
        for block in blocks:
            if 'name = "leiden_' in block:
                seen += 1
                self.assertIn("{config.umap_metric}", block)
                self.assertIn("{config.umap_n_neighbors}", block)
                self.assertIn(
                    "{config.umap_metric}_{config.umap_n_neighbors}_graph.pickle",
                    block,
                )
                self.assertIn(
                    "Leiden_{config.umap_metric}_{config.umap_n_neighbors}_",
                    block,
                )
        self.assertEqual(seen, 6)
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertNotIn("| `leiden_metric`", readme)
        self.assertIn("umap_metric", readme)


class TestValidationNonFinite(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mod = load_script_module("scripts/mcdm_topsis.py", "mcdm_g4")

    @unittest.skipUnless(have_python_modules("numpy", "pandas"), "numpy/pandas not installed")
    def test_nonfinite_rows_are_dropped_and_old_dropna_would_keep_inf(self):
        import numpy as np
        import pandas as pd
        df = pd.DataFrame(
            {"Silhouette": [0.9, 0.4], "Calinski_Harabasz": [1.0, 2.0],
             "Dunn": [1.0, 2.0], "C_index": [0.1, 0.2],
             "Davies_Bouldin": [0.3, 0.4], "BIC": [10.0, np.inf]},
            index=["cl1", "cl2"])
        clean, dropped = self.mod.drop_nonfinite_rows(df)
        self.assertEqual(dropped, ["cl2"])
        self.assertTrue(np.isfinite(clean.to_numpy(dtype=float)).all())
        self.assertEqual(list(clean.index), ["cl1"])
        old = df.dropna()
        self.assertFalse(np.isfinite(old.to_numpy(dtype=float)).all())

    def test_source_rejects_inf_before_topsis(self):
        src = (ROOT / "scripts/mcdm_topsis.py").read_text(encoding="utf-8")
        self.assertIn("drop_nonfinite_rows", src)
        self.assertIn("np.isfinite", src)

    @require_r(RSCRIPT, "Rscript not installed")
    def test_single_cluster_bic_is_na_not_inf(self):
        script = r'''
exprs <- parse("scripts/validation_internal.R")
env <- new.env(parent = globalenv())
for (e in exprs) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("do_BIC"))) {
    eval(e, envir = env)
  }
}
f <- get("do_BIC", envir = env)
v <- f(rep(1, 5))
stopifnot(length(v) == 1, is.na(v), !is.infinite(v))
cat("BIC_NA_OK\n")
'''
        proc = subprocess.run([RSCRIPT, "-e", script], cwd=str(ROOT),
                              capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
        self.assertIn("BIC_NA_OK", proc.stdout)

    def test_bic_source_mutation_caught(self):
        src = (ROOT / "scripts/validation_internal.R").read_text(encoding="utf-8")
        check_bic_source(src)
        mutated = src.replace("return(NA_real_)", "return(Inf)")
        self.assertNotEqual(mutated, src)
        with self.assertRaises(AssertionError):
            check_bic_source(mutated)


class TestEnvClosure(unittest.TestCase):
    def _pin_entries(self, pin_path):
        entries = []
        for line in pin_path.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line.startswith("https://"):
                continue
            m = re.match(r"https://conda\.anaconda\.org/([^/]+)/([^/]+)/(.+?)(?:#[0-9a-f]+)?$", line)
            self.assertIsNotNone(m, line)
            channel, _platform, filename = m.groups()
            mm = re.match(r"(.+)-([^-]+)-([^-]+)\.(?:conda|tar\.bz2)$", filename)
            self.assertIsNotNone(mm, filename)
            entries.append((channel, mm.group(1), mm.group(2), mm.group(3)))
        return entries

    def _yaml_entries(self, yaml_path):
        entries = []
        in_deps = False
        for line in yaml_path.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if s == "dependencies:":
                in_deps = True
                continue
            if not in_deps or not s.startswith("- "):
                continue
            dep = s[2:].strip()
            m = re.match(r"^([A-Za-z0-9_.-]+)::([A-Za-z0-9_.-]+)=([^=]+)=([^=]+)$", dep)
            self.assertIsNotNone(m, "not a full exact pin: %s" % dep)
            entries.append(m.groups())
        return entries

    def test_every_env_yaml_is_the_exact_bundled_linux_closure(self):
        envs = sorted((ROOT / "envs").glob("*.yaml"))
        pins = sorted((ROOT / "envs").glob("*.linux-64.pin.txt"))
        self.assertEqual(len(envs), 7)
        self.assertEqual(len(pins), 7)
        for yaml_path in envs:
            pin_path = yaml_path.with_name(yaml_path.stem + ".linux-64.pin.txt")
            self.assertTrue(pin_path.is_file(), pin_path)
            pin_entries = self._pin_entries(pin_path)
            yaml_entries = self._yaml_entries(yaml_path)
            self.assertEqual(yaml_entries, pin_entries, yaml_path.name)
            self.assertGreater(len(yaml_entries), 50)
        # Before the fix, a direct-only line such as this did not carry a build.
        self.assertIsNone(re.match(r"^([A-Za-z0-9_.-]+)::([A-Za-z0-9_.-]+)=([^=]+)=([^=]+)$",
                                   "r-ggplot2=3.3.6"))


class TestDocsAndDirectoryOutputs(unittest.TestCase):
    def test_labels_csv_documented_as_required(self):
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        self.assertNotIn("optionally, a labels CSV", readme)
        self.assertIn("labels/metadata", readme)
        self.assertIn("required", readme.lower())
        meta = (ROOT / "metadata.json").read_text(encoding="utf-8")
        self.assertNotIn("optional labels CSV", meta)
        self.assertIn("required", meta.lower())

    def test_directory_output_scripts_use_reset_helper(self):
        for rel in ("scripts/plot_2d.R", "scripts/plot_indices.R", "scripts/clustree.R"):
            src = (ROOT / rel).read_text(encoding="utf-8")
            self.assertIn("reset_output_dir(", src, rel)
            self.assertIn('source(file.path(script_dir, "args.R"))', src, rel)

    @require_r(RSCRIPT, "Rscript not installed")
    def test_reset_output_dir_clears_stale_files_and_guards_unsafe_paths(self):
        with tempfile.TemporaryDirectory() as td:
            env = dict(os.environ)
            env["OUT_DIR"] = td
            script = r'''
source("scripts/args.R")
d <- Sys.getenv("OUT_DIR")
dir.create(file.path(d, "nested"), recursive = TRUE)
writeLines("stale", file.path(d, "stale.png"))
writeLines("stale2", file.path(d, "nested", "old.png"))
reset_output_dir(d)
stopifnot(dir.exists(d))
stopifnot(length(list.files(d, recursive = TRUE, all.files = TRUE)) == 0)
for (bad in c("", "/", getwd())) {
  ok <- tryCatch({reset_output_dir(bad); FALSE}, error = function(e) TRUE)
  stopifnot(ok)
}
cat("RESET_DIR_OK\n")
'''
            proc = subprocess.run([RSCRIPT, "-e", script], cwd=str(ROOT),
                                  capture_output=True, text=True, env=env)
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertIn("RESET_DIR_OK", proc.stdout)

    @require_r(
        have_r_packages("ggplot2", "patchwork", "data.table"),
        "R packages ggplot2/patchwork/data.table not installed",
    )
    def test_plot_2d_removes_stale_outputs_on_rerun(self):
        with tempfile.TemporaryDirectory() as td:
            td = Path(td)
            write_csv(td / "data.csv", ["", "PC_1", "PC_2"],
                      [[str(i), round(i / 10.0, 3), round(i / 20.0, 3)]
                       for i in range(8)])
            write_csv(td / "axes.csv", ["", "label"], [["1", "PC1"], ["2", "PC2"]])
            write_csv(td / "meta.csv", ["", "target"],
                      [[str(i), "A" if i % 2 else "B"] for i in range(8)])
            out = td / "plots" / "metadata"
            out.mkdir(parents=True)
            (out / "stale_from_old_metadata.png").write_text("stale")
            proc = subprocess.run(
                [RSCRIPT, str(ROOT / "scripts/plot_2d.R"),
                 "--data", str(td / "data.csv"), "--axes", str(td / "axes.csv"),
                 "--metadata", str(td / "meta.csv"), "--out", str(out),
                 "--size", "1", "--alpha", "1", "--coord-fixed", "0"],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            self.assertTrue((out / "target.png").is_file())
            self.assertFalse((out / "stale_from_old_metadata.png").exists())


if __name__ == "__main__":
    unittest.main(verbosity=2)
