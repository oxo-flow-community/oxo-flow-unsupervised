#!/usr/bin/env python3
"""Two-sample regression tests for per-sample aggregation rules.

Regression coverage: aggregate_clustering_results,
aggregate_all_clustering_results and aggregate_rank_internal previously bound
`sample = "config.samples_list"` in expand_inputs, which overrode the rule's
own {sample} wildcard and made every sample instance depend on ALL samples.
This module verifies:

1. The workflow source has no cross-sample variable binding and the engine
   DAG (two-sample `oxo-flow debug`) has strictly per-sample dependencies
   for the three aggregation rules and for every per-sample rule.
2. The three ported scripts, executed on synthetic two-sample inputs, emit
   sample-specific values with no cross-sample rows and no duplicate columns.
3. Mixing both samples' inputs (the pre-fix engine behaviour) produces
   duplicate columns / wrong rows: aggregate_clustering.py and
   aggregate_all_clustering.py outputs fail the single-sample assertions,
   and mcdm_topsis.py fails closed on duplicate index columns.

Engine/script tests skip with a clear message when their runtime is absent.
Run via bash test/run.sh (sets OXO) or:
    OXO=/path/to/oxo-flow python3 test/test_multi_sample.py
"""
import csv
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OXO = os.environ.get("OXO") or shutil.which("oxo-flow")
sys.dont_write_bytecode = True


def have_python_modules(*names):
    import contextlib
    import io
    for name in names:
        try:
            with contextlib.redirect_stderr(io.StringIO()), \
                    contextlib.redirect_stdout(io.StringIO()):
                __import__(name)
        except Exception:
            return False
    return True


LEIDEN_PARAMS = [
    ("RBConfigurationVertexPartition_0.5",
     "leiden_RBConfigurationVertexPartition_0p5"),
    ("RBConfigurationVertexPartition_1",
     "leiden_RBConfigurationVertexPartition_1"),
    ("RBConfigurationVertexPartition_1.5",
     "leiden_RBConfigurationVertexPartition_1p5"),
    ("RBConfigurationVertexPartition_2",
     "leiden_RBConfigurationVertexPartition_2"),
    ("RBConfigurationVertexPartition_4",
     "leiden_RBConfigurationVertexPartition_4"),
    ("ModularityVertexPartition_NA",
     "leiden_ModularityVertexPartition_NA"),
]
INDEX_ORDER = [
    "Silhouette", "Calinski_Harabasz", "Dunn",
    "C_index", "Davies_Bouldin", "BIC",
]
INDEX_TYPES = [1, 1, 1, -1, -1, -1]
INDEX_VALUES = {
    "Silhouette": [0.9, 0.8, 0.7, 0.6, 0.5, 0.4],
    "Calinski_Harabasz": [120.0, 110.0, 100.0, 90.0, 80.0, 70.0],
    "Dunn": [4.0, 3.5, 3.0, 2.5, 2.0, 1.5],
    "C_index": [0.05, 0.10, 0.15, 0.20, 0.25, 0.30],
    "Davies_Bouldin": [0.4, 0.5, 0.6, 0.7, 0.8, 0.9],
    "BIC": [1000.0, 1050.0, 1100.0, 1150.0, 1200.0, 1250.0],
}


def write_csv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(str(path), "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        writer.writerows(rows)


def read_table(path):
    with open(str(path), newline="") as fh:
        rows = list(csv.reader(fh))
    return rows[0], rows[1:]


def clustering_col_name(param):
    return "Leiden_euclidean_15_%s" % param


def build_sample(td, sample, n_obs, value_base):
    """Create labels + six synthetic Leiden clustering CSVs for one sample."""
    ids = ["%s_obs%d" % (sample, i) for i in range(1, n_obs + 1)]
    labels = td / "data" / ("%s_labels.csv" % sample)
    write_csv(labels, ["", "target"],
              [[obs, "A" if i % 2 else "B"] for i, obs in enumerate(ids)])
    leiden_dir = td / "results" / "unsupervised_analysis" / sample / "Leiden"
    paths = []
    values = {}
    for p_idx, (param, _rule) in enumerate(LEIDEN_PARAMS):
        col = clustering_col_name(param)
        col_vals = [value_base + p_idx * 100 + j for j in range(n_obs)]
        values[col] = dict(zip(ids, col_vals))
        path = leiden_dir / ("%s_clustering.csv" % col)
        write_csv(path, ["", col],
                  [[ids[j], col_vals[j]] for j in range(n_obs)])
        paths.append(path)
    return {
        "sample": sample,
        "ids": ids,
        "labels": labels,
        "clustering_paths": paths,
        "columns": [clustering_col_name(p) for p, _ in LEIDEN_PARAMS],
        "values": values,
    }


def run_script(script, args, env=None, timeout=120):
    run_env = os.environ.copy()
    if env:
        run_env.update(env)
    run_env.setdefault("PYTHONWARNINGS", "ignore")
    return subprocess.run(
        [sys.executable, str(ROOT / "scripts" / script)] + [str(a) for a in args],
        capture_output=True, text=True, env=run_env, timeout=timeout,
    )


def check_clustering_output(path, sample_info):
    """Assert the output contains exactly one sample's ids/columns/values."""
    header, rows = read_table(path)
    assert header[0] in ("", "Unnamed: 0"), header
    cols = header[1:]
    assert cols == sample_info["columns"], (cols, sample_info["columns"])
    assert len(cols) == len(set(cols)) == 6, cols
    got_ids = [row[0] for row in rows]
    assert got_ids == sample_info["ids"], (got_ids, sample_info["ids"])
    for row in rows:
        obs = row[0]
        for c_idx, col in enumerate(cols):
            expected = sample_info["values"][col][obs]
            assert float(row[c_idx + 1]) == float(expected), (
                obs, col, row[c_idx + 1], expected)


def build_index_sample(td, sample, reverse_values):
    """Create six synthetic internal-index CSVs for one sample."""
    val_dir = (td / "results" / "unsupervised_analysis" / sample /
               "cluster_validation")
    paths = []
    matrix = {}
    for idx_pos, index_name in enumerate(INDEX_ORDER):
        col_values = {}
        for row_pos, (param, _rule) in enumerate(LEIDEN_PARAMS):
            source_pos = 5 - row_pos if reverse_values else row_pos
            value = INDEX_VALUES[index_name][source_pos]
            row_name = clustering_col_name(param)
            col_values[row_name] = value
        matrix[index_name] = col_values
        path = val_dir / ("internal_index_%s.csv" % index_name)
        write_csv(path, ["", index_name],
                  [[clustering_col_name(param), col_values[clustering_col_name(param)]]
                   for param, _rule in LEIDEN_PARAMS])
        paths.append(path)
    return {
        "sample": sample,
        "paths": paths,
        "rows": [clustering_col_name(p) for p, _ in LEIDEN_PARAMS],
        "matrix": matrix,
    }


def expected_topsis_order(index_sample):
    weights = [1.0 / len(INDEX_ORDER)] * len(INDEX_ORDER)
    scores = {}
    for row_name in index_sample["rows"]:
        score = 0.0
        for idx_name, weight, typ in zip(INDEX_ORDER, weights, INDEX_TYPES):
            score += weight * typ * index_sample["matrix"][idx_name][row_name]
        scores[row_name] = score
    return [r for r in sorted(index_sample["rows"],
                              key=lambda name: -scores[name])], scores


def parse_debug_graph(text):
    """Return {rule_name: {"deps": [...], "outputs": [...]}}."""
    blocks = {}
    matches = list(re.finditer(
        r"(?m)^── Rule: (\S+) ──\n(.*?)(?=^── Rule: |\Z)", text, re.S))
    for m in matches:
        name, body = m.group(1), m.group(2)
        deps = []
        dm = re.search(r"^\s*Dependencies:\s*(\[.*\])\s*$", body, re.M)
        if dm:
            deps = json.loads(dm.group(1))
        om = re.search(r"^\s*Outputs:\s*(\[.*\])\s*$", body, re.M)
        outputs = json.loads(om.group(1)) if om else []
        blocks[name] = {"deps": deps, "outputs": outputs}
    return blocks


def sample_suffix(rule_name):
    if "_cohort_" in rule_name:
        return rule_name.rsplit("_cohort_", 1)[1]
    return None


class TestMultiSampleWorkflowSource(unittest.TestCase):
    def test_no_cross_sample_expand_inputs_binding(self):
        src = (ROOT / "main.oxoflow").read_text(encoding="utf-8")
        # No active expand_inputs directive and no variable override bound to
        # the global sample list (both caused cross-sample dependencies).
        self.assertIsNone(re.search(r"(?m)^\s*expand_inputs\s*=", src))
        self.assertIsNone(
            re.search(r"variables\s*=\s*\{\s*sample\s*=\s*"
                      r'"config\.samples_list"', src))

        for rule in ("aggregate_clustering_results",
                     "aggregate_all_clustering_results",
                     "aggregate_rank_internal"):
            start = src.index('name = "%s"' % rule)
            end = src.index("[[rules]]", start)
            block = src[start:end]
            self.assertIn("{sample}", block, rule)
            self.assertNotIn("config.samples_list", block, rule)
            input_m = re.search(r"(?ms)^input\s*=\s*\[(.*?)\]",
                                block)
            self.assertIsNotNone(input_m, rule)
            self.assertIn("{sample}", input_m.group(1), rule)

    def test_rank_internal_input_order_kept(self):
        src = (ROOT / "main.oxoflow").read_text(encoding="utf-8")
        block = src.split('name = "aggregate_rank_internal"', 1)[1]
        block = block.split("[[rules]]", 1)[0]
        positions = [block.index("internal_index_%s.csv" % n)
                     for n in INDEX_ORDER]
        self.assertEqual(positions, sorted(positions))


class TestTwoSampleScripts(unittest.TestCase):
    @unittest.skipUnless(have_python_modules("pandas", "numpy"),
                         "pandas/numpy not installed")
    def test_aggregate_clustering_per_sample_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            alpha = build_sample(td, "alpha", 4, value_base=10)
            beta = build_sample(td, "beta", 3, value_base=500)
            outputs = {}
            for info in (alpha, beta):
                out = td / ("%s_Leiden_clusterings.csv" % info["sample"])
                proc = run_script("aggregate_clustering.py", [
                    "--inputs", info["labels"], *info["clustering_paths"],
                    "--out", out,
                ])
                self.assertEqual(proc.returncode, 0,
                                 proc.stderr + proc.stdout)
                check_clustering_output(out, info)
                outputs[info["sample"]] = out

            # Pre-fix cross-sample fan-in: both samples' clustering files in
            # one invocation produce duplicate columns and mixed row ids.
            mixed = td / "mixed_Leiden_clusterings.csv"
            proc = run_script("aggregate_clustering.py", [
                "--inputs", alpha["labels"],
                *alpha["clustering_paths"], *beta["clustering_paths"],
                "--out", mixed,
            ])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            header, rows = read_table(mixed)
            cols = header[1:]
            self.assertEqual(len(cols), 12)
            self.assertLess(len(set(cols)), len(cols),
                            "mixed-sample columns should be duplicated")
            all_ids = {row[0] for row in rows}
            self.assertTrue(any(i.startswith("alpha_") for i in all_ids))
            self.assertTrue(any(i.startswith("beta_") for i in all_ids))
            with self.assertRaises(AssertionError):
                check_clustering_output(mixed, alpha)

    @unittest.skipUnless(have_python_modules("pandas", "numpy"),
                         "pandas/numpy not installed")
    def test_aggregate_all_clustering_per_sample_values(self):
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            infos = []
            for sample, n_obs, base, reverse in (
                    ("alpha", 4, 10, False), ("beta", 3, 500, True)):
                info = build_sample(td, sample, n_obs, base)
                if reverse:
                    # Reverse values so beta's data cannot be mistaken for
                    # alpha's if rows/columns ever mix.
                    for p_idx, (param, _rule) in enumerate(LEIDEN_PARAMS):
                        col = clustering_col_name(param)
                        vals = [base + (5 - p_idx) * 100 + j
                                for j in range(n_obs)]
                        info["values"][col] = dict(zip(info["ids"], vals))
                        write_csv(info["clustering_paths"][p_idx],
                                  ["", col],
                                  [[info["ids"][j], vals[j]]
                                   for j in range(n_obs)])
                # aggregate_all reads {method}_clusterings.csv; default
                # Leiden-only path.
                all_in = (td / "results" / "unsupervised_analysis" / sample /
                          "Leiden" / "Leiden_clusterings.csv")
                write_csv(all_in, ["", *info["columns"]],
                          [[obs, *[info["values"][c][obs]
                                   for c in info["columns"]]]
                           for obs in info["ids"]])
                out = td / ("%s_metadata_clusterings.csv" % sample)
                proc = run_script("aggregate_all_clustering.py", [
                    "--inputs", all_in, "--out", out,
                ])
                self.assertEqual(proc.returncode, 0,
                                 proc.stderr + proc.stdout)
                check_clustering_output(out, info)
                infos.append((info, all_in, out))

            alpha_info, alpha_in, _ = infos[0]
            beta_info, beta_in, _ = infos[1]
            mixed = td / "mixed_metadata_clusterings.csv"
            proc = run_script("aggregate_all_clustering.py", [
                "--inputs", alpha_in, beta_in, "--out", mixed,
            ])
            self.assertEqual(proc.returncode, 0, proc.stderr + proc.stdout)
            header, _rows = read_table(mixed)
            self.assertEqual(len(header) - 1, 12)
            self.assertLess(len(set(header[1:])), len(header[1:]))
            with self.assertRaises(AssertionError):
                check_clustering_output(mixed, alpha_info)

    @unittest.skipUnless(have_python_modules("pandas", "numpy"),
                         "pandas/numpy not installed")
    def test_mcdm_topsis_per_sample_and_duplicate_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            stub = td / "stub"
            (stub / "pymcdm").mkdir(parents=True)
            (stub / "pymcdm" / "__init__.py").write_text("")
            (stub / "pymcdm" / "methods.py").write_text(
                "import numpy as np\n"
                "class TOPSIS:\n"
                "    def __call__(self, matrix, weights, types):\n"
                "        m = np.asarray(matrix, dtype=float)\n"
                "        w = np.asarray(weights, dtype=float)\n"
                "        t = np.asarray(types, dtype=float)\n"
                "        return (m * w * t).sum(axis=1)\n"
            )
            env = {"PYTHONPATH": str(stub)}
            samples = []
            for sample, reverse in (("alpha", False), ("beta", True)):
                info = build_index_sample(td, sample, reverse)
                expected_order, scores = expected_topsis_order(info)
                self.assertEqual(len(set(round(v, 12) for v in scores.values())),
                                 6, "test fixture must have no score ties")
                out = (td / "results" / "unsupervised_analysis" / sample /
                       "cluster_validation" / "internal_indices_ranked.csv")
                proc = run_script("mcdm_topsis.py", [
                    "--inputs", *info["paths"], "--out", out,
                ], env=env)
                self.assertEqual(proc.returncode, 0,
                                 proc.stderr + proc.stdout)
                header, rows = read_table(out)
                self.assertEqual(header[0], "")
                self.assertEqual(header[1:], INDEX_ORDER)
                self.assertEqual(len(header[1:]), len(set(header[1:])))
                got_order = [row[0] for row in rows]
                self.assertEqual(got_order, expected_order)
                self.assertEqual(set(got_order), set(info["rows"]))
                for row in rows:
                    row_name = row[0]
                    got_values = [float(v) for v in row[1:]]
                    expected_values = [
                        float(info["matrix"][idx][row_name])
                        for idx in INDEX_ORDER]
                    self.assertEqual(got_values, expected_values,
                                     (sample, row_name))
                samples.append(info)

            # Old cross-sample fan-in: duplicate index columns fail closed.
            mixed_out = td / "mixed_ranked.csv"
            proc = run_script("mcdm_topsis.py", [
                "--inputs", *samples[0]["paths"], *samples[1]["paths"],
                "--out", mixed_out,
            ], env=env)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("invalid internal index columns", proc.stderr)
            self.assertIn("duplicates=", proc.stderr)
            self.assertFalse(mixed_out.exists())

    def test_validate_and_align_columns_rejects_duplicates(self):
        spec = importlib.util.spec_from_file_location(
            "mcdm_topsis_ms", ROOT / "scripts" / "mcdm_topsis.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        self.assertEqual(mod.validate_and_align_columns(INDEX_ORDER),
                         INDEX_ORDER)
        with self.assertRaises(ValueError) as ctx:
            mod.validate_and_align_columns(INDEX_ORDER + INDEX_ORDER[:1])
        self.assertIn("duplicates", str(ctx.exception))
        self.assertIn("Silhouette", str(ctx.exception))


@unittest.skipUnless(
    OXO and (os.path.isfile(OXO) or shutil.which(OXO)),
    "oxo-flow engine not available (set OXO)")
class TestTwoSampleEngineGraph(unittest.TestCase):
    def test_two_sample_debug_has_only_per_sample_dependencies(self):
        with tempfile.TemporaryDirectory() as tmp:
            td = Path(tmp)
            src = (ROOT / "main.oxoflow").read_text(encoding="utf-8")
            new_src, count = re.subn(
                r'(?m)^samples\s*=\s*\["digits"\]\s*$',
                'samples = ["digits", "digits2"]', src)
            self.assertEqual(count, 1, "could not inject second sample")
            (td / "main.oxoflow").write_text(new_src, encoding="utf-8")
            proc = subprocess.run(
                [OXO, "debug", "main.oxoflow"], cwd=str(td),
                capture_output=True, text=True, timeout=120)
            self.assertEqual(proc.returncode, 0,
                             proc.stderr + proc.stdout)
            # oxo-flow writes the debug report to stderr; combine streams.
            debug_text = proc.stdout + proc.stderr
            self.assertIn("Debugging 114 rules", debug_text)
            graph = parse_debug_graph(debug_text)
            self.assertEqual(len(graph), 114)

            for sample, other in (("digits", "digits2"),
                                  ("digits2", "digits")):
                clus_rule = "aggregate_clustering_results_cohort_%s" % sample
                expected_clus = {
                    "%s_cohort_%s" % (rule, sample)
                    for _param, rule in LEIDEN_PARAMS}
                self.assertEqual(set(graph[clus_rule]["deps"]),
                                 expected_clus)
                self.assertEqual(len(graph[clus_rule]["deps"]), 6)

                all_rule = "aggregate_all_clustering_results_cohort_%s" % sample
                self.assertEqual(graph[all_rule]["deps"], [clus_rule])

                rank_rule = "aggregate_rank_internal_cohort_%s" % sample
                expected_rank = {
                    "validation_internal_%s_cohort_%s" % (idx, sample)
                    for idx in INDEX_ORDER}
                self.assertEqual(set(graph[rank_rule]["deps"]),
                                 expected_rank)
                self.assertEqual(len(graph[rank_rule]["deps"]), 6)

            # Global isolation: no rule instance for either sample depends
            # on any rule instance belonging to the other sample.
            for rule, info in graph.items():
                suffix = sample_suffix(rule)
                if suffix is None:
                    continue
                for dep in info["deps"]:
                    dep_suffix = sample_suffix(dep)
                    if dep_suffix is not None:
                        self.assertEqual(
                            dep_suffix, suffix,
                            "cross-sample dependency: %s -> %s" % (rule, dep))


if __name__ == "__main__":
    unittest.main(verbosity=2)
