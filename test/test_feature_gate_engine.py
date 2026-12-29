#!/usr/bin/env python3
"""Executed end-to-end tests for the when-gated feature-plot branch.

The default workflow run skips the two plot_dimred_features_* rules because
plot_dimred_features defaults to false (59 of 61 rules execute). This suite
executes the gated branch itself: it extracts the exact rule blocks from
main.oxoflow into a minimal workflow (environment/resource sections removed so
the ambient CI runtime is used) and runs them through the real oxo-flow engine
with the real scripts/plot_2d.R on deterministic fixture data.

Assertions:
- default gate false: engine exits 0 and skips both rules (no outputs);
- gate true: engine exits 0 and executes both rules to their declared
  directory outputs, producing one non-empty PNG per features_to_plot
  fallback column (first 10 data columns);
- metadata_features rows are supplied in reversed ID order, so the run also
  exercises ID-based alignment end-to-end.

Run from anywhere: python3 test/test_feature_gate_engine.py
"""
import csv
import functools
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OXO = os.environ.get("OXO", "oxo-flow")
STRICT_TEST_DEPS = os.environ.get("OXOFLOW_STRICT_TEST_DEPS") == "1"
RSCRIPT = shutil.which("Rscript")

GATED_RULES = (
    "plot_dimred_features_pca",
    "plot_dimred_features_umap",
)


def have_oxo():
    try:
        proc = subprocess.run(
            [OXO, "--version"], capture_output=True, text=True, timeout=30
        )
    except (OSError, subprocess.SubprocessError):
        return False
    return proc.returncode == 0


def have_r_packages(*names):
    if not RSCRIPT:
        return False
    expr = "cat(all(sapply(c(%s), requireNamespace, quietly=TRUE)))" % ", ".join(
        '"%s"' % n for n in names
    )
    proc = subprocess.run([RSCRIPT, "-e", expr], capture_output=True, text=True)
    return proc.returncode == 0 and proc.stdout.strip().endswith("TRUE")


def require_runtime(available, reason):
    def decorate(fn):
        if available:
            return fn

        @functools.wraps(fn)
        def missing(self, *args, **kwargs):
            if STRICT_TEST_DEPS:
                self.fail(
                    "CI is missing a required gate-test dependency (%s)" % reason
                )
            self.skipTest(reason)

        return missing

    return decorate


def png_size(path):
    with open(str(path), "rb") as fh:
        head = fh.read(24)
    if head[:8] != b"\x89PNG\r\n\x1a\n":
        raise AssertionError("%s is not a PNG" % path)
    return struct.unpack(">II", head[16:24])


def strip_rule_sections(block):
    """Remove [rules.environment] and [rules.resources] sections from a block."""
    out = []
    skip = False
    for line in block.splitlines():
        if line.startswith("[rules."):
            skip = True
            continue
        if line.startswith("["):
            skip = False
        if not skip:
            out.append(line)
    return "\n".join(out)


def extract_gate_workflow(main_src):
    """Return a minimal workflow containing the exact gated rule blocks."""
    config_m = re.search(r"(?ms)^\[config\]\s*$\n(.*?)^\[defaults\]", main_src)
    groups_m = re.search(
        r"(?ms)^\[\[sample_groups\]\]\s*$\n(.*?)(?=^#|^\[\[)", main_src
    )
    if config_m is None or groups_m is None:
        raise AssertionError("main.oxoflow [config]/[[sample_groups]] layout drifted")
    blocks = re.split(r"(?m)^\[\[rules\]\]\s*$", main_src)[1:]
    wanted = []
    for block in blocks:
        m = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
        if m and m.group(1) in GATED_RULES:
            cleaned = strip_rule_sections(block).strip("\n")
            if 'when = "config.plot_dimred_features"' not in cleaned:
                raise AssertionError(
                    "gated rule %s lost its when condition" % m.group(1)
                )
            wanted.append(cleaned)
    if len(wanted) != len(GATED_RULES):
        raise AssertionError(
            "expected %d gated rule blocks, found %d" % (len(GATED_RULES), len(wanted))
        )
    header = (
        '[workflow]\nname = "unsupervised-gate-runtime-test"\n'
        'version = "0.1.0"\nmin_version = "0.36.1"\n\n'
        "[config]\n" + config_m.group(1).rstrip("\n") + "\n\n"
        "[[sample_groups]]\n" + groups_m.group(1).rstrip("\n") + "\n\n"
    )
    return header + "\n\n".join("[[rules]]\n" + b for b in wanted) + "\n"


def write_csv(path, rows):
    with open(str(path), "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerows(rows)


def prepare_repo(repo):
    """Populate repo with the extracted workflow and deterministic gate inputs."""
    repo = Path(repo)
    (repo / "results/unsupervised_analysis/digits/PCA").mkdir(parents=True)
    (repo / "results/unsupervised_analysis/digits/UMAP").mkdir(parents=True)
    shutil.copytree(str(ROOT / "scripts"), str(repo / "scripts"))
    shutil.copytree(str(ROOT / "test/fixtures"), str(repo / "test/fixtures"))

    main_src = (ROOT / "main.oxoflow").read_text(encoding="utf-8")
    (repo / "main.oxoflow").write_text(
        extract_gate_workflow(main_src), encoding="utf-8"
    )

    # deterministic 8-observation slice of the bundled digits fixture
    with open(str(ROOT / "test/fixtures/digits_data.csv"), newline="") as fh:
        fixture = list(csv.reader(fh))
    header = fixture[0]
    feature_cols = header[1:11]  # default features_to_plot fallback: first 10
    rows = fixture[1:9]
    ids = [r[0] for r in rows]

    result = repo / "results/unsupervised_analysis/digits"
    # features metadata in REVERSED ID order: alignment must reorder by ID
    write_csv(
        result / "metadata_features.csv",
        [header[:11]] + [r[:11] for r in reversed(rows)],
    )

    # PCA coordinates in fixture row order
    write_csv(
        result / "PCA/PCA_auto_0.9_data_small.csv",
        [["", "PC_1", "PC_2"]]
        + [[rid, round(0.1 * i, 4), round(-0.2 * i, 4)] for i, rid in enumerate(ids)],
    )
    write_csv(
        result / "PCA/PCA_auto_0.9_axes.csv",
        [["", "label"], ["0", "PC1 (75%)"], ["1", "PC2 (25%)"]],
    )

    # UMAP coordinates in a permuted (but valid) ID order
    permuted = [ids[i] for i in (3, 0, 7, 1, 5, 2, 6, 4)]
    write_csv(
        result / "UMAP/UMAP_euclidean_15_0.1_2_data.csv",
        [["", "UMAP_1", "UMAP_2"]]
        + [
            [rid, round(0.3 * i, 4), round(0.4 * i, 4)]
            for i, rid in enumerate(permuted)
        ],
    )
    write_csv(
        result / "UMAP/UMAP_euclidean_15_0.1_2_axes.csv",
        [["", "label"], ["0", "UMAP1"], ["1", "UMAP2"]],
    )
    return feature_cols


class TestFeatureGateEngine(unittest.TestCase):
    @require_runtime(
        have_oxo() and have_r_packages("ggplot2", "patchwork", "data.table"),
        "oxo-flow engine or R packages ggplot2/patchwork/data.table not installed",
    )
    def test_gate_false_skips_and_gate_true_executes_both_rules(self):
        with tempfile.TemporaryDirectory() as tmp:
            repo = Path(tmp) / "repo"
            repo.mkdir()
            feature_cols = prepare_repo(repo)

            def run(gate):
                proc = subprocess.run(
                    [
                        OXO,
                        "run",
                        "main.oxoflow",
                        "plot_dimred_features=%s" % ("true" if gate else "false"),
                    ],
                    cwd=str(repo),
                    capture_output=True,
                    text=True,
                    timeout=300,
                )
                return proc

            # default-off gate: both rules skipped, no outputs written
            proc = run(False)
            combined = proc.stdout + proc.stderr
            self.assertEqual(proc.returncode, 0, combined)
            for rule in GATED_RULES:
                self.assertIn("%s_cohort_digits" % rule, combined)
            out_dirs = [
                repo / "results/unsupervised_analysis/digits/PCA/plots/"
                "PCA_auto_0.9_2/features",
                repo / "results/unsupervised_analysis/digits/UMAP/plots/"
                "UMAP_euclidean_15_0.1_2/features",
            ]
            for out_dir in out_dirs:
                self.assertFalse(out_dir.exists(), str(out_dir))
            self.assertEqual(list((repo / "results").rglob("*.png")), [])

            # enabling the gate executes both gated rules end-to-end
            proc = run(True)
            combined = proc.stdout + proc.stderr
            self.assertEqual(proc.returncode, 0, combined)
            for rule in GATED_RULES:
                self.assertIn("%s_cohort_digits" % rule, combined)

            expected = sorted("%s.png" % c for c in feature_cols)
            for out_dir in out_dirs:
                self.assertTrue(out_dir.is_dir(), str(out_dir))
                got = sorted(p.name for p in out_dir.iterdir())
                self.assertEqual(got, expected, str(out_dir))
                for name in expected:
                    width, height = png_size(out_dir / name)
                    self.assertGreater(width, 0, name)
                    self.assertGreater(height, 0, name)
            self.assertEqual(len(list((repo / "results").rglob("*.png"))), 20)


if __name__ == "__main__":
    unittest.main(verbosity=2)
