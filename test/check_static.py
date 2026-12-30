#!/usr/bin/env python3
"""Offline static regression checks for the oxo-flow-unsupervised port.

Run from anywhere: python3 test/check_static.py
Optional: --dry-run-default/--dry-run-gated/--dry-run-override/--debug FILE
to also validate rendered plan/debug output collected by test/run.sh.

Covers: metadata/scope consistency, README configuration table vs [config],
rule/script/env structure and CLI flags, when-gating, resource claims,
digits fixture truth, annotation alignment, and fail-closed patterns.
Stdlib only, Python 3.6+, no network.
"""
import argparse
import ast
import csv
import json
import re
import shlex
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ERRORS = []

CLUSTREE_KEYS = [
    "clustree_count_filter", "clustree_prop_filter", "clustree_layout",
    "clustree_categorical_label_option", "clustree_numerical_aggregation_option",
]
EXPECTED_FIXED_KEYS = {
    "threads", "mem_mb", "umap_densmap", "umap_connectivity", "umap_diagnostics",
}


def check(cond, msg):
    if not cond:
        ERRORS.append(msg)
        print("FAIL: %s" % msg)
    return cond


def text(rel):
    return (ROOT / rel).read_text(encoding="utf-8")


def strip_comment(line):
    quote = False
    escaped = False
    for i, ch in enumerate(line):
        if escaped:
            escaped = False
            continue
        if ch == "\\" and quote:
            escaped = True
            continue
        if ch == '"':
            quote = not quote
            continue
        if ch == "#" and not quote:
            return line[:i]
    return line


def parse_value(raw):
    raw = raw.strip()
    if raw == "true":
        return True
    if raw == "false":
        return False
    try:
        return ast.literal_eval(raw)
    except Exception:
        return raw


def parse_section(src, header):
    m = re.search(r"(?m)^%s\s*$\n?" % re.escape(header), src)
    section = src[m.end():] if m else ""
    out = {}
    for line in section.splitlines():
        stripped = line.strip()
        if stripped.startswith("[") and out:
            break
        if stripped.startswith("[") and not out:
            break
        if not stripped or stripped.startswith("#"):
            continue
        m = re.match(r"^([a-z_][a-z0-9_]*)\s*=\s*(.*)$", line)
        if m:
            out[m.group(1)] = parse_value(strip_comment(m.group(2)))
    return out


def rule_blocks(src):
    return re.split(r"(?m)^\[\[rules\]\]\s*$", src)[1:]


def rule_name(block):
    m = re.search(r'(?m)^name\s*=\s*"([^"]+)"', block)
    return m.group(1) if m else None


def unescape_toml(s):
    return s.replace('\\"', '"').replace("\\\\", "\\")


def rule_string(block, field):
    m = re.search(r'(?m)^%s\s*=\s*"(.*)"\s*$' % re.escape(field), block)
    if m:
        return unescape_toml(m.group(1))
    m = re.search(r'(?ms)^%s\s*=\s*"""(.*?)"""' % re.escape(field), block)
    if m:
        return unescape_toml(m.group(1).strip())
    return None


def rule_env(block):
    m = re.search(r'(?m)^conda\s*=\s*"([^"]+)"', block)
    return m.group(1) if m else None


def rule_when(block):
    m = re.search(r'(?m)^when\s*=\s*"([^"]+)"', block)
    return m.group(1) if m else None


ALIGNMENT_CONTRACTS = {
    "scripts/plot_2d.R": [{
        "snippets": [
            'metadata <- align_rows_by_id(data, metadata, "plot data", "metadata")',
        ],
        "before": ["tmp_data <- cbind(data, metadata[col])"],
    }],
    "scripts/clustree.R": [{
        "snippets": [
            'metadata <- align_rows_by_id(clusterings, metadata, "clusterings", "metadata")',
        ],
        "before": ["clusterings <- cbind(clusterings, metadata)"],
    }],
    "scripts/validation_internal.R": [{
        "snippets": [
            'clusterings <- align_rows_by_id(pca, clusterings, "PCA data", "clusterings"',
            'metadata <- align_rows_by_id(pca, metadata, "PCA data", "metadata"',
        ],
        "before": ["clusterings <- cbind(clusterings, metadata_cat)"],
    }],
    "scripts/plot_pca.R": [
        {
            "snippets": [
                'check_observation_ids(rownames(data), nrow(data), "PCA data")',
                'check_observation_ids(rownames(metadata), nrow(metadata), "metadata")',
            ],
            "before": [
                "rownames(data) <- make.names(rownames(data))",
                "rownames(metadata) <- make.names(rownames(metadata))",
            ],
        },
        {
            "snippets": [
                'metadata <- align_rows_by_id(data, metadata, "PCA data", "metadata")',
            ],
            "after": [
                'rownames(metadata) <- gsub(pattern = "-", replacement = ".", x = rownames(metadata))',
            ],
            "before": ["ggpairs("],
        },
    ],
    "scripts/plot_heatmap.R": [{
        "snippets": [
            'data <- align_rows_to_ids(obs_ids, data,',
            'data <- align_cols_to_ids(feat_ids, data,',
            'metadata <- align_rows_to_ids(',
        ],
        "before": ["data <- scale(data)"],
    }],
}


PCA_LOADING_ORDER_SNIPPETS = [
    'loadings_x <- data_loadings[[paste0("PC_", tmp_x)]]',
    'loadings_y <- data_loadings[[paste0("PC_", tmp_y)]]',
    'top_features <- rownames(data_loadings)[order(-(loadings_x^2 + loadings_y^2))][1:10]',
    'loadings_i <- data_loadings[[paste0("PC_", i)]]',
    'top_features <- rownames(data_loadings)[order(-abs(loadings_i))][1:10]',
]


def pca_loading_order_errors(src):
    """PCA loading ranking must extract numeric vectors before order()."""
    errors = []
    for snippet in PCA_LOADING_ORDER_SNIPPETS:
        if snippet not in src:
            errors.append(
                "scripts/plot_pca.R missing numeric-vector loading rank %r"
                % snippet
            )
    if re.search(r"order\([^\n]*data_loadings\[paste0", src):
        errors.append(
            "scripts/plot_pca.R passes a data.frame to order() while ranking loadings"
        )
    return errors


def metadata_alignment_errors(rel, src):
    """Return alignment-contract violations for a script source string."""
    contracts = ALIGNMENT_CONTRACTS.get(rel)
    if not contracts:
        return []
    errors = []
    for contract in contracts:
        for snippet in contract["snippets"]:
            pos = src.find(snippet)
            if pos < 0:
                errors.append(
                    "%s missing fail-closed observation-ID alignment call %r"
                    % (rel, snippet)
                )
                continue
            for marker in contract.get("before", []):
                mpos = src.find(marker)
                if mpos < 0:
                    errors.append(
                        "%s missing ID-alignment ordering marker %r"
                        % (rel, marker)
                    )
                elif pos > mpos:
                    errors.append(
                        "%s ID alignment must run before %r" % (rel, marker)
                    )
            for marker in contract.get("after", []):
                apos = src.find(marker)
                if apos < 0:
                    errors.append(
                        "%s missing ID-alignment ordering marker %r"
                        % (rel, marker)
                    )
                elif pos < apos:
                    errors.append(
                        "%s ID alignment must run after %r" % (rel, marker)
                    )
    return errors


def env_dependencies(path):
    deps = []
    in_deps = False
    for line in path.read_text(encoding="utf-8").splitlines():
        stripped = strip_comment(line).strip()
        if not stripped:
            continue
        if stripped == "dependencies:":
            in_deps = True
            continue
        if in_deps:
            if stripped.startswith("- "):
                deps.append(stripped[2:].strip())
            elif not stripped.startswith("#"):
                in_deps = False
    return deps


def pin_entries(path):
    """Parse an upstream conda @EXPLICIT pin file into (channel, pkg, ver, build)."""
    entries = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line.startswith("https://"):
            continue
        m = re.match(
            r"https://conda\.anaconda\.org/([^/]+)/([^/]+)/(.+?)(?:#[0-9a-f]+)?$",
            line,
        )
        if not m:
            return None
        channel, _platform, filename = m.groups()
        mm = re.match(r"(.+)-([^-]+)-([^-]+)\.(?:conda|tar\.bz2)$", filename)
        if not mm:
            return None
        entries.append((channel,) + mm.groups())
    return entries


def env_yaml_entries(deps):
    """Parse full channel::name=version=build dependency lines."""
    entries = []
    for dep in deps:
        m = re.match(r"^([A-Za-z0-9_.-]+)::([A-Za-z0-9_.-]+)=([^=]+)=([^=]+)$", dep)
        if not m:
            return None
        entries.append(m.groups())
    return entries


def plan_count(output):
    m = re.search(r"would run:\s*(\d+)", output)
    if m:
        return int(m.group(1))
    m = re.search(r"(\d+)\s+rules would execute", output)
    return int(m.group(1)) if m else None


def plan_skip(output):
    m = re.search(r"skip:\s*(\d+)", output)
    return int(m.group(1)) if m else None


def unresolved_placeholders(output):
    hits = []
    for line in output.splitlines():
        if "WARN" in line:
            continue
        for m in re.finditer(r"\{(?:sample|config\.[a-z0-9_]+|input|output)", line):
            hits.append(m.group(0))
    return hits


def parse_readme_table(readme):
    conf = readme.split("### Configuration", 1)[1].split("### Outputs", 1)[0]
    rows = []
    for line in conf.splitlines():
        s = line.strip()
        if not (s.startswith("|") and s.endswith("|")):
            continue
        cells = [c.strip() for c in s.strip("|").split("|")]
        if len(cells) != 3:
            continue
        if cells[0].lower().startswith("key"):
            continue
        keys = re.findall(r"`([^`]+)`", cells[0])
        vals = re.findall(r"`([^`]+)`", cells[1])
        if not keys or not vals:
            continue
        rows.append((keys, vals))
    return rows


def parse_readme_csv_examples(readme):
    """Return the parsed non-comment rows of every ```csv README example."""
    examples = []
    for block in re.findall(r"(?ms)^```csv\s*\n(.*?)^```\s*$", readme):
        lines = [
            line for line in block.splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        ]
        examples.append(list(csv.reader(lines)))
    return examples


def metadata_engine_errors(meta):
    """Engine-class contract (site docs/about/workflow-repo-spec.md): a port
    declares the UPSTREAM workflow engine ("nextflow" or "snakemake");
    "oxo-flow" names the runtime and belongs only in installation.engine.
    The upstream epigen/unsupervised_analysis v4.0.2 is a Snakemake workflow
    (workflow/Snakefile at the pinned sha), so engine must be "snakemake"."""
    errors = []
    if meta.get("origin") == "port":
        if meta.get("engine") not in ("nextflow", "snakemake"):
            errors.append(
                "port metadata engine must be the upstream workflow engine "
                "'nextflow' or 'snakemake' (per workflow-repo-spec), got %r; "
                "'oxo-flow' is the runtime and lives in installation.engine only"
                % (meta.get("engine"),))
    install = meta.get("installation", {}).get("engine", "")
    if not install.startswith("oxo-flow"):
        errors.append(
            "metadata installation.engine must still declare the oxo-flow "
            "runtime requirement, got %r" % (install,))
    return errors


def run_engine_guard_mutation_selftest(meta):
    """Mutation self-test: the guard must reject the wrong engine values
    (the old misdeclared "oxo-flow", and a missing engine), so the check
    cannot pass vacuously after a guard regression."""
    for wrong in ("oxo-flow", None):
        mutated = dict(meta)
        if wrong is None:
            mutated.pop("engine", None)
        else:
            mutated["engine"] = wrong
        check(bool(metadata_engine_errors(mutated)),
              "metadata engine guard did not reject engine=%r" % (wrong,))


def run_static_checks():
    src = text("main.oxoflow")
    readme = text("README.md")
    meta = json.loads(text("metadata.json"))
    config = parse_section(src, "[config]")
    defaults = parse_section(src, "[defaults]")
    blocks = rule_blocks(src)
    names = [rule_name(b) for b in blocks]
    meta_scope = meta.get("scope", [])

    # ---- metadata / rule graph structure ------------------------------
    check(len(blocks) == 61, "expected 61 rules in main.oxoflow, found %d" % len(blocks))
    check(meta.get("rule_count") == len(names),
          "metadata rule_count %r != actual rule count %d" % (meta.get("rule_count"), len(names)))
    check(len(meta_scope) == len(names) and set(meta_scope) == set(names),
          "metadata scope does not match rule names in main.oxoflow")
    check(len(set(names)) == len(names), "duplicate rule names in main.oxoflow")
    check(meta.get("excluded") == [], "metadata excluded should be empty")
    for err in metadata_engine_errors(meta):
        check(False, err)
    run_engine_guard_mutation_selftest(meta)
    for block in blocks:
        check(bool(re.search(r'(?m)^description\s*=\s*"', block)),
              "rule %s has no description" % rule_name(block))

    # ---- config defaults vs README table ------------------------------
    expected_config = {
        "threads": 2, "mem_mb": 32000, "project_name": "digits",
        "data_dir": "test/fixtures", "result_path": "results",
        "samples_by_features": 1, "coord_fixed": 0,
        "scatterplot2d_size": 1, "scatterplot2d_alpha": 1,
        "sample_proportion": 1, "metadata_of_interest": ["target"],
        "features_to_plot": [], "plot_dimred_features": False,
        "pca_svd_solver": "auto", "pca_n_components": 0.9,
        "umap_metric": "euclidean", "umap_n_neighbors": 15, "umap_min_dist": 0.1,
        "umap_densmap": 1, "umap_connectivity": 1, "umap_diagnostics": 1,
        "heatmap_hclust_method": "complete", "heatmap_n_observations": 1,
        "heatmap_n_features": 0.5, "leiden_n_iterations": 2,
        "clustree_count_filter": 0, "clustree_prop_filter": 0.1,
        "clustree_layout": "tree", "clustree_categorical_label_option": "majority",
        "clustree_numerical_aggregation_option": "mean",
    }
    check(config == expected_config,
          "config defaults drifted from expected defaults (got keys %r)" % sorted(config))
    check(defaults.get("threads") == 2 and defaults.get("memory") == "32000M",
          "[defaults] drifted: %r" % defaults)

    documented = set()
    for keys, vals in parse_readme_table(readme):
        if keys == ["clustree_*"]:
            keys = list(CLUSTREE_KEYS)
        check(len(keys) == len(vals),
              "README configuration row has %d keys but %d values: %r" % (len(keys), len(vals), keys))
        for key, raw_val in zip(keys, vals):
            documented.add(key)
            if key not in config:
                check(False, "README documents unknown config key %s" % key)
                continue
            readme_val = parse_value(raw_val)
            check(config[key] == readme_val,
                  "README default for %s is %r but [config] has %r"
                  % (key, readme_val, config[key]))
    check(documented == set(config),
          "README configuration table does not document all [config] keys (missing %r, extra %r)"
          % (sorted(set(config) - documented), sorted(documented - set(config))))

    used_placeholders = set(re.findall(r"\{config\.([a-z0-9_]+)\}", src))
    used_when = set(re.findall(r'when\s*=\s*"config\.([a-z0-9_]+)"', src))
    referenced = used_placeholders | used_when
    check(used_placeholders <= set(config),
          "undefined config placeholders: %r" % sorted(used_placeholders - set(config)))
    dead_keys = set(config) - referenced
    check(dead_keys == EXPECTED_FIXED_KEYS,
          "unreferenced config keys changed: got %r, expected documented fixed keys %r"
          % (sorted(dead_keys), sorted(EXPECTED_FIXED_KEYS)))
    conf_sec = readme.split("### Configuration", 1)[1].split("### Outputs", 1)[0]
    fixed_note = conf_sec.split("Some upstream keys in the table", 1)[1] if "Some upstream keys in the table" in conf_sec else ""
    for key in sorted(EXPECTED_FIXED_KEYS):
        check(key in fixed_note, "README fixed-key note does not mention %s" % key)
    check("-c key=value" not in readme, "README still documents nonexistent `-c key=value` syntax")
    check("oxo-flow run main.oxoflow key=value" in readme and "--arg key=value" in readme,
          "README override example does not use supported CLI syntax")

    # ---- scripts, env pins, CLI flag contracts ------------------------
    script_files = set("scripts/" + p.name for p in (ROOT / "scripts").iterdir() if p.is_file())
    referenced_scripts = set()
    for block in blocks:
        for field in ("script", "shell"):
            val = rule_string(block, field)
            if not val:
                continue
            for m in re.finditer(r"(?:^|\s)(scripts/[A-Za-z0-9_./-]+)", val):
                referenced_scripts.add(m.group(1))
    for rel in sorted(referenced_scripts):
        check((ROOT / rel).is_file(), "referenced script missing: %s" % rel)
    check(referenced_scripts == script_files - {"scripts/args.R"},
          "rule script references != scripts/ contents minus args.R (unref %r, missing %r)"
          % (sorted(script_files - {"scripts/args.R"} - referenced_scripts),
             sorted(referenced_scripts - script_files)))
    check((ROOT / "scripts/args.R").is_file(), "scripts/args.R missing")

    env_files = sorted(p.name for p in (ROOT / "envs").glob("*.yaml"))
    check(len(env_files) == 7, "expected 7 conda env specs, found %d" % len(env_files))
    pin_files = sorted(p.name for p in (ROOT / "envs").glob("*.linux-64.pin.txt"))
    check(len(pin_files) == 7, "expected 7 bundled linux-64 pin files, found %d" % len(pin_files))
    env_pins = {}
    for fname in env_files:
        deps = env_dependencies(ROOT / "envs" / fname)
        check(bool(deps), "envs/%s has no dependencies" % fname)
        entries = env_yaml_entries(deps)
        check(entries is not None,
              "envs/%s contains an unpinned/malformed dependency (need channel::name=version=build)"
              % fname)
        pin_path = ROOT / "envs" / (fname[:-5] + ".linux-64.pin.txt")
        check(pin_path.is_file(), "missing pin file for envs/%s: %s" % (fname, pin_path))
        if pin_path.is_file():
            expected = pin_entries(pin_path)
            check(expected is not None, "cannot parse pin file %s" % pin_path)
            check(entries == expected,
                  "envs/%s is not the exact bundled linux-64 closure from %s"
                  % (fname, pin_path.name))
            check(len(deps) > 50,
                  "envs/%s pin closure looks incomplete (%d packages)" % (fname, len(deps)))
        for dep in deps:
            if entries is not None:
                pkg = dep.split("::", 1)[-1].split("=", 1)[0]
                env_pins.setdefault(pkg, set()).add(dep)

    no_env = []
    referenced_envs = set()
    for block in blocks:
        name = rule_name(block)
        env = rule_env(block)
        if env is None:
            no_env.append(name)
        else:
            referenced_envs.add(env)
            check((ROOT / env).is_file(), "rule %s references missing env %s" % (name, env))
    check(no_env == ["annot_export"], "expected only annot_export without env, got %r" % no_env)
    check(referenced_envs == set("envs/" + f for f in env_files),
          "env specs referenced by rules != envs/ contents: %r" % sorted(referenced_envs))

    script_flags = {}
    for block in blocks:
        name = rule_name(block)
        cmd = rule_string(block, "script")
        if not cmd:
            continue
        toks = shlex.split(cmd)
        sidx = next((i for i, t in enumerate(toks) if t.startswith("scripts/")), None)
        if sidx is None:
            check(False, "rule %s script command has no scripts/ path" % name)
            continue
        script = toks[sidx]
        passed = [t for t in toks[sidx + 1:] if t.startswith("--")]
        check(len(passed) == len(set(passed)),
              "rule %s passes duplicate flags to %s: %r" % (name, script, passed))
        ssrc = text(script)
        if script.endswith(".py"):
            declared = re.findall(r'add_argument\(\s*"(--[a-z0-9-]+)"', ssrc)
            required = re.findall(
                r'add_argument\(\s*"(--[a-z0-9-]+)"[^)]*required=True', ssrc)
        else:
            declared = re.findall(
                r'(?:get_arg(?:_list|_multi)?|resolve_single_metadata_col)'
                r'\(\s*args\s*,\s*"(--[a-z0-9-]+)"', ssrc)
            required = declared
        check(set(passed) <= set(declared),
              "rule %s passes undeclared flags to %s: %r"
              % (name, script, sorted(set(passed) - set(declared))))
        check(set(required) <= set(passed),
              "rule %s omits required flags of %s: %r"
              % (name, script, sorted(set(required) - set(passed))))
        script_flags[name] = passed

    # ---- fail-closed observation-ID alignment in every R metadata join ----
    args_src = text("scripts/args.R")
    for fn in ("align_rows_by_id", "align_rows_to_ids", "align_cols_to_ids"):
        check(("%s <- function" % fn) in args_src,
              "scripts/args.R missing %s helper" % fn)
    for rel in ALIGNMENT_CONTRACTS:
        for err in metadata_alignment_errors(rel, text(rel)):
            check(False, err)
    check("metadata_alignment_errors" in text("test/test_behavioral_fixes.py")
          and "metadata_alignment_errors" in text("test/check_static.py"),
          "static alignment guard lacks a mutation self-test")
    for err in pca_loading_order_errors(text("scripts/plot_pca.R")):
        check(False, err)
    check("pca_loading_order_errors" in text("test/test_behavioral_fixes.py"),
          "PCA loading-order guard lacks a mutation self-test")

    # ---- resource, report-caption and gate claims ---------------------
    report_count = len(re.findall(r'(?m)^report\s*=\s*"', src))
    check(report_count == 28, "expected 28 report captions, found %d" % report_count)
    check("28 rules" in readme, "README no longer states 28 report-captioned rules")

    mem8000 = [rule_name(b) for b in blocks if 'memory = "8000M"' in b]
    check(len(mem8000) == 7 and all(n.startswith("plot_") for n in mem8000),
          "expected 7 plotting rules with 8000M memory, got %r" % mem8000)
    mem1000 = [rule_name(b) for b in blocks if 'memory = "1000M"' in b]
    check(len(mem1000) == 7 and all(n.startswith("env_export_") for n in mem1000),
          "expected 7 env_export rules with 1000M memory, got %r" % mem1000)
    validation_rules = [b for b in blocks if rule_name(b).startswith("validation_internal_")]
    check(len(validation_rules) == 6, "expected 6 internal validation rules")
    for b in validation_rules:
        check('memory = "32000M"' in b,
              "%s should keep upstream 2x (32000M) memory" % rule_name(b))
    check("7 plotting rules use 8 GB" in readme, "README 8 GB plotting claim drifted")
    check("60 of the 61 rules" in readme and "7 environments" in readme,
          "README env coverage claim drifted")
    check("61 ported rules" in readme and "1797 samples x 64 features" in readme,
          "README rule-count / fixture-size claim drifted")
    check("61 rules" in meta.get("description", ""),
          "metadata description no longer states 61 rules")

    gated = [(rule_name(b), rule_when(b)) for b in blocks if rule_when(b) is not None]
    check(gated == [("plot_dimred_features_pca", "config.plot_dimred_features"),
                    ("plot_dimred_features_umap", "config.plot_dimred_features")],
          "when-gated rules drifted: %r" % gated)
    check(config.get("plot_dimred_features") is False,
          "plot_dimred_features default must remain false")
    check("default false" in readme,
          "README no longer documents plot_dimred_features default false")
    check("test_feature_gate_engine.py" in text("test/run.sh"),
          "test/run.sh does not execute the feature-gate branch test suite")
    check("test/test_feature_gate_engine.py" in readme,
          "README does not document the executed feature-gate test suite")
    check("Fail-closed observation-ID alignment" in readme,
          "README porting notes missing fail-closed ID alignment note")
    check("reversed metadata row order gives byte-identical plot output" in readme,
          "README note 14 overstates/omits reversed-metadata runtime evidence")

    # ---- corrected own-data / QC / feature-gate docs ------------------
    check("no metadata columns appended" in readme
          and "metadata is never appended" in readme,
          "README must state metadata is not appended to metadata_clusterings.csv")
    check("your metadata columns and every Leiden clustering column" not in readme,
          "README falsely claims metadata_clusterings.csv contains metadata columns")
    check("before metadata is appended" not in readme,
          "README falsely claims metadata is appended to Leiden_clusterings.csv")
    check("only when `plot_dimred_features = true` and `features_to_plot` is non-empty" not in readme,
          "README states a false feature-plot gate requiring features_to_plot")
    check("Enable `plot_dimred_features = true` with a non-empty" not in readme,
          "README says a non-empty features_to_plot is required to run all rules")
    check("Enable it together with a non-empty" not in readme,
          "README porting note says a non-empty features_to_plot is required")
    check("an empty `features_to_plot` defaults to the first 10 data columns" in readme,
          "README Outputs table lacks the empty-features_to_plot fallback")
    check("Enable `plot_dimred_features = true` to run all 61 rules" in readme,
          "README run-all instruction does not gate only on plot_dimred_features")
    check("for PCA/heatmap/validation (custom clustree" not in readme,
          "README overstates the metadata_of_interest fallback for external validation")
    check("External validation (`validation_external`) ignores" in readme
          and "compares every categorical metadata column" in readme,
          "README must state external validation uses every categorical metadata column")

    # ---- follow-up doc accuracy (sample fan-out, validate, feature gate, PCA outputs)
    readme_norm = " ".join(readme.split())
    check("cannot be changed from the command line" not in readme_norm,
          "README falsely says the sample fan-out cannot be changed from the command line")
    check("--samples @sheet.csv" in readme_norm
          and "sample_groups_file" in readme_norm,
          "README must document --samples @sheet.csv / [workflow] sample_groups_file "
          "as ways to replace the sample fan-out")
    check("does not accept CLI overrides" in readme_norm
          and "otherwise" in readme_norm
          and "test/fixtures/<sample>_*.csv" in readme_norm,
          "README must warn that validate uses [config] paths (fixture warnings "
          "when data_dir is not updated)")
    check("runs unconditionally" in readme_norm
          and "prep_feature_plot" in readme_norm
          and "even when the gate is off" in readme_norm,
          "README must state prep_feature_plot validates features_to_plot "
          "unconditionally (no when gate)")
    check("— explained variance per PC" not in readme_norm,
          "README still groups PCA var/axes files as one 'explained variance per PC' entry")
    check("explained-variance ratio per PC" in readme_norm
          and "axis labels" in readme_norm,
          "README must describe PCA_*_var.csv (variance ratios) and *_axes.csv "
          "(axis labels) separately")

    # README CSV examples must be copy-paste-safe across pandas and R fread:
    # no surrounding whitespace, and sbf=0 observation headers equal labels IDs.
    csv_examples = parse_readme_csv_examples(readme)
    check(len(csv_examples) == 3,
          "expected 3 README CSV examples, found %d" % len(csv_examples))
    for rows in csv_examples:
        for row in rows:
            for cell in row:
                check(cell == cell.strip(),
                      "README CSV example cell has surrounding whitespace: %r" % cell)
    labels_examples = [r for r in csv_examples
                       if r and r[0] == ["", "group", "batch"]]
    sbf0_examples = [r for r in csv_examples
                     if r and r[0] == ["", "sampleA", "sampleB"]]
    check(len(labels_examples) == 1,
          "README labels example header drifted: expected ['', 'group', 'batch']")
    check(len(sbf0_examples) == 1,
          "README samples_by_features=0 example header drifted: expected "
          "['', 'sampleA', 'sampleB'] without spaces after commas")
    if len(labels_examples) == 1 and len(sbf0_examples) == 1:
        label_ids = [row[0] for row in labels_examples[0][1:]]
        check(label_ids == ["sampleA", "sampleB"],
              "README labels example row IDs drifted: %r" % label_ids)
        check(sbf0_examples[0][0][1:] == label_ids,
              "README samples_by_features=0 column IDs %r do not match labels IDs %r"
              % (sbf0_examples[0][0][1:], label_ids))

    req_text = " ".join(meta.get("installation", {}).get("requirements", []))
    check("matrix first column = observation IDs" not in req_text,
          "metadata requirements falsely say first column holds observation IDs for both orientations")
    check("matrix first column = row IDs" in req_text
          and "feature IDs when samples_by_features=0" in req_text,
          "metadata requirements do not describe first-column IDs by orientation")
    check("snakemake" not in meta.get("tags", []),
          "metadata tags still contain inconsistent 'snakemake'")
    check("Audit 2026-12-21 finding" not in text("test/test_multi_sample.py"),
          "test/test_multi_sample.py still contains internal review wording")

    # ---- env_export fail-closed fallback ------------------------------
    env_exports = [b for b in blocks if rule_name(b).startswith("env_export_")]
    check(len(env_exports) == 7, "expected 7 env_export rules")
    expected_shell = ('conda env export -p "$CONDA_PREFIX" > {output} || '
                      'mamba env export -p "$CONDA_PREFIX" > {output}')
    for b in env_exports:
        check(rule_string(b, "shell") == expected_shell,
              "%s env export fallback drifted" % rule_name(b))
    for pat in (r"\|\|\s*true", r"\btouch\s", r";\s*exit\s+0"):
        check(re.search(pat, src) is None,
              "main.oxoflow contains a masked/fail-open pattern %r" % pat)
    for rel in sorted(script_files):
        s = text(rel)
        check(re.search(r"except\s*:[ \t]*\n[ \t]*pass\b", s) is None,
              "%s contains a swallowed exception (except: pass)" % rel)
        check(re.search(r"\|\|\s*true", s) is None,
              "%s contains a masked shell failure (|| true)" % rel)
    umap_graph = text("scripts/umap_graph.py")
    check(re.search(r"if data\.shape\[0\] < 11:[\s\S]{0,400}Path\(result_object_path\)\.touch\(\)[\s\S]{0,120}sys\.exit\(\)",
                    umap_graph) is not None,
          "umap_graph.py small-data explicit early-exit guard changed")

    # ---- fixture truth: digits CSV + annotation -----------------------
    data_path = ROOT / "test/fixtures/digits_data.csv"
    labels_path = ROOT / "test/fixtures/digits_labels.csv"
    check(data_path.is_file() and labels_path.is_file(),
          "digits fixture CSVs missing under test/fixtures/")
    with open(str(data_path), newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        data_rows = list(reader)
    expected_header = [""] + ["pixel_%d_%d" % (r, c) for r in range(8) for c in range(8)]
    check(header == expected_header, "digits_data.csv feature header drifted")
    check(len(data_rows) == 1797, "digits_data.csv row count %d != 1797" % len(data_rows))
    total = 0
    nonzero = 0
    bad_width = 0
    bad_index = 0
    out_of_range = 0
    row_sums = []
    for i, row in enumerate(data_rows):
        if len(row) != 65:
            bad_width += 1
            continue
        if row[0] != str(i):
            bad_index += 1
        row_sum = 0
        for cell in row[1:]:
            val = float(cell)
            if val != int(val) or val < 0 or val > 16:
                out_of_range += 1
            ival = int(val)
            row_sum += ival
            total += ival
            if ival != 0:
                nonzero += 1
        row_sums.append(row_sum)
    check(bad_width == 0, "digits_data.csv has %d malformed rows" % bad_width)
    check(bad_index == 0, "digits_data.csv index column is not 0..1796")
    check(out_of_range == 0, "digits_data.csv has %d values outside integer 0..16" % out_of_range)
    check(total == 561718, "digits_data.csv pixel sum %d != 561718" % total)
    check(nonzero == 58736, "digits_data.csv nonzero pixel count %d != 58736" % nonzero)
    check(row_sums and row_sums[0] == 294 and row_sums[-1] == 392,
          "digits_data.csv first/last row sums drifted")

    with open(str(labels_path), newline="") as fh:
        lreader = csv.reader(fh)
        lheader = next(lreader)
        lrows = list(lreader)
    check(lheader == ["", "target"], "digits_labels.csv header drifted: %r" % lheader)
    check(len(lrows) == 1797, "digits_labels.csv row count %d != 1797" % len(lrows))
    check(all(row[0] == str(i) for i, row in enumerate(lrows)),
          "digits_labels.csv index column is not 0..1796")
    label_counts = Counter(int(row[1]) for row in lrows if len(row) == 2)
    expected_counts = {0: 178, 1: 182, 2: 177, 3: 183, 4: 181,
                       5: 182, 6: 181, 7: 179, 8: 174, 9: 180}
    check(dict(label_counts) == expected_counts,
          "digits_labels.csv class counts drifted: %r" % dict(sorted(label_counts.items())))

    with open(str(ROOT / "config/annotation.csv"), newline="") as fh:
        arows = list(csv.reader(fh))
    check(arows == [["name", "data", "metadata", "samples_by_features"],
                    ["digits", "test/fixtures/digits_data.csv",
                     "test/fixtures/digits_labels.csv", "1"]],
          "config/annotation.csv drifted from the committed fixture paths")
    if len(arows) == 2:
        check(Path(arows[1][1]).parent.as_posix() == config["data_dir"]
              and Path(arows[1][2]).parent.as_posix() == config["data_dir"],
              "annotation paths are not under config.data_dir")
    sg = re.search(r"\[\[sample_groups\]\][\s\S]*?\bsamples\s*=\s*\[([^\]]+)\]", src)
    samples = ast.literal_eval("[" + sg.group(1) + "]") if sg else []
    check(samples == ["digits"], "sample_groups drifted: %r" % samples)
    check(samples == [row[0] for row in arows[1:]] if len(arows) > 1 else False,
          "sample_groups and config/annotation.csv sample lists differ")
    for suffix in ("_data.csv", "_labels.csv"):
        check((ROOT / config["data_dir"] / ("digits" + suffix)).is_file(),
              "fixture missing: %s/digits%s" % (config["data_dir"], suffix))
    req_text = " ".join(meta.get("installation", {}).get("requirements", []))
    check("[[sample_groups]]" in req_text, "metadata requirements do not point at [[sample_groups]]")
    check("1797 samples x 64 features" in req_text,
          "metadata requirements no longer state digits fixture size")
    check("check_static.py" in readme, "README Test section does not mention check_static.py")

    return names


def run_output_checks(args):
    if args.dry_run_default:
        out = Path(args.dry_run_default).read_text(encoding="utf-8", errors="replace")
        check(plan_count(out) == 59,
              "default dry-run plan should run 59 of 61 rules, got %r" % plan_count(out))
        if plan_skip(out) is not None:
            check(plan_skip(out) == 2, "default dry-run skip count %r != 2" % plan_skip(out))
        for tok in (
            "results/unsupervised_analysis/digits/PCA/PCA_auto_0.9_data.csv",
            "results/unsupervised_analysis/digits/UMAP/UMAP_euclidean_15_0.1_2_data.csv",
            "results/unsupervised_analysis/digits/densMAP/densMAP_euclidean_15_0.1_2_object.pickle",
            "results/unsupervised_analysis/digits/Leiden/Leiden_euclidean_15_RBConfigurationVertexPartition_0.5_clustering.csv",
            "results/unsupervised_analysis/digits/cluster_validation/internal_index_Silhouette.csv",
            "results/unsupervised_analysis/configs/digits_annot.csv",
            "cp config/annotation.csv results/unsupervised_analysis/configs/digits_annot.csv",
            'conda env export -p "$CONDA_PREFIX" > results/unsupervised_analysis/envs/umap_leiden.yaml',
        ):
            check(tok in out, "default dry-run missing expanded token %r" % tok)
        check("plot_dimred_features_pca_cohort_digits" in out
              and "plot_dimred_features_umap_cohort_digits" in out,
              "default dry-run no longer lists the when-gated feature-plot rules")
        check(not unresolved_placeholders(out),
              "unresolved placeholders in default dry-run: %r" % unresolved_placeholders(out))

    if args.dry_run_gated:
        out = Path(args.dry_run_gated).read_text(encoding="utf-8", errors="replace")
        check(plan_count(out) == 61,
              "gated dry-run plan should run all 61 rules, got %r" % plan_count(out))
        if plan_skip(out) is not None:
            check(plan_skip(out) == 0, "gated dry-run skip count %r != 0" % plan_skip(out))
        for tok in (
            "plot_dimred_features_pca_cohort_digits",
            "plot_dimred_features_umap_cohort_digits",
            "results/unsupervised_analysis/digits/PCA/plots/PCA_auto_0.9_2/features",
            "results/unsupervised_analysis/digits/UMAP/plots/UMAP_euclidean_15_0.1_2/features",
        ):
            check(tok in out, "gated dry-run missing expanded token %r" % tok)
        check(not unresolved_placeholders(out),
              "unresolved placeholders in gated dry-run: %r" % unresolved_placeholders(out))

    if args.dry_run_override:
        out = Path(args.dry_run_override).read_text(encoding="utf-8", errors="replace")
        check(plan_count(out) == 59,
              "override dry-run plan should run 59 rules, got %r" % plan_count(out))
        for tok in (
            "results_probe/unsupervised_analysis/digits/PCA/PCA_full_5_data.csv",
            "results_probe/unsupervised_analysis/digits/PCA/PCA_full_5_object.pickle",
            "results_probe/unsupervised_analysis/configs/digits_annot.csv",
            "cp config/annotation.csv results_probe/unsupervised_analysis/configs/digits_annot.csv",
        ):
            check(tok in out, "override dry-run missing expanded token %r" % tok)
        check("results/unsupervised_analysis" not in out,
              "override dry-run leaks default result_path")
        check("PCA_auto_0.9" not in out, "override dry-run leaks default PCA parameters")
        check(not unresolved_placeholders(out),
              "unresolved placeholders in override dry-run: %r" % unresolved_placeholders(out))

    if args.debug:
        out = Path(args.debug).read_text(encoding="utf-8", errors="replace")
        rule_headers = re.findall(r"(?m)^── Rule: (.+?) ──$", out.replace("\r", ""))
        check(len(rule_headers) == 61,
              "debug output lists %d rules (expected 61)" % len(rule_headers))
        for name in ("pca_cohort_digits", "plot_dimred_features_pca_cohort_digits",
                     "env_export_umap_leiden", "annot_export"):
            check(("Rule: %s" % name) in out, "debug output missing rule %s" % name)
        for tok in (
            "results/unsupervised_analysis/digits/PCA/PCA_auto_0.9_data.csv",
            "results/unsupervised_analysis/digits/Leiden/Leiden_euclidean_15_RBConfigurationVertexPartition_0.5_clustering.csv",
            'Shell (expanded): conda env export -p "$CONDA_PREFIX" > results/unsupervised_analysis/envs/umap_leiden.yaml || mamba env export -p "$CONDA_PREFIX" > results/unsupervised_analysis/envs/umap_leiden.yaml',
            "Shell (expanded): cp config/annotation.csv results/unsupervised_analysis/configs/digits_annot.csv",
        ):
            check(tok in out, "debug output missing expanded token %r" % tok)
        check(not unresolved_placeholders(out),
              "unresolved placeholders in debug output: %r" % unresolved_placeholders(out))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dry-run-default")
    parser.add_argument("--dry-run-gated")
    parser.add_argument("--dry-run-override")
    parser.add_argument("--debug")
    args = parser.parse_args()

    run_static_checks()
    run_output_checks(args)
    if ERRORS:
        print("FAILED: %d check(s) failed" % len(ERRORS))
        return 1
    print("static checks PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
