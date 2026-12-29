#!/usr/bin/env bash
# Acceptance test for oxo-flow-unsupervised port.
# Usage: ./test/run.sh            (uses ./main.oxoflow)
set -euo pipefail
cd "$(dirname "$0")/.."
OXO=${OXO:-oxo-flow}
PYTHON=${PYTHON:-python3}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

echo "==> validate"
"$OXO" validate main.oxoflow

echo "==> lint (warnings are acceptable, errors are not)"
"$OXO" lint main.oxoflow

echo "==> dry-run with default config"
# oxo-flow v0.11.0 prints the plan to stderr; capture both streams
# Engine headline wording changed in oxo-flow 0.20.1 (Traitome/oxo-flow#432):
# the old "DAG: (dry-run) N rules would execute" became
# "Plan: would run: N | skip: M | completed: K". Accept either so CI passes
# with both the latest release and older pins.
"$OXO" dry-run main.oxoflow --samples first:1 > "$TMP/dry-run-default.txt" 2>&1
grep -qE "would (execute|run)" "$TMP/dry-run-default.txt"

echo "==> dry-run with the feature-plot gate enabled (plot_dimred_features=true)"
"$OXO" dry-run main.oxoflow plot_dimred_features=true > "$TMP/dry-run-gated.txt" 2>&1
grep -qE "would (execute|run)" "$TMP/dry-run-gated.txt"

echo "==> dry-run with overridden config (parameter expansion)"
"$OXO" dry-run main.oxoflow --samples first:1 pca_svd_solver=full pca_n_components=5 \
    result_path=results_probe > "$TMP/dry-run-override.txt" 2>&1
grep -qE "would (execute|run)" "$TMP/dry-run-override.txt"

echo "==> debug: expanded commands contain no literal {wildcards}"
"$OXO" debug main.oxoflow > "$TMP/debug.txt" 2>&1
if grep -q '{sample}' "$TMP/debug.txt"; then
    echo "unexpanded wildcards in debug output"
    exit 1
fi

echo "==> offline static regression checks (metadata, config/docs, rules, fixtures, CLI flags, env pins)"
"$PYTHON" test/check_static.py \
    --dry-run-default "$TMP/dry-run-default.txt" \
    --dry-run-gated "$TMP/dry-run-gated.txt" \
    --dry-run-override "$TMP/dry-run-override.txt" \
    --debug "$TMP/debug.txt"

# -v so every gate is visible in CI logs. CI installs both the pinned Python
# deps and the R test closure (see .github/workflows/ci.yml) and sets
# OXOFLOW_STRICT_TEST_DEPS=1: the R-gated tests then fail instead of skipping,
# and this runner additionally rejects any remaining skip summary in CI.
# Local-dev runs without those optional runtimes keep honest skips with their
# explicit reasons.
run_suite() {
    local label="$1"
    shift
    local log="$TMP/suite.log"
    echo "==> $label"
    if [ "${OXOFLOW_STRICT_TEST_DEPS:-0}" = "1" ]; then
        "$@" 2>&1 | tee "$log"
        if grep -qE "\.\.\. skipped |OK \(skipped=[1-9]" "$log"; then
            echo "ERROR: skipped test(s) in strict CI mode" >&2
            exit 1
        fi
    else
        "$@"
    fi
}

run_suite "behavioral regression tests (stdlib; optional pinned R/Python runtimes when available)" \
    "$PYTHON" test/test_behavioral_fixes.py -v

run_suite "scientific-numerics regression tests (connectivities, feature list, TOPSIS, env closure)" \
    "$PYTHON" test/test_numerics_fixes.py -v

run_suite "multi-sample per-sample aggregation tests (engine debug DAG + executed scripts)" \
    env OXO="$OXO" "$PYTHON" test/test_multi_sample.py -v

run_suite "feature-gate branch execution tests (engine run with when gate false/true)" \
    env OXO="$OXO" "$PYTHON" test/test_feature_gate_engine.py -v

echo "PASS"
