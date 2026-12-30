# oxo-flow-unsupervised — Unsupervised analysis of omics matrices: PCA, UMAP, clustering and validation

<!-- oxo-flow-badges:start -->
[![oxo-flow](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-unsupervised-rating.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![live](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-unsupervised-live.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
[![upstream](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/oxo-flow-community/oxo-flow-community.github.io/status/badges/oxo-flow-unsupervised-upstream.json&cacheSeconds=300)](https://oxo-flow-community.github.io/status/)
<!-- oxo-flow-badges:end -->

[![CI](https://github.com/oxo-flow-community/oxo-flow-unsupervised/actions/workflows/ci.yml/badge.svg)](https://github.com/oxo-flow-community/oxo-flow-unsupervised/actions/workflows/ci.yml)
[![License](https://img.shields.io/badge/license-Apache%202.0-blue.svg)](LICENSE)

> ⇄ Port of [`epigen/unsupervised_analysis`](https://github.com/epigen/unsupervised_analysis) @ `v4.0.2` — same tools and pinned versions; see [Porting notes and deviations](#porting-notes-and-deviations) and [Remaining exclusions](#remaining-exclusions-with-evidence) for the documented differences. Part of the [oxo-flow-community catalog](https://oxo-flow-community.github.io/).

Point this workflow at one or more omics matrices (each with a required
metadata/labels table) and it runs the full unsupervised-analysis path: PCA and
UMAP/densMAP embeddings (2D and 3D), distance matrices, hierarchical
clustering heatmaps, Leiden clustering across partition types and
resolutions, clustree analysis, external and internal cluster validation
with TOPSIS ranking, and static plus interactive visualizations. Every
result is written below `results/unsupervised_analysis/{sample}/` for
direct inspection or downstream use.

## Installation

### 1. Install oxo-flow

Tested with **oxo-flow v0.36.1**, which is the release pinned (with SHA-256)
in CI and in the install command below. This port declares
`min_version = 0.36.1` in `main.oxoflow`. The `report = "…"` caption
annotations on 28 rules need **>= 0.17.0** (the rule-captions report section);
older engines are not supported for this port.

Recommended — release binary (Linux x86_64):

```bash
curl -fL -o oxo-flow.tar.gz \
  https://github.com/Traitome/oxo-flow/releases/download/v0.36.1/oxo-flow-v0.36.1-x86_64-unknown-linux-gnu.tar.gz
echo "bd5bd067a211aea105c5c8ddb33ab4e17fa243f7a1b9669b13aed504775b158f  oxo-flow.tar.gz" | sha256sum -c -
tar xzf oxo-flow.tar.gz && sudo mv oxo-flow /usr/local/bin/
oxo-flow --version   # expect 0.36.1
```

Alternatively via conda:

```bash
conda install -c bioconda oxo-flow-cli
```

Note that the conda package may lag behind releases; verify
`oxo-flow --version` is >= 0.36.1. Binaries for other platforms are on the
[releases page](https://github.com/Traitome/oxo-flow/releases).

### 2. Get this workflow

```bash
git clone https://github.com/oxo-flow-community/oxo-flow-unsupervised.git
cd oxo-flow-unsupervised
```

### 3. Requirements

- **Reference data**: no genome, index, or reference files are needed — the
  inputs are the omics matrices themselves. For each sample provide a matrix
  CSV (`{config.data_dir}/{sample}_data.csv`) and a required labels/metadata
  CSV (`{config.data_dir}/{sample}_labels.csv`; the upstream `metadata`
  annotation field feeds clustering metadata, validation and plots), and list
  the sample in `[[sample_groups]]` (for your own data, edit that block in
  `main.oxoflow` — see [Running on your own data](#running-on-your-own-data)
  and [Input data contract](#input-data-contract)). The upstream-style
  `config/annotation.csv` points at the committed fixtures and is copied by
  `annot_export` as provenance; it does not drive the rule graph.
  Default inputs are real sklearn `digits` data (1797 samples x 64 features)
  committed under `test/fixtures/`, so the workflow runs out of the box.
- **Compute**: up to 2 CPUs and 32 GB RAM per rule (defaults `threads = 2`,
  `mem_mb = 32000`); 7 plotting rules use 8 GB. Lower limits are fine for the
  bundled digits dataset.
- **Tools**: conda environments with exact pinned closures. 60 of the 61 rules
  pin one of the 7 environments committed under `envs/`; each `envs/*.yaml`
  carries the exact linux-64 closure (all transitive packages pinned to
  `channel::name=version=build`) ported from upstream's
  `workflow/envs/*.linux-64.pin.txt` files (bundled beside the YAMLs).
  oxo-flow creates these with conda/mamba on first run, so a conda (or
  mamba/micromamba) installation is required. The remaining rule
  (`annot_export`, a file copy) needs no environment.

## Usage

```bash
# validate and preview the plan on the bundled "digits" demo fixture
oxo-flow validate main.oxoflow
oxo-flow dry-run main.oxoflow

# run the workflow for sample "digits" (the two plot_dimred_features_*
# rules are when-gated on config.plot_dimred_features, default false)
oxo-flow run main.oxoflow
```

To validate, lint, dry-run and execute the repository's test kit, run
`./test/run.sh` (see [Test](#test)).

Default inputs are real sklearn `digits` data (1797 samples x 64 features)
committed under `test/fixtures/`. The annotation file `config/annotation.csv`
mirrors the upstream columns (`name,data,metadata,samples_by_features`) with
`data`/`metadata` pointing at the committed fixture CSVs; the workflow itself
resolves inputs from `{config.data_dir}/{sample}_data.csv` and
`{config.data_dir}/{sample}_labels.csv` for the samples in `[[sample_groups]]`,
and `annot_export` copies the annotation file into
`results/unsupervised_analysis/configs/{project_name}_annot.csv` as
provenance (it does not drive the rule graph).

### Running on your own data

1. Put one matrix and one labels file per sample in a data directory (for
   example `data/sampleA_data.csv` and `data/sampleA_labels.csv`). The CSV
   layouts are described under [Input data contract](#input-data-contract).
2. Edit `[[sample_groups]]` in `main.oxoflow` to list your sample IDs. This
   declaration is the sample fan-out. It cannot be replaced by a scalar
   `[config]` override, but the declared set can be replaced from the command
   line with a samplesheet (`--samples @sheet.csv`, columns `name` and
   `samples`, sample IDs comma-separated in one cell) or by setting
   `[workflow] sample_groups_file = "sheet.csv"`:

   ```toml
   [[sample_groups]]
   name = "cohort"
   samples = ["sampleA", "sampleB"]
   ```

3. Edit `[config]` values as needed (or pass scalar overrides on the run
   command). The important ones for real data are `data_dir`, `result_path`,
   `project_name`, `samples_by_features`, `metadata_of_interest`, and — when
   enabling feature plots — `plot_dimred_features` / `features_to_plot`.
4. Update `config/annotation.csv` to match your samples for a faithful
   exported provenance file (optional for the run; it is only copied).
5. Validate and run:

   ```bash
   oxo-flow validate main.oxoflow
   oxo-flow dry-run main.oxoflow data_dir=data result_path=results
   oxo-flow run main.oxoflow data_dir=data result_path=results project_name=my_project
   ```

   Note: `validate` reads the paths configured in `[config]` and does not
   accept CLI overrides. After editing `[[sample_groups]]` in step 2, also set
   `data_dir = "data"` in `[config]` (step 3) so validate is clean; otherwise
   it exits 0 but warns about missing `test/fixtures/<sample>_*.csv` files.

Because `samples_by_features` is a single global `[config]` key (upstream read
it per annotation row), all samples in one run must use the same matrix
orientation. Keep the `digits` fixture files intact if you still want to run
the bundled demo or the test kit.

### Input data contract

Each `{sample}_data.csv` is read with the first column as row IDs
(`pandas.read_csv(..., index_col=0)`); all non-ID cells must be numeric.

| `samples_by_features` | Matrix layout | Observation IDs used for alignment |
|---|---|---|
| `1` (default) | Rows = observations/samples, columns = features; first column = sample IDs | Row IDs (first column) |
| `0` | Rows = features, columns = samples; first column = feature IDs; transposed internally | Column headers (sample IDs) |

The matching `{sample}_labels.csv` is also read with the first column as row
IDs and needs at least one metadata column. Its row IDs must match the
observation IDs in the matrix table above exactly; row order need not match
because the metadata-joining scripts align rows by observation ID and fail
closed on missing, duplicate, or empty IDs (and on extra IDs unless the
consumer documents a downsampled/pre-subsampled view). Metadata column names
must be valid identifiers without spaces.

Example (`samples_by_features = 1`):

```csv
# {sample}_data.csv
,feature1,feature2,feature3
sampleA,1.2,0.0,3.4
sampleB,0.5,2.1,1.0
```

```csv
# {sample}_labels.csv
,group,batch
sampleA,control,b1
sampleB,treated,b2
```

The first header cell is normally empty and the first column holds the row IDs
(the fixture files use that form). Example (`samples_by_features = 0`, without spaces after commas):

```csv
# {sample}_data.csv
,sampleA,sampleB
feature1,1.2,0.5
feature2,0.0,2.1
```

The same `{sample}_labels.csv` with `sampleA`/`sampleB` row IDs applies.
Do not add spaces after commas or around IDs: pandas preserves that
whitespace while R's `data.table::fread` trims it, producing cross-tool ID
mismatches.

Contract rules:

- `metadata_of_interest` (default `["target"]`) must name column(s) that
  exist in every `{sample}_labels.csv`; the PCA pairs plot and heatmap
  annotation use the **first** listed column, while `clustree_analysis_custom`
  and internal validation use **all** listed columns. Set it to your metadata
  columns (for example `["group"]`) or `[]`; an empty list falls back to the
  first metadata column for PCA/heatmap/internal validation (custom clustree
  then adds none). External validation (`validation_external`) ignores
  `metadata_of_interest` and compares every categorical metadata column.
- `features_to_plot` (default `[]`) holds feature column names from the matrix
  (post-orientation). The two `plot_dimred_features_*` rules run only when
  `plot_dimred_features = true`, but `prep_feature_plot` runs
  unconditionally and already validates the requested names against the
  matrix: unknown feature names fail closed even when the gate is off. When
  the gate is enabled every requested feature must exist in the matrix; an
  empty list uses the first 10 data columns.
- `samples_by_features` in `config/annotation.csv` is exported provenance only;
  the run reads the global `[config]` key.
- Use simple IDs (letters, digits, `_`, `.`) with no leading/trailing spaces or
  spaces after commas in CSV files. Python readers (`pandas.read_csv`) preserve
  whitespace, whereas R scripts read with `data.table::fread`, which trims it.
  `scripts/plot_pca.R` validates raw row IDs (rejecting missing, empty,
  duplicated IDs) before applying `make.names()` to data/metadata row names
  (and replaces `-` with `.` in metadata row names); `scripts/validation_external.py`
  and `scripts/plot_interactive.py` replace `-` with `.` when aligning metadata
  IDs. Every R metadata join (`plot_2d.R`, `clustree.R`, `validation_internal.R`,
  `plot_pca.R`, `plot_heatmap.R`) aligns rows by observation ID through
  `scripts/args.R` (`align_rows_by_id` / `align_rows_to_ids` /
  `align_cols_to_ids`), never positionally; `plot_heatmap.R` permits extra
  source rows because its distance matrices may be downsampled, and
  `validation_internal.R` permits extra source rows because its PCA input may
  be a pre-subsampled view of the full tables. All these scripts plus
  `validation_external.py` and `plot_interactive.py` fail closed when
  observation IDs do not match.

### Configuration

All upstream defaults are recorded in `[config]` in `main.oxoflow`. Keys that
drive rule paths/arguments can be overridden with
`oxo-flow run main.oxoflow key=value` (or `--arg key=value`):

| Key | Default | Upstream equivalent / meaning |
|---|---|---|
| `threads` / `mem_mb` | `2` / `32000` | `threads` / `mem`; recorded defaults only (actual limits come from `[defaults]` / `[rules.resources]`) |
| `project_name` | `digits` | `project_name`; names the exported annotation copy (`configs/{project_name}_annot.csv`) |
| `data_dir` | `test/fixtures` | annotation `data`/`metadata` columns; directory holding `{sample}_data.csv` and `{sample}_labels.csv` |
| `result_path` | `results` | `result_path` (upstream test default `.test/results/`); results land below `{result_path}/unsupervised_analysis/{sample}/` |
| `samples_by_features` | `1` | annotation `samples_by_features` column; `1` = rows are samples x feature columns, `0` = rows are features x sample columns (transposed on read); global for all samples |
| `pca_svd_solver` / `pca_n_components` | `auto` / `0.9` | `pca.svd_solver` / `pca.n_components`; float in (0, 1] = variance fraction, integer = number of PCs, or `mle` |
| `umap_metric` / `umap_n_neighbors` / `umap_min_dist` | `euclidean` / `15` / `0.1` | `umap.metrics[0]` / `umap.n_neighbors[0]` / `umap.min_dist[0]`; metric, integer neighbor count, minimum distance in [0, 1] |
| `umap_densmap` / `umap_connectivity` / `umap_diagnostics` | `1` / `1` / `1` | `umap.densmap` / `umap.connectivity` / `umap.diagnostics`; recorded switches only, the corresponding rules are always present |
| `heatmap_hclust_method` / `heatmap_n_observations` / `heatmap_n_features` | `complete` / `1` / `0.5` | `heatmap.hclust_methods[0]` / `heatmap.n_observations` / `heatmap.n_features`; linkage method; observation fraction/count (`1` = all); top-variance feature fraction/count (`0.5` = top 50%) |
| `leiden_n_iterations` | `2` | `leiden.n_iterations`; Leiden iterations |
| `clustree_count_filter` | `0` | `clustree.count_filter`; minimum node count filter |
| `clustree_prop_filter` | `0.1` | `clustree.prop_filter`; minimum node proportion filter |
| `clustree_layout` | `tree` | `clustree.layout`; tree layout name |
| `clustree_categorical_label_option` | `majority` | `clustree.categorical_label_option`; label aggregation for categorical metadata |
| `clustree_numerical_aggregation_option` | `mean` | `clustree.numerical_aggregation_option`; aggregation for numeric metadata |
| `sample_proportion` | `1` | `sample_proportion`; fraction (0, 1] of PCA rows sampled for internal validation (`1` = all rows, no subsampling) |
| `metadata_of_interest` | `["target"]` | `metadata_of_interest`; must name columns present in `{sample}_labels.csv`; first entry drives PCA pairs/heatmap annotation, all entries drive clustree custom/internal validation, and external validation compares every categorical metadata column |
| `features_to_plot` | `[]` | `features_to_plot`; feature names to plot when `plot_dimred_features` is true (must exist in the matrix; `prep_feature_plot` validates them on every run, even when the gate is off); empty list uses first 10 data columns |
| `plot_dimred_features` | `false` | port switch replacing upstream gate `len(features_to_plot) > 0` (see porting note 7); when true the two feature-plot rules run regardless of `features_to_plot` (empty list uses first 10 data columns); default false |
| `coord_fixed` / `scatterplot2d_size` / `scatterplot2d_alpha` | `0` / `1` / `1` | `coord_fixed` / `scatterplot2d.size` / `scatterplot2d.alpha`; plot aspect lock (0/1), point size, point alpha |

Some upstream keys in the table are recorded for fidelity but are fixed in
this port and are **not** read by rule commands: `threads`/`mem_mb` apply via
`[defaults]` (and per-rule `[rules.resources]`); `umap_densmap`,
`umap_connectivity` and `umap_diagnostics` name the upstream switches whose
rule sets are always present as explicit rules (see porting notes 2 and 5).
Change resources or remove rules in `main.oxoflow` to alter them.

Leiden clustering consumes the single UMAP kNN graph built by this port, so
its graph metric and neighbor count are `umap_metric` / `umap_n_neighbors`
(upstream requires Leiden graph parameters to be a subset of the UMAP graph
parameters). There are no separate `leiden_metric` / `leiden_n_neighbors`
configuration keys.

`metadata_of_interest` follows the upstream contract: the PCA pairs plot and
the ComplexHeatmap annotation use the **first** listed metadata column (the
plot scripts print a notice if additional entries are ignored), while
`clustree_analysis_custom` and the internal cluster-validation rules use
**all** listed columns as additional categorical clusterings. The 2D
metadata scatter plots always render every column of the metadata table.
An empty list falls back to the first metadata column for the PCA pairs plot,
heatmap annotation and internal validation; `clustree_analysis_custom` then
adds no metadata columns (upstream skips that plot when the list is empty).
External validation (`validation_external`) ignores `metadata_of_interest` and
compares every categorical metadata column.

### Outputs

Per-sample outputs are written below
`{config.result_path}/unsupervised_analysis/{sample}/`; shared exports
(`configs/`, `envs/`) sit directly under
`{config.result_path}/unsupervised_analysis/`:

| Path | Content | Default vs gated |
|---|---|---|
| `{sample}/PCA/` | PCA object, transformed data, loadings, variance, axes, diagnostics and metadata/clustering/interactive plots | default |
| `{sample}/UMAP/`, `{sample}/densMAP/` | embedding objects, data, axes, diagnostics, connectivity, metadata/clustering/interactive plots | default |
| `{sample}/Heatmap/` | observation/feature distance matrices and heatmap PNGs | default |
| `{sample}/Leiden/` | per-parameter clustering CSVs and aggregated `Leiden_clusterings.csv` | default |
| `{sample}/clustree/` | clustree PNGs (`default.png`, `custom.png`) and per-metadata plots under `metadata/` | default (custom adds no metadata columns when `metadata_of_interest` is empty) |
| `{sample}/cluster_validation/` | external/internal index CSVs, TOPSIS-ranked `internal_indices_ranked.csv`, index heatmaps under `plots/` | default |
| `{sample}/metadata_features.csv` | matrix feature-column subset for feature plots (requested `features_to_plot` or the first 10 data columns) | default |
| `{sample}/metadata_clusterings.csv` | per-observation Leiden clustering columns only (no metadata columns appended) | default |
| `configs/{project_name}_annot.csv` | exported annotation file (copy of `config/annotation.csv`) | default |
| `envs/*.yaml` | resolved conda environment snapshots (`conda env export` per env, 7 files) | default |
| `{sample}/PCA/plots/.../features`, `{sample}/UMAP/plots/.../features` | per-feature dimension-reduction scatter plots | only when `plot_dimred_features = true`; an empty `features_to_plot` defaults to the first 10 data columns |

**How to inspect results / QC.** Start with the tables rather than the images:

1. `{sample}/metadata_clusterings.csv` — one row per observation with every
   Leiden clustering column only (metadata is never appended); check row count
   and IDs match your input matrix.
2. `{sample}/Leiden/Leiden_clusterings.csv` — the full set of Leiden
   partition-type/resolution clusterings (clustering columns only, identical
   in content to `metadata_clusterings.csv`; metadata is joined in memory only
   by plotting/validation rules, never written into either CSV).
3. `{sample}/cluster_validation/internal_indices_ranked.csv` — TOPSIS ranking
   of the six internal indices (Silhouette, Calinski-Harabasz, Dunn, C-index,
   Davies-Bouldin, BIC); the top-ranked rows indicate the most internally
   consistent clustering. `external_index_*.csv` compare clusterings against
   each categorical metadata column using AMI, ARI, FMI, Homogeneity,
   Completeness and V.
4. `{sample}/PCA/PCA_*_var.csv` holds the explained-variance ratio per PC
   (one value per component) and `{sample}/PCA/*_axes.csv` the per-PC plot
   axis labels (`PC<n> (<pct>%)`); the `UMAP`/`densMAP` `*_axes.csv` files
   hold their coordinate-axis labels. `UMAP/..._data.csv` and
   `densMAP/..._data.csv` hold coordinates.
5. Open the plots: `PCA/plots`, `UMAP/plots`, `densMAP/plots`, `Heatmap/plots`,
   `clustree/default.png` / `custom.png`, and
   `cluster_validation/plots/{external,internal}`.

A healthy default run plans 59 of the 61 rules (the two
`plot_dimred_features_*` rules are skipped until enabled), writes non-empty
clustering/validation CSVs and plots, seven `envs/*.yaml` snapshots, and the
annotation copy. Enable `plot_dimred_features = true` to run all 61 rules;
with the default empty `features_to_plot`, the two feature-plot rules use the
first 10 data columns.

## Source

Ported from **[epigen/unsupervised_analysis](https://github.com/epigen/unsupervised_analysis)**
(Snakemake), version `v4.0.2`, commit
`4da72e9e8792ecdfa474a67c17b3f9b564eb462e`, upstream license MIT. Created
2026-08-15; this workflow may lag behind upstream releases. See `NOTICE.md`
for the full upstream attribution and license.

## Fidelity

Upstream rules and how each is ported (61 ported rules; every analysis step
of the default-parameter path is executed, none are stubbed):

| Upstream rule | Port | Notes |
|---|---|---|
| `pca` | `pca` | same script; snakemake object replaced by CLI args |
| `umap_graph` | `umap_graph` | knn-graph for the default metric/neighbors |
| `umap_embed` | `umap_embed_2d`, `umap_embed_3d` | parameter-list fan-out (n_components 2/3) becomes explicit rules |
| `densmap_embed` | `densmap_embed_2d`, `densmap_embed_3d` | same fan-out |
| `distance_matrix` | `distance_matrix_{observations,features}_{correlation,cosine}` (4) | wildcard fan-out ({type} x {metric}) becomes explicit rules |
| `prep_feature_plot` | `prep_feature_plot` | runs always (upstream always computes it) |
| `leiden_cluster` | `leiden_RBConfigurationVertexPartition_{0.5,1,1.5,2,4}`, `leiden_ModularityVertexPartition_NA` (6) | partition_types x resolutions fan-out becomes explicit rules; graph always taken from the precomputed UMAP knn-graph |
| `aggregate_clustering_results` | `aggregate_clustering_results` | upstream `run:` block ported to `scripts/aggregate_clustering.py` (input[0] metadata unused upstream, mirrored) |
| `aggregate_all_clustering_results` | `aggregate_all_clustering_results` | `run:` block ported to `scripts/aggregate_all_clustering.py` |
| `plot_dimred_features` | `plot_dimred_features_{pca,umap}` (2) | method fan-out (upstream appends "features" content only for PCA and UMAP); gated on `config.plot_dimred_features` — see porting note 7 |
| `plot_dimred_metadata` | `plot_dimred_metadata_{pca,umap,densmap}` (3) | method fan-out; 2D only (upstream default n_components 2) |
| `plot_dimred_clustering` | `plot_dimred_clustering_{pca,umap,densmap}` (3) | same |
| `plot_pca_diagnostics` | `plot_pca_diagnostics` | variance/pairs/loadings/lollipop PNGs, mem 8000M |
| `plot_umap_diagnostics` | `plot_umap_diagnostics_{umap,densmap}` (2) | mem 32000M (upstream) |
| `plot_umap_connectivity` | `plot_umap_connectivity_{umap,densmap}` (2) | mem 32000M ([defaults]) |
| `plot_dimred_interactive` | `plot_dimred_interactive_{pca,umap,densmap}_{2d,3d}` (6) | n_components fan-out; mem 8000M |
| `plot_heatmap` | `plot_heatmap_{correlation,cosine}` (2) | metric fan-out; hclust method from default list |
| `clustree_analysis` | `clustree_analysis_default`, `clustree_analysis_custom` (2) | content fan-out |
| `clustree_analysis_metadata` | `clustree_analysis_metadata` | directory output of per-metadata PNGs |
| `validation_external` | `validation_external` | all 6 indices (AMI, ARI, FMI, Homogeneity, Completeness, V) in one rule, 6 outputs |
| `validation_internal` | `validation_internal_{Silhouette,Calinski_Harabasz,Dunn,C_index,Davies_Bouldin,BIC}` (6) | index fan-out; mem 2x (upstream) |
| `aggregate_rank_internal` | `aggregate_rank_internal` | TOPSIS ranking of the 6 internal indices |
| `plot_indices` | `plot_indices_external`, `plot_indices_internal` (2) | type fan-out; external = 6 heatmaps, internal = 1 ranked heatmap |
| `annot_export` | `annot_export` | `cp {input} {output}` |
| `env_export` (7) | `env_export_{umap_leiden,clusterCrit,clustree,ComplexHeatmap,ggplot,plotly,pymcdm}` (7) | resolved-env snapshot: oxo-flow runs each rule inside its pinned env via `conda run`, so `conda env export -p "$CONDA_PREFIX"` exports the ANALYSIS env (mamba fallback; mem 1000M like upstream) |
| `config_export` | **not ported** | see "Remaining exclusions" below |
| `report/` generation | **captions ported** | per-rule captions as `report = "…"` annotations; book form not ported — see "Remaining exclusions" below |

### Porting notes and deviations

1. **Annotation mapping**: the upstream annotation CSV's `data`/`metadata`
   columns become `{config.data_dir}/{sample}_data.csv` and
   `{config.data_dir}/{sample}_labels.csv`; `samples_by_features` is a global
   config key (upstream reads it per sample).
2. **Parameter-list fan-out**: upstream wildcards over parameter lists
   (UMAP/densMAP n_components, distance-matrix metric/type, Leiden
   partition_type/resolution, heatmap metric, clustree content, internal
   index) have no oxo-flow engine equivalent, so each default combination is
   an explicit rule whose name and paths embed the combination. Changing a
   listed parameter (e.g. adding a UMAP metric) requires adding rules.
   Upstream's boolean switch flags (`umap.densmap`, `umap.connectivity`,
   `umap.diagnostics`) likewise become the explicit set of densMAP /
   connectivity / diagnostics rules; the recorded `umap_*` config keys do not
   gate them.
3. **Snakemake runtime object**: all scripts read their inputs/outputs/params
   as CLI arguments instead of the `snakemake` global. The analysis logic
   follows upstream with small robustness and determinism fixes documented in
   notes 8-14: metadata-list parsing and empty-list guards in the R scripts
   (note 8), locale-independent deterministic sampling in
   `validation_internal.R` (note 9), TOPSIS column validation/alignment in
   `mcdm_topsis.py` (note 10), string-name aggregation resolution in
   `clustree.R` (note 11), fuzzy-connectivity kNN graph construction in
   `leiden_cluster.py` (note 12), non-finite-index/directory-output handling
   (note 13), and fail-closed observation-ID alignment plus the executed
   feature-gate test (note 14). R scripts share `scripts/args.R` for `--flag
   value` parsing.
4. **Aggregation rules**: upstream `run:` blocks were ported to Python
   scripts with identical logic. All three per-sample aggregation rules
   (`aggregate_clustering_results`, `aggregate_all_clustering_results`,
   `aggregate_rank_internal`) declare their inputs with the rule's own
   `{sample}` wildcard in `input`; no `expand_inputs` variable binding is
   used, so each sample instance reads only that sample's files (an explicit
   `variables = { sample = "config.samples_list" }` override would fan every
   instance over all samples and mix rows/columns across samples).
5. **Memory/threads**: upstream `mem: 32000` / `threads: 2` defaults become
   `[defaults]`; per-rule overrides match upstream (pca diagnostics and
   interactive plots 8000M, internal validation 2x). The `threads`/`mem_mb`
   `[config]` keys are recorded defaults only and are not substituted into
   rule resources; edit `[defaults]` / `[rules.resources]` to change limits.
6. **Environment**: each rule pins the same conda environment as upstream
   (7 environments under `envs/`). The environment YAMLs carry the exact
   linux-64 package closure from upstream's bundled
   `workflow/envs/<name>.linux-64.pin.txt` files (every transitive package is
   pinned to `channel::name=version=build`; those pin files are committed
   alongside the YAMLs for provenance). `test/check_static.py` verifies
   that each YAML matches its pin file exactly and rejects unpinned
   dependencies; the exact closure removes unpinned solve drift.
7. **Boolean gate instead of list gate**: upstream runs `plot_dimred_features`
   only when `len(features_to_plot) > 0`; the oxo-flow `when` evaluator
   compares scalar config values (booleans, numbers, strings), not arrays, so
   the port carries the gate on `config.plot_dimred_features` (default
   `false`, matching the upstream default of an empty `features_to_plot`).
   Enable it with `plot_dimred_features = true`; the gate does not depend on
   `features_to_plot` being non-empty, and an empty list retains the upstream
   default of using the first 10 data columns. The script accepts both the
   engine's space-separated list rendering and comma-separated values,
   preserves the requested order, and fails closed if any requested feature is
   absent from the matrix.
8. **List-valued CLI parameters**: oxo-flow renders list config values as
   space-separated tokens. `scripts/args.R` collects all values after a flag
   (and also accepts comma-separated values), so multi-column
   `metadata_of_interest` / `custom_metadata` lists reach the R scripts
   intact. Per upstream semantics, the PCA pairs plot and heatmap annotation
   consume only the first entry (the scripts report ignored entries instead
   of dropping them silently); clustree custom and internal validation use
   every entry.
9. **Internal validation sampling**: with the default
   `sample_proportion = 1` all PCA rows are used (no permutation). For
   subsampling, `ceiling(sample_proportion * nrow)` rows are selected after
   ordering rows by row name with `order(..., method = "radix")` (R >= 3.3.0;
   bytewise C-locale order, independent of the host collation—unlike the
   default `order()`, which follows `LC_COLLATE` and reorders mixed-case
   names), using `set.seed(42)` immediately before selection and an
   explicitly pinned RNG (`Mersenne-Twister` / `Inversion` / `Rejection`,
   R >= 3.6). The subset is therefore reproducible across runs and
   independent of input row order and locale on R >= 3.6.
10. **TOPSIS index types**: `aggregate_rank_internal` validates that the
    inputs contain exactly the six internal indices and derives the
    benefit/cost types by column name (Silhouette, Calinski_Harabasz, Dunn =
    benefit; C_index, Davies_Bouldin, BIC = cost), matching the upstream
    vector `[1, 1, 1, -1, -1, -1]`. Reordered inputs are aligned to the
    canonical order; missing, unknown or duplicate columns fail closed.
    Rows containing NaN or `±Inf` are dropped with a stderr warning before
    min-max TOPSIS normalization (see note 13).
11. **clustree aggregation functions**: `node_colour_aggr` /
    `node_label_aggr` are passed as function names (upstream verbatim).
    Pinned `r-clustree=0.5.0` resolves these names with `match.fun` from the
    script's top-level `numerical_aggregation` / `categorical_labeler`
    functions; runtime tests generate numeric- and categorical-metadata
    clustree plots to verify the strings resolve.
12. **Leiden connectivity graph**: upstream's precomputed kNN branch passed
    `knn_dists` directly to Leiden as edge weights, so farther neighbors had
    larger weights than closer ones. `leiden_cluster.py` now builds the UMAP
    fuzzy-simplicial connectivities (`fuzzy_simplicial_set` with the same
    `set_op_mix_ratio=1.0` / `local_connectivity=1.0` settings as UMAP's
    small-data `graph_`) from the precomputed kNN distances, deduplicates the
    symmetric edge list and passes similarity weights (closer neighbors =
    stronger edges) to Leiden. `knn_to_adj` keeps the explicit source-row
    handling and fails closed on malformed shapes/indices/negative weights.
13. **Non-finite internal indices and directory outputs**: single-cluster BIC
    is undefined, so `validation_internal.R` emits `NA` (not `Inf`);
    `mcdm_topsis.py` drops rows containing any NaN/`±Inf` index with a stderr
    warning before TOPSIS and fails closed if no complete finite row remains.
    Directory-valued plot outputs are cleared/recreated through
    `reset_output_dir()` in `scripts/args.R` so reruns with changed
    metadata/panels cannot leave stale PNGs.
14. **Fail-closed observation-ID alignment and executed feature gate**: R
    metadata joins (`plot_2d.R`, `clustree.R`, `validation_internal.R`,
    `plot_pca.R`, `plot_heatmap.R`) align rows by observation ID through
    `scripts/args.R` (`align_rows_by_id` / `align_rows_to_ids` /
    `align_cols_to_ids`) instead of positional `cbind`/indexing, and fail
    closed on missing, duplicate, or empty IDs (extra rows are permitted only
    for the documented downsampled/pre-subsampled consumers); `plot_pca.R`
    additionally validates raw rownames before `make.names()` so an empty ID
    cannot be rewritten to `"X"` and silently aligned. Runtime tests execute
    `plot_2d.R`, `clustree.R`, `validation_internal.R`, and `plot_pca.R`,
    verifying that reversed metadata row order gives byte-identical plot output
    and identical internal-index values while a positional value swap
    changes them, and that missing, extra, duplicate, or raw-empty IDs fail
    closed. `plot_heatmap.R`
    is guarded by the static alignment contract and the shared helper tests
    (full ComplexHeatmap scan-edge rendering is not run in CI). Static-contract
    mutations ensure the alignment calls cannot be silently removed, moved
    after a join, or have an absent ordering marker ignored. The two
    `plot_dimred_features_*` rules are exercised end-to-end by
    `test/test_feature_gate_engine.py`: the default
    `plot_dimred_features=false` run skips both rules, and an enabled run
    executes both rule blocks from `main.oxoflow` through the engine and
    `scripts/plot_2d.R` to their declared directory outputs (10 PNGs each for
    the default first-10-column fallback). The <11-observation early-exit branch
    of `scripts/umap_graph.py` (zero-byte sentinel without calling
    `nearest_neighbors`) and the 11-observation boundary are executed with a
    stubbed `umap` module.

### Remaining exclusions (with evidence)

1. **`config_export`** — upstream dumps the effective in-memory Snakemake
   config to `results/configs/{project}_config.yaml`. In oxo-flow the config
   IS the committed `[config]` table of `main.oxoflow` (there is no external
   runtime config object), and the effective config is introspectable at any
   time with `oxo-flow config show` / `oxo-flow config get <key>` (resolved
   values after CLI overrides). A dump rule would have to enumerate every key as a
   `{config.x}` placeholder — duplicating `[config]` while drifting whenever
   a key is added or renamed. The sibling `annot_export` IS ported because
   the annotation CSV is external data, not the workflow's own declaration.
2. **`report/` generation (book form)** — the Snakemake report book is an HTML
   aggregation of rule outputs carrying per-artifact metadata (captions from
   `workflow/report/*.rst`, categories, subcategories, labels) attached
   through `report(...)` output wrappers. The **captions are ported**: the 28
   rules upstream wraps in `report(...)` (dimred/heatmap/clustree/indices
   plots, PCA/UMAP diagnostics and connectivity, 7 `env_export` snapshots,
   `annot_export`) carry a `report = "…"` annotation with the upstream .rst
   caption inlined (rendered by the engine rule-captions report section,
   needs oxo-flow >= 0.17.0; older engines ignore the key). The **book form**
   (self-contained HTML aggregation with figures embedded and
   categories/subcategories/labels — static text only, the engine does not
   interpolate wildcards) and the workflow-level `report:` directive
   (`workflow/report/workflow.rst`) are Snakemake-specific reporting
   infrastructure, not analysis logic; the engine-native `oxo-flow report`
   (html/md/pdf) renders execution state (rule status, timings, provenance)
   and the rule captions natively. All underlying artifact outputs are
   produced by the ported rules.

## Test

```bash
bash test/run.sh
```

Runs `oxo-flow validate`, `lint`, default/gated/overridden `dry-run`s, a
debug check that no literal wildcards survive expansion, the offline
regression checks in `test/check_static.py` (metadata/scope, README config
table, rule structure, script CLI flags, env pins, digits fixture truth), and
the behavioral regression tests in `test/test_behavioral_fixes.py` (TOPSIS index
type validation and numeric ranking, kNN adjacency source rows, R list-argument
parsing, deterministic internal-validation sampling, metadata-column
contracts, fail-closed observation-ID alignment runtime/fail-closed tests for
`plot_2d.R`/`clustree.R`/`validation_internal.R`/`plot_pca.R`, the small-data
`umap_graph.py` sentinel boundary, clustree aggregation functions, and CI
engine pinning), and the
scientific-numerics regression tests in `test/test_numerics_fixes.py`
(fuzzy-connectivity Leiden weights, feature-list parsing/order/fail-closed
behavior, single-cluster BIC/TOPSIS non-finite handling, exact environment
closures, output-directory cleanup, and docs contracts), and the multi-sample
per-sample aggregation tests in `test/test_multi_sample.py` (two-sample
`oxo-flow debug` dependency isolation for every per-sample rule, executed
script checks on two synthetic samples asserting per-sample rows/columns/
values with no duplicates, and the duplicate-column failure when cross-sample
inputs are mixed), and the feature-gate branch execution tests in
`test/test_feature_gate_engine.py` (real engine runs with
`plot_dimred_features=false` and `true`, asserting both gated rules are
skipped when off and produce their declared per-feature directory outputs
when on), and must exit 0. Tests that need the pinned scientific
runtimes (numpy/scipy/pandas/pymcdm and R packages) skip with a clear message
when those are not on the default path, so run them with the matching
environments to execute every optional test. CI installs the pinned Python
deps and the R test closure — Ubuntu apt packages (`r-base-core`,
`r-base-dev` for gfortran, `r-cran-ggplot2`, `r-cran-patchwork`,
`r-cran-data.table`, `r-cran-ggally`, and clustree's dependency closure) plus source installs
of `clustree` 0.5.1 and `clusterCrit` 1.3.0 from the dated Posit Package
Manager CRAN snapshot 2025-12-01 (SHA-256 verified, with `packageVersion` and
`library()` assertions; these are the maintenance releases newer than the
workflow env pins 0.5.0/1.2.8 because Ubuntu 26.04 apt ships ggplot2 4.0.2
and clusterCrit 1.2.8 does not compile with Ubuntu's default
`-Werror=format-security` flag) — and runs with `OXOFLOW_STRICT_TEST_DEPS=1`:
the R-gated tests fail instead of skipping and `test/run.sh` rejects any skip
summary, so CI executes all four test suites with zero skips.
Local runs without those runtimes keep skipping honestly with their explicit
reasons.

## License

Apache-2.0 (this port), upstream MIT — see `NOTICE.md` and `LICENSE.upstream`.
