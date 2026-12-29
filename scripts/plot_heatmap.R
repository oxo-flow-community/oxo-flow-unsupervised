#### load libraries
library("ComplexHeatmap")
library("circlize")
library("RColorBrewer")
library("data.table")
library("fastcluster")
# library("dendsort")

#### port adaptation: read CLI arguments (upstream: snakemake object)
all_args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(sub("^--file=", "", all_args[grepl("^--file=", all_args)][1]))
source(file.path(script_dir, "args.R"))
args <- commandArgs(trailingOnly = TRUE)

### configurations
set.seed(42)
ht_opt(fast_hclust = TRUE)

# inputs
data_path <- get_arg(args, "--data")
metadata_path <- get_arg(args, "--metadata")
observations_distance_path <- get_arg(args, "--obs-dist")
features_distance_path <- get_arg(args, "--feat-dist")

# output
plot_path <- get_arg(args, "--out")

# parameters
samples_by_features <- as.integer(get_arg(args, "--samples-by-features"))
metric <- get_arg(args, "--metric")
cluster_method <- get_arg(args, "--hclust-method")
metadata_col <- resolve_single_metadata_col(
  args, "--metadata-of-interest", "ComplexHeatmap annotation"
)

### load data
data <- data.frame(fread(file.path(data_path), header = TRUE), row.names = 1)
metadata <- data.frame(fread(file.path(metadata_path), header = TRUE), row.names = 1)
observations_distance <- fread(file.path(observations_distance_path), header = TRUE)
features_distance <- fread(file.path(features_distance_path), header = TRUE)

### prepare distance matrices
# Remove rownames and convert to matrix
observations_distance <- as.matrix(observations_distance[, -1, with = FALSE])
features_distance <- as.matrix(features_distance[, -1, with = FALSE])
# add rownames
rownames(observations_distance) <- colnames(observations_distance)
rownames(features_distance) <- colnames(features_distance)

# check and fix orientation
if (samples_by_features == 0) {
  data <- t(data)
}

# filter/align data and metadata to the distance-matrix IDs (fails closed on
# missing IDs; extra observations/features are the legitimate downsample case)
obs_ids <- colnames(observations_distance)
feat_ids <- colnames(features_distance)
data <- align_rows_to_ids(obs_ids, data, "observation distance matrix", "data",
                          allow_extra = TRUE)
data <- align_cols_to_ids(feat_ids, data, "feature distance matrix", "data",
                          allow_extra = TRUE)
metadata <- align_rows_to_ids(
  obs_ids, metadata, "observation distance matrix", "metadata",
  allow_extra = TRUE
)

# scale data
data <- scale(data)

# remove complete NA columns & replace remaining NA values
data <- data[, colSums(is.na(data)) < nrow(data)]
data[is.na(data)] <- 0

# filter by data
observations_distance <- observations_distance[rownames(data), rownames(data)]
features_distance <- features_distance[colnames(data), colnames(data)]
# Check for NaN values and replace them with a large number
observations_distance[is.na(observations_distance)] <- max(observations_distance, na.rm = TRUE) * 10
features_distance[is.na(features_distance)] <- max(features_distance, na.rm = TRUE) * 10
# Ensure the matrices are interpreted as distance matrices
observations_distance <- as.dist(observations_distance)
features_distance <- as.dist(features_distance)

# prepare metadata
if (is.null(metadata_col)) { #|!(metadata_col %in% colnames(metadata))){
  metadata_col <- colnames(metadata)[1]
}

# check if metadata column is only NA and switch to the first that is not
if (all(is.na(metadata[[metadata_col]]))) {
  for (col in colnames(metadata)) {
    if (all(is.na(metadata[[col]]))) {
      next
    } else {
      metadata_col <- col
      break
    }
  }
}

if (is.numeric(metadata[[metadata_col]]) & length(unique(metadata[[metadata_col]])) <= 25) {
  if (all(metadata[[metadata_col]] == round(metadata[[metadata_col]]))) {
    metadata[metadata_col] <- as.factor(metadata[[metadata_col]])
  }
}
# if a metadata class is empty ("") fill with "unknown"
if (!any(is.na(metadata[[metadata_col]]))) {
  if (any(metadata[[metadata_col]] == "")) {
    metadata[metadata[[metadata_col]] == "", metadata_col] <- "unknown"
  }
}

# replace NA values
if (any(is.na(metadata[[metadata_col]]))) {
  if (is.numeric(metadata[[metadata_col]])) {
    metadata[is.na(metadata[[metadata_col]]), metadata_col] <- 0
  } else {
    metadata[is.na(metadata[[metadata_col]]), metadata_col] <- "NA"
  }
}

# perform hierarchical clustering of prpared observation and feature distance matrices using fastcluster
obs_hc <- fastcluster::hclust(observations_distance, method = cluster_method)
feat_hc <- fastcluster::hclust(features_distance, method = cluster_method)
# Convert to dendrograms
obs_dend <- as.dendrogram(obs_hc)
feat_dend <- as.dendrogram(feat_hc)

# plot specifications

# make colors for values
limit <- ceiling(max(abs(quantile(data, c(0.01, 0.99)))))
col_fun <- colorRamp2(c(-limit, 0, limit), c("blue", "white", "red"))

randomColor <- function() {
  paste0("#", paste0(sample(c(0:9, letters[1:6]), size = 6, replace = TRUE), collapse = ""))
}

# make color mapping
if (is.numeric(metadata[[metadata_col]])) {
  # check if divergent or sequential?
  row_annot <- HeatmapAnnotation(df = metadata[, metadata_col, drop = FALSE], which = "row")
} else {
  n_cat <- length(unique(metadata[[metadata_col]]))
  qual_col_pals <- brewer.pal.info[brewer.pal.info$category == "qual", ]
  all_brewer_colors <- unique(unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals))))
  if (n_cat <= length(all_brewer_colors)) {
    # get nice colors
    colors <- sample(all_brewer_colors, n_cat)
  } else {
    # too many groups, get random colors
    colors <- replicate(n_cat, randomColor())
  }
  names(colors) <- unique(metadata[[metadata_col]])
  colors_list <- list()
  colors_list[[metadata_col]] <- colors # put here the mapped colors

  row_annot <- HeatmapAnnotation(df = metadata[, metadata_col, drop = FALSE], which = "row", col = colors_list)
}


# limit labeling to 100 in each dim for readability
show_row_names <- ifelse(nrow(data) > 100, FALSE, TRUE)
show_column_names <- ifelse(ncol(data) > 100, FALSE, TRUE)

# # alternative way to: determine distance, hierarchical clustering and order dendrograms
# # would be used in the parameters cluster_rows=row_dend and cluster_columns=col_dend as arguments
# if(metric %in% c("euclidean", "maximum", "manhattan", "canberra", "binary", "minkowski")){
#     row_dend <- dendsort(hclust(dist(data, method=metric), method=cluster_method))
#     col_dend <- dendsort(hclust(dist(t(data), method=metric), method=cluster_method))
# } else if(metric %in% c("pearson", "spearman", "kendall")){
#     #rows
#     row_data <- cor(t(data), method = metric)
#     row_data[] <- sapply(row_data, function(x) 1-abs(x))
#     row_data <- as.dist(row_data)
#     row_dend <- dendsort(hclust(row_data, method=cluster_method))

#     #cols
#     col_data <- cor(data, method = metric)
#     col_data[] <- sapply(col_data, function(x) 1-abs(x))
#     col_data <- as.dist(col_data)
#     col_dend <- dendsort(hclust(col_data, method=cluster_method))
# } else {
#     print(paste0("metric not supported: ", metric))
# }

### make & save heatmap
# options(repr.plot.width=10, repr.plot.height=10)
png(filename = plot_path, width = 20, height = 20, units = "in", res = 300)

Heatmap(data,
  name = "z-scores",
  column_title = paste0("Heatmap of data scaled by features (z-scores), hierarchically clustered using method ", cluster_method, " with distance metric ", metric, ", and colorscape limited to the top percentiles."),
  col = col_fun,
  left_annotation = row_annot,
  show_row_names = show_row_names,
  show_column_names = show_column_names,
  cluster_rows = as.dendrogram(obs_hc),
  cluster_columns = as.dendrogram(feat_hc),
  #         clustering_distance_rows = metric,
  #         clustering_method_rows = cluster_method,
  #         clustering_distance_columns = metric,
  #         clustering_method_columns = cluster_method,
  row_dend_reorder = TRUE,
  column_dend_reorder = TRUE,
  use_raster = TRUE,
  raster_quality = 9
)

dev.off()
