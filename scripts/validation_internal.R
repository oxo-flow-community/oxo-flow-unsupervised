#### load all clustering results and metadata and determine internal cluster indices ####

#### load libraries
library("clusterCrit")
library("stats")
library("data.table")
# Pin the RNG algorithm explicitly so sampling is reproducible independent of
# R defaults/profiles and across R >= 3.6 (Mersenne-Twister + Rejection).
if (getRversion() >= "3.6.0") {
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
} else {
  RNGkind(kind = "Mersenne-Twister", normal.kind = "Inversion")
}
set.seed(42)

#### port adaptation: read CLI arguments (upstream: snakemake object)
all_args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(sub("^--file=", "", all_args[grepl("^--file=", all_args)][1]))
source(file.path(script_dir, "args.R"))
args <- commandArgs(trailingOnly = TRUE)

# helper function for BIC calculation
do_BIC <- function(x) {
  # Check if there are at least two unique values in the column
  if (length(unique(x)) < 2) {
    # A single-cluster BIC is undefined. Return NA (not Inf): downstream
    # TOPSIS cannot normalise Inf and drops incomplete rows explicitly.
    return(NA_real_)
  } else {
    # Perform BIC calculation if there are two or more unique values
    return(BIC(lm(data_mtx[, i] ~ as.factor(x))))
  }
}

# Deterministic row selection for internal-index computation.
# Upstream samples rows with sample() after set.seed(42). Rows are ordered by
# rowname before sampling using method = "radix" (R >= 3.3.0; bytewise,
# C-locale order independent of the host collation), so the selected subset
# does not depend on input CSV row ordering or the locale; sample_proportion
# >= 1 keeps all rows in input order (no permutation). The caller seeds the
# RNG with an explicitly pinned algorithm.
select_data_rows <- function(data_mtx, sample_proportion) {
  n_rows <- nrow(data_mtx)
  n_keep <- ceiling(sample_proportion * n_rows)
  if (n_keep >= n_rows) {
    return(seq_len(n_rows))
  }
  if (n_keep <= 0) {
    return(integer(0))
  }
  row_order <- if (is.null(rownames(data_mtx))) {
    seq_len(n_rows)
  } else {
    order(rownames(data_mtx), method = "radix")
  }
  sampled_positions <- sample.int(n_rows, n_keep, replace = FALSE)
  row_order[sampled_positions]
}

### configurations

# input
metadata_path <- get_arg(args, "--metadata")
clusterings_path <- get_arg(args, "--clusterings")
pca_path <- get_arg(args, "--pca")
pca_var_path <- get_arg(args, "--pca-var")

# output
result_path <- get_arg(args, "--out")

# parameters
internal_index <- as.character(get_arg(args, "--internal-index")) # "Silhouette"
sample_proportion <- as.numeric(get_arg(args, "--sample-proportion")) # 0.1
metadata_of_interest <- unlist(get_arg_list(args, "--metadata-of-interest"))

### load data
metadata <- data.frame(fread(file.path(metadata_path), header = TRUE), row.names = 1)
clusterings <- data.frame(fread(file.path(clusterings_path), header = TRUE), row.names = 1)
pca_var <- data.frame(fread(file.path(pca_var_path), header = TRUE), row.names = 1)
pca <- data.frame(fread(file.path(pca_path), header = TRUE), row.names = 1)

# align clusterings and metadata to the PCA observation IDs (fails closed on
# missing/duplicate IDs; never join positionally). Extra source rows are
# allowed because the PCA input may legitimately be a pre-subsampled view of
# the full clusterings/metadata tables.
clusterings <- align_rows_by_id(pca, clusterings, "PCA data", "clusterings",
                                allow_extra = TRUE)
metadata <- align_rows_by_id(pca, metadata, "PCA data", "metadata",
                             allow_extra = TRUE)

### USED BEFORE when PCA was not configurable
# # load PCs that explain >90% of the variance in the data
# # Find the first row where the cumulative sum is greater than 0.9
# cumulative_sum <- cumsum(pca_var[,1])
# PCn <- which(cumulative_sum > 0.9)[1]
# # Get the column classes of the full dataframe, select cols to load and set classes of the columns not to load to "NULL"
# full_classes <- sapply(read.csv(file.path(pca_path), nrows = 1), class)
# cols_to_load <- names(full_classes)[1:PCn+1]
# classes <- ifelse(names(full_classes) %in% c("sample_name", cols_to_load), full_classes, "NULL")
# load the selected PCs only (slow)
# pca <- data.frame(fread(file.path(pca_path), colClasses = classes, header=TRUE), row.names=1)

# subset metadata to metadata_of_interest
if (length(metadata_of_interest) == 0) {
  metadata <- metadata[, 1, drop = FALSE]
} else {
  metadata <- metadata[, metadata_of_interest, drop = FALSE]
}

# transform metadata
na_cols <- c()
for (col in colnames(metadata)) {
  # if NA or less than 2 unique values -> remove column and move on
  if (any(is.na(metadata[[col]])) | length(unique(metadata[[col]])) < 2) {
    na_cols <- c(na_cols, col)
    next
  }
  # if a metadata class is empty ("") fill with "unknown"
  if (!any(is.na(metadata[[col]]))) {
    if (any(metadata[[col]] == "")) {
      metadata[metadata[[col]] == "", col] <- "unknown"
    }
  }
  # convert metadata to categorical if less than 25 unique integer values
  if (is.numeric(metadata[[col]]) & length(unique(metadata[[col]])) <= 25) {
    if (all(metadata[[col]] == round(metadata[[col]]))) {
      metadata[col] <- as.factor(metadata[[col]])
    }
  }
}
# remove columns with NA
metadata <- metadata[, !(colnames(metadata) %in% na_cols), drop = FALSE]
# add categorical metadata to clustering results with prefix "metadata_"
metadata_cat <- metadata[, sapply(metadata, function(x) !is.numeric(x)), drop = FALSE]
if (ncol(metadata_cat) > 0) {
  # Convert all categorical columns to integer
  metadata_cat[colnames(metadata_cat)] <- lapply(metadata_cat[colnames(metadata_cat)], function(x) as.integer(factor(x)))
  colnames(metadata_cat) <- paste0("metadata_", colnames(metadata_cat))
  clusterings <- cbind(clusterings, metadata_cat)
}

### determine internal indices using clusterCrit
indices_df <- data.frame(matrix(ncol = 1, nrow = ncol(clusterings), dimnames = list(colnames(clusterings), internal_index)))

# prepare data for caluclations
# data_mtx <- as.matrix(data)
clusterings[colnames(clusterings)] <- lapply(clusterings[colnames(clusterings)], function(x) as.integer(x))
data_mtx <- as.matrix(pca)
set.seed(42)
data_mtx <- data_mtx[select_data_rows(data_mtx, sample_proportion), , drop = FALSE]
clusterings <- clusterings[rownames(data_mtx), , drop = FALSE]

# calculate internal cluster index
if (internal_index %in% c("Silhouette", "Calinski_Harabasz", "C_index", "Davies_Bouldin", "Dunn")) {
  for (clust in colnames(clusterings)) {
    indices_df[clust, internal_index] <- intCriteria(traj = data_mtx, part = clusterings[[clust]], crit = c(internal_index))
  }
} else if (internal_index == "AIC") { # -> NOT USED
  ### determine indices using AIC on top PC of PCA
  AIC_sum <- rep(0L, ncol(clusterings))

  for (i in 1:ncol(data_mtx)) {
    AIC_sum <- AIC_sum + unlist(apply(clusterings, 2, function(x) AIC(lm(data_mtx[, i] ~ as.factor(x))))) * pca_var[i, 1]
  }
  indices_df$AIC <- AIC_sum
} else if (internal_index == "BIC") {
  ### determine indices using BIC on top PC of PCA
  BIC_sum <- rep(0.0, ncol(clusterings))

  for (i in 1:ncol(pca)) {
    #         BIC_sum <- BIC_sum + unlist(apply(clusterings,2,function(x) BIC(lm(data_mtx[,i]~as.factor(x)))))*pca_var[i,1] # crashed in case of only 1 cluster
    BIC_sum <- BIC_sum + unlist(apply(clusterings, 2, do_BIC)) * pca_var[i, 1]
  }
  indices_df$BIC <- BIC_sum
}

### save results
# write.csv(indices_df, file=result_path, row.names=TRUE)
fwrite(as.data.frame(indices_df), file = file.path(result_path), row.names = TRUE)
