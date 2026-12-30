#### load libraries
library("ggplot2")
library("patchwork")
library("GGally")
library("ggrepel")
library("data.table")

#### port adaptation: read CLI arguments (upstream: snakemake object)
all_args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(sub("^--file=", "", all_args[grepl("^--file=", all_args)][1]))
source(file.path(script_dir, "args.R"))
args <- commandArgs(trailingOnly = TRUE)

### configurations

# inputs
data_path <- get_arg(args, "--data")
var_path <- get_arg(args, "--var")
axes_path <- get_arg(args, "--axes")
loadings_path <- get_arg(args, "--loadings")
metadata_path <- get_arg(args, "--metadata")

# outputs
diagnostics_path <- get_arg(args, "--out-variance")
pairs_path <- get_arg(args, "--out-pairs")
loadingsplot_path <- get_arg(args, "--out-loadings")
loadings_lollipop_plot_path <- get_arg(args, "--out-lollipop")

pairs_size <- as.numeric(get_arg(args, "--size")) / 10
pairs_alpha <- as.numeric(get_arg(args, "--alpha")) / 2
metadata_col <- resolve_single_metadata_col(
  args, "--metadata-of-interest", "PCA pairs plot"
)

### load data
data <- data.frame(fread(file.path(data_path), header = TRUE), row.names = 1)
metadata <- data.frame(fread(file.path(metadata_path), header = TRUE), row.names = 1)

# validate raw observation IDs before make.names() can rewrite an empty ID
# into a syntactically valid one (e.g. "" -> "X") and hide a missing ID
check_observation_ids(rownames(data), nrow(data), "PCA data")
check_observation_ids(rownames(metadata), nrow(metadata), "metadata")

# make rownames (R) syntactically valid
rownames(data) <- make.names(rownames(data))
rownames(metadata) <- make.names(rownames(metadata))

# prepare metadata
if (is.null(metadata_col)) {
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

# make metadata rownames R "compatible"
rownames(metadata) <- gsub(pattern = "-", replacement = ".", x = rownames(metadata))

# align metadata rows to PCA observation IDs (fails closed on
# missing/extra/duplicate IDs; never join positionally)
metadata <- align_rows_by_id(data, metadata, "PCA data", "metadata")

data_axes <- data.frame(fread(file.path(axes_path), header = TRUE), row.names = 1)
data_loadings <- data.frame(fread(file.path(loadings_path), header = TRUE), row.names = 1)

data_var <- data.frame(fread(file.path(var_path), header = TRUE), row.names = 1)
colnames(data_var) <- c("var")
data_var$PC <- as.numeric(rownames(data_var)) + 1

### variance plot
print("Variance plots")
# plot specifications
n_col <- 2
width <- 5
height <- 3
point_size <- 0.25
line_size <- 0.1

width_panel <- n_col * width
height_panel <- 2 * height

# number of top 10% of PCs
top_n <- ceiling(nrow(data_var) * 0.1)

# make plots
# options(repr.plot.width=width_panel, repr.plot.height=height_panel)

pca_plots <- list()

pca_plots[["scree_all"]] <- ggplot(data_var, aes(x = PC, y = var, group = 1)) +
  geom_point(size = point_size) +
  geom_line(size = line_size) +
  xlab("Principal Component") +
  ylab("Variance Explained") +
  ggtitle("Scree Plot of all Principal Components") +
  theme_linedraw() +
  theme(plot.title = element_text(size = 10))

pca_plots[["cum_all"]] <- ggplot(data_var, aes(x = PC, y = cumsum(var), group = 1)) +
  geom_point(size = point_size) +
  geom_line(size = line_size) +
  xlab("Principal Component") +
  ylab("Variance Explained") +
  ggtitle("Cumulative Explained Variance of all Principal Components") +
  theme_linedraw() +
  theme(plot.title = element_text(size = 10))

pca_plots[["scree_top"]] <- ggplot(data_var[1:top_n, ], aes(x = PC, y = var, group = 1)) +
  geom_point(size = point_size) +
  geom_line(size = line_size) +
  xlab("Principal Component") +
  ylab("Variance Explained") +
  ggtitle(paste0("Scree Plot of top ", top_n, " Principal Components")) +
  theme_linedraw() +
  theme(plot.title = element_text(size = 10))


pca_plots[["cum_top"]] <- ggplot(data_var[1:top_n, ], aes(x = PC, y = cumsum(var), group = 1)) +
  geom_point(size = point_size) +
  geom_line(size = line_size) +
  xlab("Principal Component") +
  ylab("Variance Explained") +
  ggtitle(paste0("Cumulative Explained Variance of top ", top_n, " Principal Components")) +
  theme_linedraw() +
  theme(plot.title = element_text(size = 10))


pca_plot_panel <- wrap_plots(pca_plots, ncol = n_col)

# save diangostics plot
# pca_plot_panel

ggsave(basename(diagnostics_path),
  plot = pca_plot_panel,
  device = "png",
  path = dirname(diagnostics_path),
  scale = 1,
  dpi = 300,
  width = width_panel,
  height = height_panel,
  limitsize = FALSE,
)

### pairs plot
print("Pairs plot")

# convert to categorical if less than 25 unique integer values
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


# remove groups with less than 3 members from metadata and data
# and set legend parameter according to data type
legend <- NULL
if (!is.numeric(metadata[[metadata_col]])) {
  keep_groups <- names(table(metadata[[metadata_col]]))[table(metadata[[metadata_col]]) > 2]
  keep_idx <- metadata[[metadata_col]] %in% keep_groups
  metadata <- metadata[keep_idx, , drop = FALSE]
  data <- data[rownames(metadata), ]

  # only add legend in case of less than 10 groups within metadata
  if (length(unique(metadata[[metadata_col]])) < 11) {
    legend <- 1
  }
}

# check if one PC is only zeros (yes, that's apparently possible)
non_zero_cols <- unname(apply(data, 2, function(x) !all(x == 0)))
data <- data[, non_zero_cols]
data_axes <- data_axes[non_zero_cols, , drop = FALSE]

# make pairs plot
if (nrow(data) > 0) {
  # options(repr.plot.width=10, repr.plot.height=10)
  n_dim <- min(10, ncol(data))

  pairs_plot <- ggpairs(
    data = data,
    mapping = ggplot2::aes(color = metadata[[metadata_col]]),
    columns = 1:n_dim,
    title = paste0("PCA pairs plot colored by ", metadata_col),
    upper = list(continuous = wrap("density", alpha = 0.5, size = 0.25)),
    lower = list(continuous = wrap("points", alpha = pairs_alpha, size = pairs_size)),
    diag = list(continuous = wrap("densityDiag", alpha = 0.5, size = 0.25)),
    params = NULL,
    xlab = NULL,
    ylab = NULL,
    axisLabels = c("show", "internal", "none"),
    columnLabels = data_axes[1:n_dim, "label"],
    labeller = "label_value",
    switch = NULL,
    showStrips = NULL,
    legend = legend,
    cardinality_threshold = 15,
    progress = NULL,
    proportions = NULL
  ) +
    theme(legend.position = "bottom") +
    labs(fill = metadata_col)

  if (is.numeric(metadata[[metadata_col]])) {
    pairs_plot <- pairs_plot + scale_color_gradient2(midpoint = 0, low = "royalblue4", mid = "grey80", high = "firebrick2", space = "Lab")
  }
} else {
  pairs_plot <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = "No group with more than 2 members in the data.") +
    theme_void()
  n_dim <- 5
}

# save pairs plot
ggsave(basename(pairs_path),
  plot = pairs_plot,
  device = "png",
  path = dirname(pairs_path),
  scale = 1,
  dpi = 300,
  width = n_dim,
  height = n_dim,
  limitsize = FALSE,
)


### loadings plot
print("Loadings plot")

# plot specifications
n_col <- min(5, n_dim)
height_panel <- ceiling(n_dim / n_col) * 4
width_panel <- n_col * 4

loading_plots <- list()

for (i in 1:(n_dim - 1)) {
  tmp_x <- i
  tmp_y <- i + 1

  # determine top 10 features per PC combination; extract numeric vectors
  # explicitly so order() never receives a data.frame (R >= 4.3 errors)
  loadings_x <- data_loadings[[paste0("PC_", tmp_x)]]
  loadings_y <- data_loadings[[paste0("PC_", tmp_y)]]
  top_features <- rownames(data_loadings)[order(-(loadings_x^2 + loadings_y^2))][1:10]

  # subset data
  tmp_loadings <- data_loadings[top_features, c(paste0("PC_", tmp_x), paste0("PC_", tmp_y))]
  tmp_loadings$features <- rownames(tmp_loadings)
  text_var <- "features"

  # plot data
  loading_plots[[i]] <- ggplot(data = tmp_loadings, aes_string(x = paste0("PC_", tmp_x), y = paste0("PC_", tmp_y), label = text_var)) +
    geom_segment(data = tmp_loadings, aes_string(x = 0, y = 0, xend = paste0("PC_", tmp_x), yend = paste0("PC_", tmp_y)), arrow = arrow(length = unit(0.2, "cm")), alpha = 0.75, color = "black") +
    geom_label_repel(size = 2) +
    xlab(paste0("Principal Component ", tmp_x)) +
    ylab(paste0("Principal Component ", tmp_y)) +
    theme_linedraw()

  #     print(tmp_plot)
}

loadings_plot_panel <- wrap_plots(loading_plots, ncol = n_col)

# save diangostics plot
# options(repr.plot.width=width_panel, repr.plot.height=height_panel)
# loadings_plot_panel

ggsave(basename(loadingsplot_path),
  plot = loadings_plot_panel,
  device = "png",
  path = dirname(loadingsplot_path),
  scale = 1,
  dpi = 300,
  width = width_panel,
  height = height_panel,
  limitsize = FALSE,
)

### loadings lollipop plot
print("Loadings Lollipop plot")

# plot specifications
n_col <- min(5, n_dim)
height_panel <- ceiling(n_dim / n_col) * 2
width_panel <- n_col * 3

lollipops <- list()

for (i in 1:n_dim) {
  # determine top 10 features per PC; extract a numeric vector so order()
  # never receives a data.frame (R >= 4.3 errors)
  loadings_i <- data_loadings[[paste0("PC_", i)]]
  top_features <- rownames(data_loadings)[order(-abs(loadings_i))][1:10]

  # subset data
  tmp_loadings <- data_loadings[top_features, paste0("PC_", i), drop = FALSE]
  colnames(tmp_loadings) <- c("Loadings")
  tmp_loadings$Features <- factor(rownames(tmp_loadings), levels = rev(rownames(tmp_loadings)))

  # make plot
  lollipops[[i]] <- ggplot(tmp_loadings, aes(x = Loadings, y = Features)) +
    geom_point(color = "blue") +
    geom_segment(aes(xend = 0, yend = Features), color = "black") +
    theme_bw() +
    theme(plot.title = element_text(size = 10)) +
    labs(title = paste("Principal Component ", i), x = "Loading", y = "Feature")
}

lollipop_plot_panel <- wrap_plots(lollipops, ncol = n_col)

# save diangostics plot
# options(repr.plot.width=width_panel, repr.plot.height=height_panel)
# lollipop_plot_panel

ggsave(basename(loadings_lollipop_plot_path),
  plot = lollipop_plot_panel,
  device = "png",
  path = dirname(loadings_lollipop_plot_path),
  scale = 1,
  dpi = 300,
  width = width_panel,
  height = height_panel,
  limitsize = FALSE,
)
