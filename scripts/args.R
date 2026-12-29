#### shared CLI argument helper (port adaptation) ####
# The upstream scripts read parameters from the snakemake object; in this
# oxo-flow port the same values are passed as command line arguments.  This
# helper is sourced by every R script via its --file= command line entry.

# get the value of a --flag VALUE style argument (NULL if absent or if no
# value follows the flag; a following --flag is never consumed as a value)
get_arg <- function(args, flag) {
  idx <- which(args == flag)
  if (length(idx) == 0) {
    return(NULL)
  }
  idx <- idx[1]
  if (idx >= length(args)) {
    return(NULL)
  }
  val <- args[idx + 1]
  if (grepl("^--", val)) {
    return(NULL)
  }
  return(val)
}

# get all values after a --flag until the next --flag (multi-value args).
# oxo-flow renders list-valued config keys as space-separated tokens
# (e.g. `["a", "b"]` -> `a b`), so a list argument arrives as several argv
# entries rather than one; empty lists arrive as no entries at all.
get_arg_multi <- function(args, flag) {
  idx <- which(args == flag)
  if (length(idx) == 0) {
    return(character(0))
  }
  idx <- idx[1]
  if (idx >= length(args)) {
    return(character(0))
  }
  vals <- args[(idx + 1):length(args)]
  is_flag <- grepl("^--", vals)
  if (any(is_flag)) {
    first_flag <- which(is_flag)[1]
    vals <- if (first_flag == 1) character(0) else vals[seq_len(first_flag - 1)]
  }
  vals
}

# get a list argument, accepting both engine-rendered space-separated tokens
# (`--flag a b`) and comma-separated values (`--flag a,b`). Returns
# character(0) when the flag is absent or has no values (e.g. config []).
get_arg_list <- function(args, flag) {
  vals <- get_arg_multi(args, flag)
  if (length(vals) == 0) {
    return(character(0))
  }
  out <- unlist(strsplit(vals, ",", fixed = TRUE), use.names = FALSE)
  out <- trimws(out)
  out[nzchar(out)]
}

# Resolve the single metadata column used by upstream's "first entry only"
# consumers (PCA pairs plot, ComplexHeatmap annotation). Additional entries
# are reported rather than silently ignored; an empty list returns NULL so
# callers fall back to the first metadata table column (upstream contract).
resolve_single_metadata_col <- function(args, flag, plot_label) {
  vals <- get_arg_list(args, flag)
  if (length(vals) > 1) {
    message(
      "Note: ", plot_label,
      " uses the first metadata_of_interest column ('", vals[1],
      "'); ignoring: ", paste(vals[-1], collapse = ", ")
    )
  }
  if (length(vals) == 0) NULL else vals[1]
}

check_observation_ids <- function(ids, expected_n, label) {
  if (is.null(ids) || length(ids) != expected_n ||
      any(is.na(ids)) || any(!nzchar(ids))) {
    stop(sprintf(
      "%s has no usable IDs in its names; cannot align by ID",
      label
    ), call. = FALSE)
  }
  duplicates <- unique(ids[duplicated(ids)])
  if (length(duplicates) > 0) {
    stop(sprintf(
      "%s has duplicated IDs (e.g. %s); cannot align by ID",
      label, paste(utils::head(duplicates, 5), collapse = ", ")
    ), call. = FALSE)
  }
  ids
}

check_same_observation_ids <- function(ids, source_ids, ids_label, source_label,
                                       allow_extra = FALSE) {
  missing_ids <- setdiff(ids, source_ids)
  if (length(missing_ids) > 0) {
    stop(sprintf(
      "%s is missing %d ID(s) present in %s (e.g. %s); cannot align by ID",
      source_label, length(missing_ids), ids_label,
      paste(utils::head(missing_ids, 5), collapse = ", ")
    ), call. = FALSE)
  }
  if (!allow_extra) {
    extra_ids <- setdiff(source_ids, ids)
    if (length(extra_ids) > 0) {
      stop(sprintf(
        "%s has %d ID(s) not present in %s (e.g. %s); cannot align by ID",
        source_label, length(extra_ids), ids_label,
        paste(utils::head(extra_ids, 5), collapse = ", ")
      ), call. = FALSE)
    }
  }
  invisible(TRUE)
}

# Align a table's rows to an explicit observation-ID vector. Fails closed on
# missing, duplicated, or empty IDs (and extra IDs unless allow_extra) instead
# of silently recycling or attaching rows to the wrong observations.
# allow_extra is for legitimately downsampled consumers (e.g. heatmaps that
# use a subset of observations).
align_rows_to_ids <- function(ids, source, ids_label, source_label,
                              allow_extra = FALSE) {
  ids <- as.character(ids)
  check_observation_ids(ids, length(ids), ids_label)
  source_ids <- check_observation_ids(rownames(source), nrow(source), source_label)
  check_same_observation_ids(ids, source_ids, ids_label, source_label, allow_extra)
  source[ids, , drop = FALSE]
}

# Align a table's columns to an explicit feature-ID vector (same fail-closed
# contract as align_rows_to_ids).
align_cols_to_ids <- function(ids, source, ids_label, source_label,
                              allow_extra = FALSE) {
  ids <- as.character(ids)
  check_observation_ids(ids, length(ids), ids_label)
  source_ids <- check_observation_ids(colnames(source), ncol(source), source_label)
  check_same_observation_ids(ids, source_ids, ids_label, source_label, allow_extra)
  source[, ids, drop = FALSE]
}

# Align rows of source to target's row order by observation ID. Upstream used
# positional cbind(), which silently attached metadata from another
# observation whenever input CSVs had a different row order. This helper
# reorders source to target's row order and fails closed on any ID mismatch.
align_rows_by_id <- function(target, source, target_label, source_label,
                             allow_extra = FALSE) {
  target_ids <- check_observation_ids(
    rownames(target), nrow(target), target_label
  )
  align_rows_to_ids(target_ids, source, target_label, source_label,
                    allow_extra = allow_extra)
}

# Remove and recreate a directory-valued rule output so reruns cannot leave
# stale plots from a previous parameter/metadata set. Refuse unsafe targets
# (empty, root, home, current working directory).
reset_output_dir <- function(path) {
  if (is.null(path) || !nzchar(path)) {
    stop("empty output directory path")
  }
  target <- normalizePath(path, winslash = "/", mustWork = FALSE)
  unsafe <- c(
    normalizePath("/", winslash = "/", mustWork = FALSE),
    normalizePath(getwd(), winslash = "/", mustWork = FALSE),
    normalizePath(path.expand("~"), winslash = "/", mustWork = FALSE)
  )
  if (target %in% unsafe) {
    stop("refusing to clear unsafe output directory: ", path)
  }
  if (dir.exists(path) || file.exists(path)) {
    unlink(path, recursive = TRUE, force = TRUE)
    if (dir.exists(path) || file.exists(path)) {
      stop("could not clear output directory: ", path)
    }
  }
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(path)) {
    stop("could not create output directory: ", path)
  }
  invisible(path)
}
