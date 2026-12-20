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
