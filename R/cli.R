# Minimal command-line parser for the omnibenchmark 0.8 module contract.
#
# ob 0.8.x calls a module as
#   ./run.R --output_dir DIR --name ID \
#           --output <output id>=<absolute path>   (once per declared output)
#           --<input id> <path>                     (once per input)
#           --<param> <value>                       (once per parameter)
#
# optparse cannot take a repeated flag (`--output` appears once per output)
# and stops on flags it does not know, so this parser is base R only:
# every `--key value...` pair is kept, `--output` values are collected into a
# named list, and a flag without a value is read as TRUE.

parse_ob_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  out <- list(outputs = list())
  i <- 1
  while (i <= length(args)) {
    a <- args[[i]]
    if (!startsWith(a, "--")) stop("Unexpected argument: ", a)
    key <- sub("^--", "", a)
    value <- TRUE
    if (grepl("=", key, fixed = TRUE) && key != "output") {
      # --key=value form
      value <- sub("^[^=]*=", "", key)
      key <- sub("=.*$", "", key)
    } else if (i < length(args) && !startsWith(args[[i + 1]], "--")) {
      # ob 0.8.3 does not quote parameter values, so `note: "a b"` arrives as
      # `--note a b`: join every word up to the next flag.
      j <- i + 1
      while (j < length(args) && !startsWith(args[[j + 1]], "--")) j <- j + 1
      value <- paste(args[(i + 1):j], collapse = " ")
      i <- j
    }
    if (key == "output") {
      if (!grepl("=", value, fixed = TRUE)) stop("--output needs id=PATH, got: ", value)
      out$outputs[[sub("=.*$", "", value)]] <- sub("^[^=]*=", "", value)
    } else {
      out[[key]] <- value
    }
    i <- i + 1
  }
  out
}

# The path for a declared output: what ob passed with --output, else
# <output_dir>/<default file name> (for running the module by hand).
output_path <- function(opt, id, default) {
  p <- opt$outputs[[id]]
  if (is.null(p)) {
    if (is.null(opt$output_dir)) stop("Neither --output ", id, "=PATH nor --output_dir given")
    p <- file.path(opt$output_dir, default)
  }
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
  p
}

require_args <- function(opt, keys) {
  missing <- keys[vapply(keys, function(k) is.null(opt[[k]]), logical(1))]
  if (length(missing)) stop("Missing required argument(s): ", paste0("--", missing, collapse = ", "))
}

num_arg <- function(opt, key, default) {
  if (is.null(opt[[key]])) default else as.numeric(opt[[key]])
}
