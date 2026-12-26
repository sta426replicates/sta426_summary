# Read a gather manifest (lineage.json v2, omnibenchmark >= 0.8) and turn the
# per-run metric files into long tables labelled by dataset, method, n and seed.
#
# A manifest member looks like
#   { "node_id": ..., "dir": ..., "files": {"metrics.scores": PATH, "metrics.calls": PATH},
#     "lineage": [ {stage, module, params, parameters}, ... ] }   root first, member last
# Members whose node failed are listed under "failed" instead of "members".

suppressPackageStartupMessages(library(jsonlite))

read_manifest <- function(path) {
  m <- fromJSON(path, simplifyVector = FALSE)
  if (!identical(as.integer(m$version), 2L)) {
    warning("lineage.json version ", m$version, " (this module was written for version 2)")
  }
  m
}

lineage_entry <- function(member, stage) {
  hit <- Filter(function(e) identical(e$stage, stage), member$lineage)
  if (length(hit)) hit[[1]] else NULL
}

# Labels for one member: dataset = module id at the data stage, method = module
# id at the de stage, n and seed = parameters of the subsample stage (falling
# back to what the metrics module copied from subsample.json).
member_labels <- function(member, scores, stages) {
  module_of <- function(stage) {
    e <- lineage_entry(member, stage)
    if (is.null(e)) NA_character_ else e$module
  }
  sub <- lineage_entry(member, stages$sub)
  p <- if (is.null(sub)) list() else sub$parameters
  pick <- function(key, fallback) if (!is.null(p[[key]])) p[[key]] else fallback
  data.frame(
    run_id = member$node_id,
    dataset = module_of(stages$data),
    method = module_of(stages$de),
    n = as.integer(pick("n", scores$n)),
    seed = as.integer(pick("seed", scores$seed)),
    stringsAsFactors = FALSE
  )
}

as_df <- function(x) {
  if (is.null(x) || length(x) == 0) return(NULL)
  if (is.data.frame(x)) return(x)
  do.call(rbind, lapply(x, function(r) {
    as.data.frame(lapply(r, function(v) if (is.null(v)) NA else v), stringsAsFactors = FALSE)
  }))
}

collect_runs <- function(manifest, stages = list(data = "data", sub = "sub", de = "de"),
                         scores_id = "metrics.scores", calls_id = "metrics.calls") {
  scores <- list(); curves <- list(); hists <- list(); calls <- list(); labels <- list()
  for (m in manifest$members) {
    f <- m$files
    if (is.null(f[[scores_id]])) next
    s <- fromJSON(f[[scores_id]])
    lab <- member_labels(m, s, stages)
    labels[[m$node_id]] <- lab
    scores[[m$node_id]] <- cbind(lab, as_df(s$scores), row.names = NULL)
    if (length(s$curves)) curves[[m$node_id]] <- cbind(lab, as_df(s$curves), row.names = NULL)
    hists[[m$node_id]] <- cbind(lab, as_df(s$pvalue_hist), row.names = NULL)
    if (!is.null(f[[calls_id]])) {
      g <- readLines(f[[calls_id]], warn = FALSE)
      calls[[m$node_id]] <- g[nzchar(g)]
    }
  }
  bind <- function(l) if (length(l)) do.call(rbind, unname(l)) else NULL
  failed <- manifest$failed
  getf <- function(x, k) if (is.null(x$failure[[k]])) NA_character_ else as.character(x$failure[[k]])
  list(
    labels = bind(labels), scores = bind(scores), curves = bind(curves),
    pvalue_hist = bind(hists), calls = calls,
    failed = if (length(failed)) data.frame(
      run_id = vapply(failed, function(x) x$node_id, ""),
      kind = vapply(failed, getf, "", "kind"),
      reason = vapply(failed, getf, "", "reason"),
      stringsAsFactors = FALSE) else NULL
  )
}

# Pairwise Jaccard index of called-gene sets between seeds, within dataset x method x n.
stability_table <- function(labels, calls) {
  if (is.null(labels)) return(NULL)
  groups <- split(labels, interaction(labels$dataset, labels$method, labels$n, drop = TRUE))
  rows <- lapply(groups, function(g) {
    if (nrow(g) < 2) return(NULL)
    pairs <- utils::combn(nrow(g), 2)
    do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
      a <- calls[[g$run_id[pairs[1, k]]]]; b <- calls[[g$run_id[pairs[2, k]]]]
      u <- length(union(a, b))
      data.frame(dataset = g$dataset[1], method = g$method[1], n = g$n[1],
                 seed_a = g$seed[pairs[1, k]], seed_b = g$seed[pairs[2, k]],
                 size_a = length(a), size_b = length(b),
                 jaccard = if (u > 0) length(intersect(a, b)) / u else NA_real_)
    }))
  })
  do.call(rbind, unname(rows))
}

# Mean, SD and number of seeds per group.
summarise_over_seeds <- function(df, by, value = "value") {
  if (is.null(df) || !nrow(df)) return(NULL)
  parts <- split(df, interaction(df[by], drop = TRUE, lex.order = TRUE))
  out <- do.call(rbind, lapply(parts, function(p) {
    v <- p[[value]]
    cbind(p[1, by, drop = FALSE],
          mean = mean(v, na.rm = TRUE),
          sd = if (sum(!is.na(v)) > 1) stats::sd(v, na.rm = TRUE) else NA_real_,
          n_seeds = sum(!is.na(v)))
  }))
  rownames(out) <- NULL
  out
}

# Smallest n at which the mean over seeds reaches `target`, per dataset x method.
replicates_needed <- function(scores, metric = "tpr", target = 0.8) {
  d <- scores[scores$metric == metric & is.na(scores$fc_bin), ]
  s <- summarise_over_seeds(d, c("dataset", "method", "n"))
  if (is.null(s)) return(NULL)
  out <- do.call(rbind, lapply(split(s, interaction(s$dataset, s$method, drop = TRUE)), function(g) {
    ok <- g$n[!is.na(g$mean) & g$mean >= target]
    data.frame(dataset = g$dataset[1], method = g$method[1], target = target,
               smallest_n = if (length(ok)) min(ok) else NA_integer_,
               largest_n_run = max(g$n))
  }))
  out <- out[order(out$dataset, out$method), ]
  rownames(out) <- NULL
  out
}
