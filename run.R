#!/usr/bin/env Rscript
# Summary stage (a global gather): collect every metrics node, label each run by
# dataset, method, n and seed from its lineage, and write tables and figures.
#
# Called by omnibenchmark >= 0.8 as
#   run.R --output_dir DIR --name ID \
#         --output summary.metrics=PATH --output summary.figures=PATH \
#         --from-files lineage.json [--alpha 0.05] [--tpr_target 0.8]
#         [--data_stage data] [--sub_stage sub] [--de_stage de]
#         [--min_n wilcoxon=8] [--hist_n 2,10,20] [--note "text shown on every figure"]
#
# Declared outputs
#   summary.metrics   metrics_long.tsv  one row per run x metric x fold-change bin
#   summary.figures   figures.pdf       every figure, one per page
# Also written to the output directory
#   curves.tsv, pvalue_hist.tsv, stability.tsv, replicates_needed.tsv,
#   failed_runs.tsv, figures/*.png

local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  here <- dirname(normalizePath(f[1]))
  for (s in c("cli.R", "collect.R", "plots.R")) source(file.path(here, "R", s))
}, envir = globalenv())

opt <- parse_ob_args()
require_args(opt, "from-files")
alpha <- num_arg(opt, "alpha", 0.05)
tpr_target <- num_arg(opt, "tpr_target", 0.8)
# n values shown in the p-value histograms, e.g. --hist_n 2,10,20
hist_n <- if (is.null(opt$hist_n)) c(2, 10, 20) else
  as.integer(strsplit(opt$hist_n, ",", fixed = TRUE)[[1]])
stage <- function(key, default) if (is.null(opt[[key]])) default else opt[[key]]
stages <- list(data = stage("data_stage", "data"), sub = stage("sub_stage", "sub"),
               de = stage("de_stage", "de"))

metrics_path <- output_path(opt, "summary.metrics", "metrics_long.tsv")
figures_path <- output_path(opt, "summary.figures", "figures.pdf")
out_dir <- dirname(metrics_path)
fig_dir <- file.path(out_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE)

# ---- collect ------------------------------------------------------------------

runs <- collect_runs(read_manifest(opt[["from-files"]]), stages)
if (is.null(runs$scores)) stop("No metrics files among the gather's members")

# --min_n wilcoxon=8[,other=4]: drop runs of a method below its minimum n.
if (!is.null(opt$min_n)) {
  rules <- strsplit(strsplit(opt$min_n, ",", fixed = TRUE)[[1]], "=", fixed = TRUE)
  min_n <- setNames(as.integer(vapply(rules, `[`, "", 2)), vapply(rules, `[`, "", 1))
  lim <- min_n[match(runs$labels$method, names(min_n))]
  drop <- runs$labels$run_id[!is.na(lim) & runs$labels$n < lim]
  for (k in c("labels", "scores", "curves", "pvalue_hist")) {
    if (!is.null(runs[[k]])) runs[[k]] <- runs[[k]][!runs[[k]]$run_id %in% drop, , drop = FALSE]
  }
  runs$calls <- runs$calls[setdiff(names(runs$calls), drop)]
  message("Dropped ", length(drop), " runs below --min_n ", opt$min_n)
}

stab <- stability_table(runs$labels, runs$calls)
needed <- replicates_needed(runs$scores, "tpr", tpr_target)

write_tsv <- function(x, path) {
  write.table(if (is.null(x)) data.frame() else x, path,
              sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
write_tsv(runs$scores, metrics_path)
write_tsv(runs$curves, file.path(out_dir, "curves.tsv"))
write_tsv(runs$pvalue_hist, file.path(out_dir, "pvalue_hist.tsv"))
write_tsv(stab, file.path(out_dir, "stability.tsv"))
write_tsv(needed, file.path(out_dir, "replicates_needed.tsv"))
write_tsv(runs$failed, file.path(out_dir, "failed_runs.tsv"))

# ---- figures ------------------------------------------------------------------

datasets <- ordered_levels(runs$labels$dataset, DATASET_ORDER)
figures <- c(list(
  "01_tpr"               = fig_tpr(runs$scores, alpha),
  "02_tpr_by_fc"         = fig_tpr_by_fc(runs$scores),
  "03_observed_fdr"      = fig_fdr(runs$scores, alpha),
  "04_fdr_tpr_curves"    = fig_fdr_tpr_curves(runs$curves),
  "05_logfc_correlation" = fig_logfc_cor(runs$scores),
  "06_stability_jaccard" = fig_stability(stab),
  "07_n_called"          = fig_n_called(runs$scores, alpha)),
  setNames(lapply(datasets, function(d) fig_pvalue_hist(runs$pvalue_hist, d, hist_n)),
           paste0("08_pvalue_hist_", datasets)))
figures <- Filter(Negate(is.null), figures)
if (!is.null(opt$note)) figures <- lapply(figures, function(p) p + labs(subtitle = opt$note))

# Taller pages when there are more datasets to stack.
h <- function(nm) if (nm %in% c("02_tpr_by_fc", "04_fdr_tpr_curves")) 2.2 + 2.2 * length(datasets) else
  if (startsWith(nm, "08_")) 7 else 3 + 2.5 * ceiling(length(datasets) / 2)
grDevices::pdf(figures_path, width = 10, height = max(sapply(names(figures), h)), onefile = TRUE)
for (p in figures) print(p)
invisible(grDevices::dev.off())
for (nm in names(figures)) {
  ggsave(file.path(fig_dir, paste0(nm, ".png")), figures[[nm]],
         width = 10, height = h(nm), dpi = 130, bg = "white")
}

message(sprintf("%s: %d runs (%d failed); datasets %s; methods %s; n in {%s}; %d figures",
                opt$name, nrow(runs$labels), if (is.null(runs$failed)) 0 else nrow(runs$failed),
                paste(datasets, collapse = ","), paste(unique(runs$labels$method), collapse = ","),
                paste(sort(unique(runs$labels$n)), collapse = ","), length(figures)))
