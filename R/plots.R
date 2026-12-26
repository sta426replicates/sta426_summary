# Figures for the replicate benchmark. Each function takes the tables from
# collect.R and returns a ggplot, or NULL when the data it needs is absent.
#
# Colour follows the method, never its rank: methods get fixed slots in
# METHOD_ORDER, so a run without one method does not repaint the others.
# Every method also has its own point shape, so identity never rests on colour
# alone (several colours are below 3:1 contrast on white). Labels are ASCII:
# Snakemake runs modules without a UTF-8 locale and the PDF device drops the rest.

suppressPackageStartupMessages(library(ggplot2))

METHOD_ORDER <- c("deseq2", "edger", "limma_voom", "wilcoxon", "edger_legacy", "limma_voom_qw")
METHOD_COLOURS <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17",
                    "#6a4ce2", "#ec4647")   # validated categorical slots 1-8
METHOD_SHAPES <- c(16, 17, 15, 18, 1, 2, 0, 5)
DATASET_ORDER <- c("schurch2016", "ipf", "psoriasis", "kirc")

ordered_levels <- function(x, known) {
  u <- unique(x); c(intersect(known, u), sort(setdiff(u, known)))
}
with_levels <- function(d) {
  d$method <- factor(d$method, levels = ordered_levels(d$method, METHOD_ORDER))
  if (!is.null(d$dataset)) d$dataset <- factor(d$dataset, levels = ordered_levels(d$dataset, DATASET_ORDER))
  d
}

method_scales <- function(methods) {
  lv <- levels(methods)
  if (length(lv) > length(METHOD_COLOURS)) {
    stop("More than ", length(METHOD_COLOURS), " methods: facet them instead of adding colours")
  }
  slot <- match(lv, METHOD_ORDER)
  free <- setdiff(seq_along(METHOD_COLOURS), slot[!is.na(slot)])
  slot[is.na(slot)] <- free[seq_len(sum(is.na(slot)))]
  list(
    scale_colour_manual(values = setNames(METHOD_COLOURS[slot], lv), breaks = lv, name = "Method"),
    scale_shape_manual(values = setNames(METHOD_SHAPES[slot], lv), breaks = lv, name = "Method"),
    scale_fill_manual(values = setNames(METHOD_COLOURS[slot], lv), guide = "none")
  )
}

theme_bench <- function() {
  theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
          axis.line = element_line(colour = "grey60", linewidth = 0.3),
          legend.position = "top",
          strip.text = element_text(face = "bold", hjust = 0),
          plot.title = element_text(face = "bold"),
          plot.caption = element_text(colour = "grey40", hjust = 0))
}

# Mean over seeds with a +/-1 SD band, one panel per dataset (or `facet`).
lines_over_n <- function(d, y_lab, title, caption = NULL, hline = NULL,
                         facet = facet_wrap(~dataset), log_x = TRUE) {
  if (is.null(d) || !nrow(d)) return(NULL)
  d <- with_levels(d)
  p <- ggplot(d, aes(n, mean, colour = method, shape = method, group = method)) +
    geom_ribbon(aes(ymin = mean - sd, ymax = mean + sd, fill = method),
                alpha = 0.10, colour = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2.2) +
    method_scales(d$method) +
    labs(x = "Replicates per condition (n)", y = y_lab, title = title,
         caption = paste(c(caption, "Lines: mean over seeds; band: +/-1 SD."), collapse = "\n")) +
    facet + theme_bench()
  ns <- sort(unique(d$n))
  p <- p + if (log_x) scale_x_log10(breaks = ns) else scale_x_continuous(breaks = ns)
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey40")
  p
}

pick_ns <- function(ns, k) {
  ns <- sort(unique(ns)); ns[unique(round(seq(1, length(ns), length.out = min(k, length(ns)))))]
}

# ---- the figures ----------------------------------------------------------------

fig_tpr <- function(scores, alpha) {
  d <- scores[scores$metric == "tpr" & is.na(scores$fc_bin), ]
  lines_over_n(summarise_over_seeds(d, c("dataset", "method", "n")),
               sprintf("True positive rate (padj < %g)", alpha), "Sensitivity",
               "Truth: consensus of >= 3 of 4 methods on all replicates of the dataset.") +
    coord_cartesian(ylim = c(0, 1))
}

fig_tpr_by_fc <- function(scores) {
  d <- scores[scores$metric == "tpr" & !is.na(scores$fc_bin), ]
  if (!nrow(d)) return(NULL)
  d$fc_bin <- factor(paste("|log2FC|", d$fc_bin), levels = paste("|log2FC|", unique(d$fc_bin)))
  s <- summarise_over_seeds(d, c("dataset", "method", "n", "fc_bin"))
  lines_over_n(s, "True positive rate", "Sensitivity by fold change",
               "Truth-DE genes binned by the truth's |log2FC|.",
               facet = facet_grid(dataset ~ fc_bin)) + coord_cartesian(ylim = c(0, 1))
}

fig_fdr <- function(scores, alpha) {
  d <- scores[scores$metric == "observed_fdr", ]
  lines_over_n(summarise_over_seeds(d, c("dataset", "method", "n")),
               sprintf("Observed FDR at padj < %g", alpha), "Observed vs nominal FDR",
               sprintf("Dashed line: nominal FDR %g. Runs that call nothing have no FDR and are left out.", alpha),
               hline = alpha)
}

fig_fdr_tpr_curves <- function(curves, n_panels = 4) {
  if (is.null(curves) || !nrow(curves)) return(NULL)
  ns <- pick_ns(curves$n, n_panels)
  c0 <- curves[curves$n %in% ns, ]
  m <- aggregate(cbind(tpr, fdr) ~ dataset + method + n + threshold, data = c0, FUN = mean)
  m <- with_levels(m)
  m$n_lab <- factor(paste0("n = ", m$n), levels = paste0("n = ", ns))
  m <- m[order(m$dataset, m$method, m$n, m$threshold), ]
  nominal <- m[sapply(m$threshold, function(t) any(abs(t - c(0.01, 0.05, 0.1)) < 1e-12)), ]
  ggplot(m, aes(fdr, tpr, colour = method, shape = method)) +
    geom_vline(xintercept = c(0.01, 0.05, 0.1), linetype = "dotted", colour = "grey60") +
    geom_path(linewidth = 0.7) +
    geom_point(data = nominal, size = 2.2) +
    facet_grid(dataset ~ n_lab) +
    method_scales(m$method) +
    scale_x_continuous("Observed FDR", limits = c(0, NA)) +
    scale_y_continuous("True positive rate", limits = c(0, 1)) +
    labs(title = "FDR-TPR curves",
         caption = paste("Points: padj thresholds 0.01, 0.05, 0.1 (dotted lines). A point left of",
                         "its dotted line means the FDR is controlled.\nCurves averaged over seeds at each threshold.")) +
    theme_bench()
}

fig_logfc_cor <- function(scores) {
  d <- scores[scores$metric == "logfc_pearson_truthde", ]
  lines_over_n(summarise_over_seeds(d, c("dataset", "method", "n")),
               "Pearson r with truth log2FC", "Accuracy of effect sizes",
               "Truth-DE genes only.")
}

fig_stability <- function(stab) {
  d <- stab[!is.na(stab$jaccard), ]
  if (is.null(d) || !nrow(d)) return(NULL)
  lines_over_n(summarise_over_seeds(d, c("dataset", "method", "n"), value = "jaccard"),
               "Jaccard index between seeds", "Stability of DE gene lists",
               "Pairwise Jaccard of called-gene sets between subsamples of the same n.") +
    coord_cartesian(ylim = c(0, 1))
}

fig_n_called <- function(scores, alpha) {
  d <- scores[scores$metric == "n_called", ]
  lines_over_n(summarise_over_seeds(d, c("dataset", "method", "n")),
               sprintf("Genes called (padj < %g)", alpha), "Number of DE genes called",
               facet = facet_wrap(~dataset, scales = "free_y"))
}

# P-value histograms for one dataset: methods as rows, chosen n as columns.
# `ns`: the n values to show; those not in the data are skipped, and without
# any left, up to 3 spread-out n values are picked.
fig_pvalue_hist <- function(hist, dataset, ns = c(2, 10, 20)) {
  h <- hist[hist$dataset == dataset, ]
  if (!nrow(h)) return(NULL)
  ns <- intersect(ns, sort(unique(h$n)))
  if (!length(ns)) ns <- pick_ns(h$n, 3)
  h <- h[h$n %in% ns, ]
  # Pool seeds; scale to density so a uniform distribution sits at 1.
  agg <- aggregate(count ~ method + n + bin_lower + bin_upper, data = h, FUN = sum)
  tot <- aggregate(count ~ method + n, data = agg, FUN = sum)
  agg$density <- agg$count / tot$count[match(paste(agg$method, agg$n), paste(tot$method, tot$n))] /
    (agg$bin_upper - agg$bin_lower)
  # Genes tested per run (mean over seeds), shown in each panel.
  per_run <- aggregate(count ~ method + n + seed, data = h, FUN = sum)
  genes <- aggregate(count ~ method + n, data = per_run, FUN = mean)
  agg <- with_levels(agg); genes <- with_levels(genes)
  agg$n_lab <- factor(paste0("n = ", agg$n), levels = paste0("n = ", ns))
  genes$n_lab <- factor(paste0("n = ", genes$n), levels = paste0("n = ", ns))
  ymax <- max(agg$density)
  ggplot(agg) +
    geom_rect(aes(xmin = bin_lower, xmax = bin_upper, ymin = 0, ymax = density),
              fill = "#257de0", colour = "white", linewidth = 0.25) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey35", linewidth = 0.4) +
    geom_text(data = genes, aes(x = 0.99, y = ymax * 1.22,
                                label = paste(format(round(count), big.mark = ","), "genes tested")),
              hjust = 1, vjust = 1, size = 3, colour = "grey30") +
    facet_grid(method ~ n_lab) +
    scale_x_continuous("Raw p-value", breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"),
                       expand = expansion(mult = 0.01)) +
    scale_y_continuous("Density (seeds pooled)", limits = c(0, ymax * 1.25),
                       expand = expansion(mult = c(0, 0))) +
    labs(title = paste("P-value distributions,", dataset),
         caption = paste0("Raw p-values of all tested genes, pooled over seeds; dashed line: uniform ",
                          "density. True DE genes form the spike at 0.\nDESeq2 tests all genes, the ",
                          "other methods only genes passing filterByExpr, so the number of genes tested differs.")) +
    theme_bench() +
    theme(panel.grid.major.x = element_blank(),
          panel.spacing = unit(0.9, "lines"),
          strip.text.y = element_text(angle = 0, hjust = 0))
}
