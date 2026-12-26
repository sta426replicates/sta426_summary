# sta426_summary

Omnibenchmark **summary** module for the STA426 replicate benchmark: a global
`gather` stage over every metrics node. It labels each run by dataset, method,
n and seed, then writes tables and figures. Written for omnibenchmark 0.8.x.
In 0.8 gather stages replace `metric_collectors`.

## Plan stanza

```yaml
- id: summary
  gather:
    from: [metrics.scores, metrics.calls]
  outputs:
    - {id: summary.metrics, path: metrics_long.tsv}
    - {id: summary.figures, path: figures.pdf}
  modules:
    - id: replicate_curves
      repository: {url: https://github.com/sta426replicates/sta426_summary, commit: ...}
      parameters:
        - {alpha: 0.05, tpr_target: 0.8, sub_stage: subsample}
```

## Interface

```
run.R --output_dir DIR --name ID \
      --output summary.metrics=PATH --output summary.figures=PATH \
      --from-files lineage.json \
      [--alpha 0.05] [--tpr_target 0.8] [--min_n wilcoxon=8] [--hist_n 2,10,20] [--note TEXT]
      [--data_stage data] [--sub_stage sub] [--de_stage de]
```

`lineage.json` is the gather manifest that ob 0.8 writes (version 2). Each
member lists its files and its full lineage: the **dataset** is the module id at
the `data` stage, the **method** the module id at the `de` stage, and **n** and
**seed** the parameters of the `sub` stage. Other stage ids: `--data_stage` etc.
Failed members go to `failed_runs.tsv`.

## Outputs (all in the node directory)

| File | Content |
|---|---|
| `metrics_long.tsv` (declared) | one row per run x metric x fold-change bin, labelled by dataset, method, n, seed |
| `figures.pdf` (declared) | every figure, one per page |
| `figures/*.png` | the same figures as PNGs |
| `curves.tsv`, `pvalue_hist.tsv` | FDR-TPR curve points and p-value histogram counts per run |
| `stability.tsv` | Jaccard index of called-gene sets for every pair of seeds, per dataset x method x n |
| `replicates_needed.tsv` | smallest n with mean TPR >= `tpr_target`, per dataset x method |
| `failed_runs.tsv` | runs that failed or had a failed input |

## Figures

| File | Shows |
|---|---|
| `01_tpr` | TPR at padj < 0.05 vs n, per dataset |
| `02_tpr_by_fc` | TPR by |log2FC| bin of the truth (dataset x bin) |
| `03_observed_fdr` | observed vs nominal FDR; runs that call nothing are left out |
| `04_fdr_tpr_curves` | FDR-TPR curves at four values of n |
| `05_logfc_correlation` | Pearson r of log2FC with the truth, truth-DE genes |
| `06_stability_jaccard` | Jaccard index between seeds |
| `07_n_called` | number of genes called |
| `08_pvalue_hist_<dataset>` | raw p-value histograms, method x n (`--hist_n`, default 2,10,20), with the number of genes each method tested |

Each method keeps a fixed colour and point shape in every figure
(`METHOD_ORDER` in `R/plots.R`). Labels are ASCII only, because Snakemake runs
modules without a UTF-8 locale and the PDF device drops other characters.

## Interpretation

`report/interpretation.Rmd` reads the summary directory. It prints headline
tables (e.g. the smallest n reaching TPR 0.8 per dataset and method) next to each figure,
with what to look for and a TODO for your interpretation. It is rendered by hand after
a run, not by the pipeline. `summary_dir` must be an absolute path:

```
Rscript -e 'rmarkdown::render("report/interpretation.Rmd",
              params = list(summary_dir = "/abs/path/to/out/summary/<node directory>"))'
```
