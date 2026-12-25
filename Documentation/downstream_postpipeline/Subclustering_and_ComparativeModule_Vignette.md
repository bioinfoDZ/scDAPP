# scDAPP downstream: cell types and subclustering

Two wrappers run composition, differential expression, pathway GSEA, and optional Milo on an integrated object from a finished scDAPP run.

`comparative_module()` keeps the clusters you already have and groups cells by a metadata column, such as called cell types. `subset_module()` keeps the clusters or cells you pass, reclusters that subset, and runs the same analyses on the new clusters.

Comparisons use the same `comps` table as the original run. See the [comparative designs cookbook](../Comparative_Designs.md).

## Load the object

```r
library(scDAPP)
scDAPP::attach_scDAPP_pipeline_libraries(load_risc = TRUE)
# scDAPP::r_package_test() does the same load and prints a version table

sobjint <- scDAPP::read_scdapp_object(
  "PATH/TO/PIPELINE/OUTPUT/multisample_integration/data_objects/Seurat-object_integrated.qs2"
)
sample_metadata <- read.csv("PATH/TO/sample_metadata.csv")
comps <- read.csv("PATH/TO/comps.csv")
```

`read_scdapp_object()` reads `.qs2` or `.rds`. The default pipeline save is `.qs2`. Pass `load_risc = FALSE` when the parent integration was not RISC.

The object needs `Code` and `Condition`. If your columns have other names, pass `sample_column` and `condition_column`.

`Pseudobulk_mode = TRUE` uses propeller, pseudobulk DE (EdgeR-LRT unless you set `DE_test`), and Milo. `FALSE` uses a chi-square composition test and Wilcoxon, and skips Milo. GSEA runs by default. ORA stays off unless `run_ora = TRUE`. The cutoffs for DEGs and pathways are `crossconditionDE_padj_thres`, `crossconditionDE_lfc_thres`, `crossconditionDE_min.pct` and `pathway_padj_thres`, with the same defaults as the pipeline. In pseudobulk mode, a sample is used in a group of cells if it has at least `crossconditionDE_min.cells` of them there (default 10). Both wrappers use these arguments the same way.

Results are written to joined tables with all comparisons and groups of cells. With `write_separate_tables = TRUE` (default), they are also written to separate files with the names and columns of v1.3.1. Most users may want to turn this off. See [Joined and separate tables](../Usage.md#joined-and-separate-tables).

## Cell types without reclustering

To compare called cell types on the clusters you already have, add a metadata column and pass it as `grouping_variable` to `comparative_module()`. This does not recluster.

```r
sobjint$Celltype <- plyr::mapvalues(
  sobjint$seurat_clusters,
  from = levels(sobjint$seurat_clusters),
  to = c("NK", "B", "Myeloid", "T")
)

cmp <- scDAPP::comparative_module(
  sobjint = sobjint,
  sample_metadata = sample_metadata,
  comps = comps,
  outdir = "celltype_comparisons",
  grouping_variable = "Celltype",
  Pseudobulk_mode = TRUE,
  species = "Homo sapiens"
)
cmp$de_results
cmp$composition
```

### Clusters of another stability cutoff

If `pcs_int` or `res_int` was `"auto"` in the pipeline, the object also has the clusters of the other `stability_cutoffs`. The report shows them in the section "Clusters at other stability cutoffs". The pipeline compares conditions only in the main clusters. To compare them in the others, pass their column:

```r
sobjint@misc$scDAPP$stability_cutoffs   # the column, PCs and resolution of each cutoff

cmp <- scDAPP::comparative_module(
  sobjint = sobjint,
  sample_metadata = sample_metadata,
  comps = comps,
  outdir = "comparisons_cutoff_0.6",
  grouping_variable = "RISC_Louvain_npc15_res0.9"   # as in that table
)
```

Milo and the UMAPs of the report then use the embedding that these clusters were made from.

### Details

Cells without a value in that column are left out, and a warning says how many. Milo uses the number of PCs that the clusters of the object were made with. The pipeline records it in the object, and in older objects it is read from the name of the cluster column, such as `RISC_Louvain_npc30_res0.5`. Set `pcs_int` to use another number.

Files go in `outdir`, using the same folder names as `multisample_integration/` in a pipeline run:

- `comparative_module_report.html`
- `compositional_proportion_analysis/`
- `differentialexpression_crosscondition/`, with the figures of each comparison in `plots/` when the report is made
- `pathwayanalysis_crosscondition/`
- `differential_abundance_Milo/` when Milo runs
- `overrepresentation_pathway_analysis/` when `run_ora = TRUE`

The report has the same sections, figures and tables as the main pipeline report, for the parts this function runs: UMAPs, composition, Milo, differential expression and pathways. A line at the top names the analyses that were not part of the run.

The return value holds the object, the grouping column, and the module results (`cmp$de_results`, `cmp$composition`, `cmp$pathways`, `cmp$milo`). `cmp$html` is the path of the report. If the report cannot be made, the function gives a warning, `cmp$html` is `NULL`, and the results are still returned. The same holds for `subset_module()`.

## Subclustering with `subset_module()`

`subset_module()` keeps the clusters or cells you pass, reclusters that subset, and runs the same comparative analyses on the new clusters.

`cluster_column` defaults to `seurat_clusters`. Use the integrated column from the parent run when that is the grouping you want to subset, for example `RISC_Louvain_npc40_res0.1`.

### Run it

```r
sub <- scDAPP::subset_module(
  sobjint = sobjint,
  sample_metadata = sample_metadata,
  comps = comps,
  outdir = "subset_cluster1",
  clusters = "1",
  cluster_column = "seurat_clusters",
  Pseudobulk_mode = TRUE,
  pcs_int = "auto",
  res_int = "auto",
  species = "Homo sapiens"
)
sub$sobj
sub$cluster_column
```

`clusters` is matched against `cluster_column`. Pass `cells` instead when you already have a vector of cell names. These are the names in the integrated object, such as `Control1_AAACCTGAGCAGCGTA-1`. Do not pass both.

### How the subset is reclustered

The parent method is read from `sobjint@misc$scDAPP$integration_method`. You can pass `integration_method` if that slot is missing.

**RISC.** The default keeps the parent `Integrated_RISC` assay. Variable genes, scaling, and PCA are computed on that assay, then neighbors and Louvain use the new PCA. This does not call RISC again. The new metadata column is `RISC_subset_npc{pcs}_res{res}`.

`pcs_int` or `res_int = "auto"` selects those values with the same bootstrap used by the pipeline: subsample cells, refit PCA, cluster, and score ARI and Jaccard. Each replicate refits that PCA. It does not re-integrate. `stability_numreps` is the number of replicates (default 50). `stability_cutoffs` and `stability_main_cutoff` work as in the pipeline: the comparisons use the clusters of the main cutoff, and those of the other cutoffs are more columns of `sub$sobj`, listed in `sub$stability_cutoffs`. The sweep is saved under `outdir/cluster_stability/`.

Pass `reintegrate = TRUE` to split the subset back into samples and run RISC again instead of re-embedding.

**Harmony, CCA, RPCA, and both SCT methods.** The subset is split by sample and passed through `run_integration()`. `pcs_int` or `res_int = "auto"` uses that method's integration stability sweep. `reintegrate = FALSE` is only allowed for RISC.

### What is written

Files go in `outdir`, using the same folder names as `multisample_integration/` in a pipeline run:

- `subset_module_report.html`
- `data_objects/subset_object.qs2` (`saving_algorithm = "RDS"` writes `.rds`)
- `cluster_stability/` when PC or resolution is `"auto"`
- `markergenes_subsetclusters/`, the marker genes of the new clusters
- `compositional_proportion_analysis/`
- `differentialexpression_crosscondition/`, with the figures of each comparison in `plots/` when the report is made
- `pathwayanalysis_crosscondition/`
- `differential_abundance_Milo/` when Milo runs
- `overrepresentation_pathway_analysis/` when `run_ora = TRUE`

The report again has the sections of the main pipeline report. It adds the marker genes of the new clusters, the stability sweep and the clusters of the other cutoffs when PC or resolution is `"auto"`, and the label transfer section when the object has a `predictions` assay.

The return value also holds the subset object, the new cluster column, the marker genes (`sub$markers`), and the module results (`sub$de_results`, `sub$composition`, `sub$pathways`, `sub$milo`).

## Earlier guide

The manual recluster-then-call-each-module walkthrough from before v2 is [here](Subclustering_and_ComparativeModule_Vignette_prior_to_v2.md).
