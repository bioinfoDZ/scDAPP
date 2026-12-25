# scDAPP single-cell RNA-seq analysis pipeline usage

This pipeline will perform individual QC and clustering, label transfer from a reference scRNAseq dataset to guess cell types (optional), multi-sample batch-correction/"integration", and cross-condition compositional (cell proportion) analysis and differential expression (DE) analysis. 

If multiple replicates are present (ie WT 1 and WT2 vs KO1 and KO2), this pipeline can make use of pseudobulk methods for compositional analysis and DE.

Multi-condition comparisons (condition A vs B vs C, ie WT vs KO vs Drug), and as of V2.0, complex designs (adjusting for confounders, interaction models, and repeated sampling) are supported.


<br />

# Usage


If you run into any issues, you can check the [common bugs and fixes FAQ](CommonBugs.md). If the error is not reported there, please save the error message and open a Github Issue in this repository.



Minimally, this pipeline needs three inputs: the raw UMI counts data in .h5 files or Seurat objects, a file called `sample_metadata.csv` that contains info about the samples, and a file called `comps.csv` that tells the pipeline which cross-condition comparison to perform.


![](../images/scDAPPv2_F2.png)


<br />

# Prep the required files

### 1. `datadir`: raw UMI count matrices directly from Cellranger outputs, or a folder of Seurat objects

#### Option 1: Run directly on Cellranger output (ie folders containing .h5 files)

Run Cellranger and keep the output folders from all samples together in a single folder.
The parameter `datadir` is the path to a folder containing the Cellranger outputs.

Cellranger produces many output files for each sample. Minimally, the folders in `datadir` must contain one item, the file called "filtered_feature_bc_matrix.h5". For example, if you have four samples, you will need (or if you have run Cellranger, already have) a folder with four sub-folders with the sample names. `datadir` should be the path pointing to folder holding everything. It will search the subfolders for the "filtered_feature_bc_matrix.h5" files. The sample names (sample sub-folder names) should match the "Sample" column of the `sample_metadata.csv` file as explained below.



#### Option 2: Inputting Seurat Objects: `input_seurat_obj = T`

Alternatively, the pipeline accepts Seurat objects if `input_seurat_obj` is set to TRUE. This can be useful for hashed/multiplexed samples, pre-filtered samples, or published data for which .h5 files are not easily available.

Save each Seurat object as individual .rds files using the `saveRDS()` R command or .qs2 files using the "qs2" library: `qs2::qs_save()`. Each sample should be named "SampleXYZ1.rds" and so on. The sample names should match the "Sample" column of the `sample_metadata.csv` file as explained below. The pipeline will use the "RNA" assay and the "counts" layer/slot of the Seurat objects.

The pipeline needs these cell metadata columns for itself: `Barcode`, `RawBarcode`, `Code`, `Sample`, `Condition`, `scBarcode`, `barcodes`, `Set`, `UMI`, `nGene`, `mito`, `sizefactor` and `Cluster`. If your objects already have columns with these names and other values, they are kept as `input_Barcode`, `input_Cluster` and so on. How cells are named in the output is explained in [Cell names](#cell-names).

For [hashed](https://cite-seq.com/cell-hashing/) or [multiplexed](https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/running-pipelines/cr-3p-multi) inputs, this option can also be used. We recommend splitting all of the samples apart into separate Seurat objects even if they are from the same hash / CMO pool, thus, batch correction occurs 

Additionally, as of v1.3.1 (released mid May 2025), you can now pre-compute QC-related metrics like "percent.mito", "percent.hemoglobin" or "Phase" in the input Seurat objects, thus allowing you to pass these to the automated QC steps if using Seurat objects as input. This is useful for working with organisms besides human/mouse (for which the pipeline will auto-detect gene symbols for mitochondrial and hemoglobin genes).

<br />

### 2. `sample_metadata`: sample information

The parameter `sample_metadata` is a path to a .csv file, or a data frame, that looks like this:

```
Sample,Condition,Code
SampleXYZ1,Control,Control1
SampleXYZ2,Control,Control2
SampleABC1,KO1,KO1_1
SampleABC2,KO1,KO1_2
SampleJKL1,KO2,KO2_1
SampleJKL2,KO2,KO2_1
```

The **Sample** column here must correspond to either of the following:
1) Each Sample must match some folder names in `datadir` if `input_seurat_obj` is set to FALSE (Cellranger input). For example, `datadir` is a path to a folder with some sub-folders called SampleXYZ1, SampleXYZ2, etc. Each selected folders will be searched for a"filtered_feature_bc_matrix.h5" file.
2) Or, each Sample must match the names of the Seurat objects if `input_seurat_obj`. If so, `datadir` will instead be a path to a folder containing Seurat objects saved like SampleXYZ1.rds, SampleXYZ2.rds, etc.

The **Condition** column denotes which experimental or biological "conditions" of particular interest in comparative analysis the samples belong to. These can be used to setup comparisons as per the `comps` file explained further below.

The **Code** column is optional and can be used to give nicknames to samples if the sample names are ugly. If not provided, "Code" will be set to "Sample_Condition", ie SampleXYZ1_Control in the example above.

You can add other biological or technical variables as columns, such as `Batch`, `Genotype`, `Patient` or `Age`, and use them in comparisons (see `comps` below). Every column is also added to the integrated Seurat object.

**The order of groups matters.** The first group in each column is its baseline, and the order is used in plots and colors.

- In a .csv file, groups are ordered by first appearance, so put control samples in the first rows. The rows also set the order of samples in plots.
- In a data frame, factor levels are used. This is the way to set the order yourself:

```
sample_metadata <- read.csv('path/to/sample_metadata.csv')
sample_metadata$Condition <- factor(sample_metadata$Condition, levels = c('Control', 'KO1', 'KO2'))
```

Columns with numbers, such as `Age`, are fitted as a straight-line trend. `Condition`, and columns used for pairing, are always treated as groups.



<br />


### 3. `comps`: tell the pipeline which cross-condition comparisons to perform

The parameter `comps` is a path to a .csv file, or a data frame. It is required. Minimally, it looks like this:

```
c0,c1
Control,KO1
Control,KO2
KO1,KO2
```
Each row compares **c1** (test) with **c0** (reference). A positive logFC means higher expression, or a higher cell-type proportion, in c1. (Files from before v2, with columns `c1,c2`, still work. `c2` is renamed to `c0`.)

Optional columns:

- `formula`: the model. Default `~ Condition`. Use it to adjust for batch or age, to study interactions, or to pair samples.
- `contrast`: what to compare, written with group names, such as `KO1 - Control` or `(KO1 + KO2)/2 - Control`. Use it instead of `c0` and `c1`. It works the same way for every `DE_test`.
- `label`: names the outputs. Comparisons of two groups are named automatically.

To check both tables and see what each row tests, before starting a long run:

```
scDAPP::preflight_comparisons(
  sample_metadata = 'path/to/sample_metadata.csv',
  comps = 'path/to/comps.csv',
  Pseudobulk_mode = TRUE
)
```

For worked examples (batch, interactions, pairing, averages, time courses), see [Comparative_Designs.md](Comparative_Designs.md).



<br />
<br />

# Running the pipeline

We will invoke the pipeline from the unix terminal as below.

### 1. first create a file called pipeline_runner.R containing the following:

```
# test packages (attach_scDAPP_pipeline_libraries + version table)
scDAPP::r_package_test()

# run pipeline with options
scDAPP::scRNAseq_pipeline_runner(
               datadir = 'path/to/cellranger/outputs',
               outdir = 'path/to/output/folder',
               sample_metadata = 'path/to/sample_metadata.csv',
               comps = 'path/to/comps.csv',
               Pseudobulk_mode = T, #set to F if no replicates

               use_labeltransfer = F,
               refdatapath = 'path/to/reference/Seuratobject_SCTnormalized.rds',
               m_reference = 'path/to/reference/reference_FindAllMarkers.rds',

               species = 'Homo sapiens', # this is for pathway analysis and celltype annotation; see msigdbr::msigdbr_species()

               # integration_method = 'RISC',  # or CCAIntegration, HarmonyIntegration, etc.
               # run_msigdb_celltype_ora = TRUE,  # requires clusterProfiler (default TRUE)

               workernum = 8, # set to number of samples or less; on HPC, match cpus-per-task
               input_seurat_obj = F
               )

```

### 2. Next, execute the R file from unix terminal (bash, zsh, etc) with the following commands:

```
#run the pipeline runner script
R CMD BATCH --no-save --no-restore pipeline_runner.R
```

It will produce a log file called `pipeline_runner.Rout`, which you can monitor, for example via the command `tail -f pipeline_runner.Rout`


<br />

### Running on HPC systems

On HPC, it can work by submitting a job, which runs the R script “pipeline_runner.R”, which in turn runs the .Rmd file.


Below is an example SLURM HPC submission script.

Note fields you may want to edit related to cores, time and memory requests of the job. See [Computing Resource Allocation](#computing-resource-allocation) for resource requirement estimation for cores, memory, and time.
- `cpus-per-task`: number of cores for parallelization. Set this equal to `workernum` in the pipeline_runner.R file.
- `t`: the time you are requesting for the job.
- `mem`: how much RAM the job should be given.
- The `mem` and `t` values in this example suit a small run (about 6 samples, no stability sweep). For larger runs, set them from the [table of test runs](#memory-and-time-allocation).
- `p`: the name of the SLURM partition you are submitting to. This will vary based on your HPC. See your HPC's guides or ask the admins for advice for how to pick this, based on the requested resources above.

```
#!/bin/bash
#SBATCH -p normal
#SBATCH --job-name=scDAPP
#SBATCH -N 1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=100gb
#SBATCH -t 48:00:00
#SBATCH -o /path/to/job/report/%x-%A_%a.out



#my conda
# you may need to install your own local conda on HPC
# https://docs.conda.io/en/latest/miniconda.html
source /gs/gsfs0/home/aferrena/packages/miniconda3/miniconda3/etc/profile.d/conda.sh

#activate conda env
# see detailed install instructions for this conda env
conda activate 2026_scdappv2

#run R file 
# assumes there is the file "pipeline_runner.R" in the current working directory
rfile=pipeline_runner.R

echo Submitting $rfile

R CMD BATCH --no-save --no-restore $rfile

conda deactivate


printf '\n\n\nAll Done!!!\n\n\n'


echo $SLURM_JOB_NAME
echo $SLURM_JOB_ID
```


If you put the script above in a file called submit_scDAPP.sh, you can run it via: `sbatch submit_scDAPP.sh`

Note that this will create a file with extension ".Rout" with a log of the pipeline. The normal sbatch output log files will probably be empty. This is due to the way `R CMD BATCH` works.


### Running on powerful servers without HPC

If your computer has high memory and can keep running for hours, you can execute from Unix command line (bash, zsh) like so:

```
nohup R CMD BATCH --no-save --no-restore pipeline_runner.R &
```


<br />
<br />

## Key options:

scDAPP has some complex but very useful analysis modes which may greatly facilitate / affect interpretation of the results, which are detailed below.

<br />

### 1. `use_labeltransfer`: Cell type prediction with Label Transfer

Label transfer from a single-cell RNA-seq dataset to guess the cell types detected in your data is supported in the pipeline as an option. To use it, you need two files:

- `refdatapath` string, path to a Seurat object .rds file, pre-processed with `Seurat::SCTransform()`, with a column called "Celltype" in its meta.data. Ignored if `use_labeltransfer = F`
- `m_reference` string, path to .rds file containing output of `Seurat::FindAllMarkers` run on the reference object specified above. Ignored if `use_labeltransfer = F`

Once you have these, set `use_labeltransfer = T` and provide the paths with the parameters above.

To select a label transfer reference, it is recommended to use a tissue as similar as possible, from the same species. There are "atlas" databases such as Tabula Muris or Human Cell Atlas that may have the tissue you need. Alternatively, you can search for published datasets from papers, but you need to make sure these provide information about cell type in their metadata, or else you need to redefine it yourself using the paper's markers. **Make sure to carefully interrogate all label transfer results, you should view them as data-driven suggestions rather than definitive cell type annotations.**

<br />

### 2. `integration_method`: Which integration method to pick

scDAPP v2.0 allows you to select from a suite of intergration methods: `RISC` is the default.

`RISC_Fast` runs the same RISC workflow (reference sample, RPCI embedding, OLS correction, Louvain clustering, the same assays and outputs) with two differences:

- **Vectorized computation.** `RISC::scMultiIntegrate()` builds a dense reference-cells × all-cells matrix and fits its OLS correction one gene at a time. `RISC_Fast` computes the same embedding from a much smaller matrix and the same OLS correction in one pass. In the stability sweep it skips the OLS correction (clustering never reads it), computes one reference SVD per bootstrap replicate for every PC count, and builds each neighbour graph once for all resolutions. This is what makes large stability sweeps practical.
- **No eigen adjustment.** With its default `adjust = TRUE`, RISC builds `pcs - ceiling(pcs / 10)` components when `pcs` is above 10 (15 → 13, 50 → 45), while scDAPP clusters and runs UMAP on `pcs` columns. The extra columns carry no signal: they are arbitrary directions with zero singular value, and they change when the random seed changes. `RISC_Fast` builds exactly `pcs` components and uses all of them.

At 10 PCs or fewer, `RISC_Fast` gives the same embedding and clusters as `RISC`. Above 10 PCs the embedding is wider by `ceiling(pcs / 10)` real components and has no noise columns, so clusters and stability scores differ from `RISC` runs. Do not mix `RISC` and `RISC_Fast` results.

We compared the two methods at `pcs_int = 10` and `res_int = 0.5` on 6 samples (40,610 cells, one comparison), running each method twice. The embedding matched up to the sign of each component (largest difference after flipping signs: 1.9e-15), and every cell had the same 10 nearest neighbours. Clusters were identical (17 in both, ARI = 1), the `Integrated_RISC` assay and cluster markers matched to within about 1e-13, and the pseudobulk DE, Milo and propeller output files were byte-identical. The integrated UMAP was the one visible difference: the median cell moved 0.31 units on a layout about 25 units wide. UMAP amplifies the tiny numerical differences between the two embeddings, and nothing downstream reads the UMAP. Each method's own rerun gave a bit-identical UMAP. `RISC_Fast` also stores only `pcs` columns in the `pca` reduction, where `RISC` stores 50. No step reads past column `pcs_int`.

In that test, `RISC_Fast` finished in 33 minutes and `RISC` in 43 minutes. The integration step took 6.5 versus 16.6 minutes, and peak memory was about the same. The difference grows with the stability sweep: see [Memory and Time Allocation](#memory-and-time-allocation).

For `HarmonyIntegration`, `CCAIntegration`, `RPCAIntegration`, `CCAIntegration_SCT`, and `RPCAIntegration_SCT`, integration uses Seurat v5 `IntegrateLayers` on a merged object (no RISC reference sample). Batch-corrected signal is stored in **reductions**, not a merged `integrated` expression assay; see [Integration assays and reductions](#integration-assays-and-reductions). Run times are in [Integration runtime expectations](#integration-runtime-expectations).


#### `risc_reference`: RISC reference selection (`integration_method = "RISC"` or `"RISC_Fast"` only)

When using RISC integration, the pipeline runs the ["Robust Integration of Single Cell RNA-seq" (RISC)](https://www.nature.com/articles/s41587-021-00859-x) workflow via the [RISC R package](https://github.com/bioinfoDZ/RISC).

RISC requires a reference sample: RPCI uses that sample's gene eigenvectors as the global frame. `risc_reference` is either a method keyword or a sample name:

- `"autoV2"` (default; also used when the argument is omitted or `NULL`) — after a KS outlier veto, rank samples by the product of the three RISC `InPlot` scores (**cluster score × Stv / mean KS**; higher is better). This is the recommended automatic choice.
- `"auto"` (alias `"autoV1"`) — legacy heuristic: size-weighted Seurat cluster count times cluster-moderated expression variance. Kept for reproducing older runs; it does not apply the KS veto.
- A sample `Code` or `Sample` name — that sample is used as the reference. An unmatched name is an error (no silent fallback).

The HTML report still shows InPlot. If the starred sample is not the one you would pick from those three panels, set `risc_reference` to that sample's `Code` and re-run.

<br />

### 3. `pcs_int` and `res_int` = "auto": Stability-based selection of integrated clustering parameters

In v2.0, we introduced a data-driven approach for the selection of key parameters that affect the final integrated clustering.

Clustering uses `pcs_int` principal components (default 30) and `res_int` Louvain resolution (default 0.5). Set either argument, or both, to "auto" to run a bootstrap stability sweep before the final integration. 

Each candidate is clustered on the full data and on repeated subsamples (50 replicates of 80% of cells, by default). Its stability score is an equal-weight average of the mean adjusted Rand index and the mean per-cluster Jaccard index. The PC grid is `stability_sweep_maxPCs` (5, 10, 15, 20, 25, 30, 40, 50) and the resolution grid is `stability_sweep_res` (0.1 to 1.5 in steps of 0.2). `stability_numreps` and `stability_propcells.perrep` change the bootstrap, and `stability_workernum` sets the cores for the sweep (default `workernum`). The full default grid can take many hours to run.

The highest score nearly always belongs to a few large clusters, because small clusters are harder to find again in a subsample. The score is therefore used as a minimum, with two settings:

- `stability_cutoffs` (default `c(0.6, 0.75, 0.9)`): for each cutoff, the setting with the most clusters is taken among those that reach it. A cluster only counts if it is reproducible, which means a mean Jaccard overlap of at least 0.6. With equal numbers, the higher score wins.
- `stability_main_cutoff` (default 0.75): the cutoff whose clusters are the main ones. They are used for markers, composition, Milo, DE, pathways and ORA.

The clusters of all cutoffs are columns of the integrated object, such as `RISC_Louvain_npc30_res0.9`. `seurat_clusters` has the main ones. A cutoff with another number of PCs also has its own embedding and UMAP in the object, with names that end in `_npc<PCs>`. `sobjint@misc$scDAPP$stability_cutoffs` lists the setting, the column and the reductions of each cutoff. The HTML report shows the scores in the section "Automated integration parameter sweep". The section "Clusters at other stability cutoffs" has the UMAP, the marker genes and the cell types of the other clusters, and shows how they relate to the main ones.

If you prefer the clusters of another cutoff, there are two ways, and neither needs another sweep:

- Run `comparative_module()` on the integrated object, with the column of that cutoff as `grouping_variable`. The results of the pipeline stay as they are. See the [vignette](downstream_postpipeline/Subclustering_and_ComparativeModule_Vignette.md).
- Run the pipeline again in the same `outdir` with another `stability_main_cutoff` or other `stability_cutoffs`. The sweep is reused. If the main clusters change, the final integration and everything after it are done again.

If no setting reaches a cutoff, the one with the highest score is used, and the report says so. `stability_cutoffs = NULL` takes the highest score, without cutoffs.

Scores, plots and the clusters of every setting are written to "multisample_integration/cluster_stability". `perparam_meanscores.csv` has the score and number of clusters of every setting, and `stability_cutoffs.csv` those that are used.


<br />

### 4. `run_msigdb_celltype_ora`: map cluster markers to published celltypes

Annotating clusters to biological celltypes is the main bottleneck of single-cell trancriptomics. In addition to label transfer (detailled above), we have introduced a second strategy to guide you through this step.

`run_msigdb_celltype_ora` (default TRUE) tests per-sample and integrated cluster markers for enrichment in [MSigDB C8 cell-type signatures](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp#C8). Each cluster contributes markers with p_val_adj below `msigdb_celltype_ora_marker_padj_thres` (default 0.05), ranked by marker score, up to `msigdb_celltype_ora_top_markers genes` (default 100). A cluster is skipped if fewer than 7 genes remain. "clusterProfiler::enricher()" keeps signatures whose q-value is below pathway_padj_thres (default 0.1; the same cutoff used for cross-condition pathway tests). Gene sets come from the species in `species` (default "Homo sapiens"), using the cached MSigDB table in `msigdbr_cache_dir`. Set `run_msigdb_celltype_ora` = FALSE to skip the step. It requires clusterProfiler, and marker gene IDs need to be the same symbols msigdbr uses. Tables and a summary dot plot (up to 5 signatures per cluster) are written under individualsample_analysis/celltype_marker_prediction/ and multisample_integration/celltype_marker_prediction/. Per-sample results are also combined in individualsample_analysis/celltype_marker_prediction/all_samples_ora_results.csv. The HTML report prints the dot plots. 

These results are signature enrichments of the marker lists, not a definitive cell-type assignment.


<br />
<br />




# All pipeline parameters

All parameters will be explained below.

## Key input/output parameters

These parameters are required to run the pipeline and tell it where the data is and where to save the report.

- `datadir` string, path to folder containing Cellranger output folders for each sample
- `outdir` string, path to output folder, will be created if doesn't already exist
- `sample_metadata` data frame, or path to a .csv file, containing at least two columns: "Sample", matching exactly the sample names in `datadir`, and "Condition", giving the experiment status of that sample, such as WT or KO, Case vs Control, etc. Optionally, can provide a third column "Code" giving a nickname for each sample; this is set to "Sample_Condition" for each sample if not.
- `comps` data frame, or path to a .csv file, with one comparison per row: **c0** (reference) and **c1** (test), or a `contrast`. Optional `formula` and `label`. Legacy `c2` is accepted as alias for `c0`.
- `input_seurat_obj` T/F. If true, will read in Seurat object .rds or .qs2 from `datadir` with names matching the sample column of `sample_metadata`. Ie, if datadir contains objects called "Sample1.rds", "Sample2.rds", and psuedobulk_metadata has "Sample1" in the Sample column, only Sample1.rds will be read in. Useful for data with some pre-filtering, preprocessing or hashed data input.


## Key analysis parameters

These parameters allow for control of sophisticated analysis methods.

- `use_labeltransfer` T/F, whether to use labeltransfer for cell type prediction, default = F
- `refdatapath` string, path to a Seurat object .rds file, pre-processed with `Seurat::SCTransform()`, with a column called "Celltype" in its meta.data. Ignored if `use_labeltransfer` = F.
- `m_reference` string, path to .rds file containing output of `Seurat::FindAllMarkers` run on the reference object specified above. Ignored if `use_labeltransfer` = F

- `integration_method` - character, default `RISC`. One of `integration_method_choices()`: `RISC`, `RISC_Fast` (see [`integration_method`](#2-integration_method-which-integration-method-to-pick)); Seurat v5 `CCAIntegration`, `RPCAIntegration`, `CCAIntegration_SCT`, `RPCAIntegration_SCT`, and `HarmonyIntegration`. See **Integration method dependencies**, **Integration assays and reductions**, **Cross-condition DE and integration method**, and **Integration runtime expectations** below.

- `risc_reference` - string; RISC reference (RISC integration only). Default `"autoV2"` (product of InPlot cluster × Stv / mean KS, after a KS veto). `"auto"` / `"autoV1"` is the legacy heuristic. A `Code` or `Sample` name forces that reference for the stability sweep and the final integration.

- `Pseudobulk_mode` - T/F. Sets the cross-conditional analysis mode: TRUE is replicate-aware, FALSE is non-replicate aware.
- `DE_test` - string, default is 'EdgeR-LRT' when Pseudobulk_mode is set to True, or 'wilcox' when Pseudobulk_mode is False. For pseudobulk can be "EdgeR-LRT", "EdgeR-QLF", "DESeq2", or "Dream" (paired mixed models via `variancePartition`; requires `(1|var)` in `comps$formula`). `EdgeR-QLF` uses the same comps/contrasts as `EdgeR-LRT` (quasi-likelihood F-test; see [Comparative_Designs.md](Comparative_Designs.md) §2). For single-cell mode, most of the tests supported by the "test.use" argument in the FindMarkers function in Seurat; see `?Seurat::FindMarkers` for more. Note the Seurat "roc" test is not included, and some additional packages like DESeq2 or variancePartition may require installation.


- `species` string, for example 'Homo sapiens' or 'Mus musculus', default = 'Homo sapiens'; this is for pathway analysis and marker-based cell annotation. Supported species for ortholog mapping are listed in `msigdbr::msigdbr_species()`. If your study organism is not listed, you may still run the pipeline using the closest available species for pathway gene symbols, but interpret pathway results accordingly.

- `msigdbr_cache_dir` optional string; directory for cached MSigDB pathway tables (prepared subset used by GSEA/ORA). Default `NULL` uses, in order: `XDG_CACHE_HOME/scDAPP` when that environment variable is set; otherwise `tools::R_user_dir("scDAPP", "cache")` (on macOS typically `~/Library/Caches/R/scDAPP`). An empty `XDG_CACHE_HOME` is normal on macOS. If none of those locations are writable, the pipeline falls back to `{outdir}/msigdbr_cache` with a warning.

- `run_msigdb_celltype_ora` - T/F, default is TRUE. Whether to run marker-based cell annotation via ORA of per-sample and integrated cluster markers against MSigDB cell-type signature gene sets. Uses up to the top 100 markers per cluster (by score) with `p_val_adj` below `msigdb_celltype_ora_marker_padj_thres`. Saves CSV tables and a summary dotplot PDF under `{outdir}/individualsample_analysis/celltype_marker_prediction/` and `{outdir}/multisample_integration/celltype_marker_prediction/`. A combined per-sample table is written as `individualsample_analysis/celltype_marker_prediction/all_samples_ora_results.csv`. Requires clusterProfiler.
- `msigdb_celltype_ora_marker_padj_thres` - numeric, default 0.05. Adjusted p-value cutoff for cluster marker genes included in MSigDB cell-type ORA.
- `msigdb_celltype_ora_top_markers` - integer, default 100. Maximum markers per cluster (after padj filter) ranked by marker `score`.

- `run_ORA` - T/F, default is F. Whether to run OverRepresentation Analysis (ORA) using fisher exact tests as implemented in `clusterProfiler::enricher()`. clusterProfiler must be installed for this. The background is the genes that were tested in the cluster. Saves tables, and shows the top pathways of each comparison in the report.


- `run_MILO` - T/F, default FALSE. When TRUE and `Pseudobulk_mode` is TRUE, run neighborhood differential abundance with [Milo](https://github.com/MarioniLab/miloR) after the cluster compositional section. Requires Bioconductor `miloR` (`BiocManager::install("miloR")`). The graph is built on the integrated clustering embedding. Each `comps` row is one contrast, using the same formula and contrast as pseudobulk DE. Log fold changes are log2. Formulas with `(1|Patient)` need a miloR version with a fix from December 2026: see [Installation.md](Installation.md#paired-samples-with-milo). Results and plots are saved under `multisample_integration/differential_abundance_Milo/`. The HTML report prints the size histogram, and for each comparison a beeswarm, a UMAP neighborhood graph, an MA plot, the top 20 neighborhoods with SpatialFDR below `milo_spatial_fdr`, a per-cluster count of all significant neighborhoods, and an alluvial plot plus two-way heatmap for those top 20 only. When `Pseudobulk_mode` is FALSE the section says Milo was skipped, because the test needs replicate samples.
- `milo_k` - `"auto"` (default) or a positive integer. `"auto"` sets k to `min(5 * n_samples, milo_k_max, n_cells - 1)`. That 5-per-sample rule is the Milo maintainer's neighborhood-size guideline. k is not shrunk to the smallest sample.
- `milo_k_max` - positive integer, default 100. Used only when `milo_k` is `"auto"`. If 5 times the sample count is larger, k is capped and the report says so. Pass an integer `milo_k` to go higher. Milo does not treat 50 as a maximum.
- Milo starts neighborhoods from a random 10% of the cells, or 5% from 30,000 cells on, as its guide suggests. There is no setting for this. The share used is in the report and in `milo_run_info.csv`.
- `milo_spatial_fdr` - numeric, default 0.1. Neighborhoods with SpatialFDR below this cutoff are reported as significant. SpatialFDR is a false-discovery rate that gives less weight to neighborhoods that share cells.

## QC filtering parameters

We apply an automated filtering approach to remove low-quality / dead cells.
By default, this will perform some baseline filtering removing cells with lower than 500 UMIs, 200 unique genes over 25% mito content, or over 25% hemoglobin content. Additionally, there is some automated filtering for the percent of mito, number of UMIs, and the "cell complexity", or the number of unique genes expected given the number of UMIs.
Finally, we use [DoubletFinder](https://github.com/chris-mcginnis-ucsf/DoubletFinder) to remove doublets.


- `min_num_UMI` - numeric, default is 500, if no filter is desired set to -Inf
- `min_num_Feature` - numeric, default is 200, if no filter is desired set to -Inf
- `max_perc_mito` - numeric, default is 25, if no filter is desired set to Inf
- `max_perc_hemoglobin` - numeric, default is 25, if no filter is desired set to Inf
- `autofilter_complexity` - T/F, default T, whether to filter cells with lower than expected number of genes given number of UMIs
- `autofilter_mito` - T/F, default T, whether to filter cells with higher than normal mito content
- `autofilter_nUMI` - T/F, default T, whether to filter cells with lower than normal UMI content
- `autofilter_medianabsolutedev_threshold` - numeric, default is 3, threshold for median abs deviation thresholding, ie cutoffs set to ⁠median +/- mad * threshold⁠
- `autofilter_loess_negative_residual_threshold` - numeric, cutoff for loess residuals applied in complexity filtering, default is -5, if you set it high (ie any higher than -2) you will probably remove many good cells.
- `doubletFinder` - T/F, default is T, whether to filter doublets with DoubletFinder
- `cluster_unfiltered` - T/F, default is F. If TRUE, run SCT and Louvain clustering (resolution 0.1) on the full unfiltered matrix before autofilter, enabling cluster-level QC diagnostics (alluvial plots, two-way table heatmaps, pre-filter marker heatmaps), and save `Unfiltered-SeuratObject-*` files under `individualsample_analysis/unfiltered_Seurat_objects/` (`.qs2` by default, `.rds` when `saving_algorithm = "RDS"`). When FALSE (default), autofilter runs on QC metadata only, skips pre-filter clustering for faster runs, and does not create `unfiltered_Seurat_objects/` or write unfiltered Seurat objects (QC summary PDFs and filtered objects are still produced).


Please note, as of v1.3.0 (after ~Jan 3 2025), it is now possible to pre-calculate some QC values and store them in the Seurat object metadata. These include `percent.mito`, `percent.hemoglobin`, and `Phase` (cell cycle phase). These can be calculated however you wish (such as with `Seurat::AddModuleScore()` or `Seurat::CellCycleScoring()`) and stored with these exact column names in the input Seurat object metadata. This can be useful if working with less common species, where gene names may differ a lot from typical human/mouse symbols for these QC metrics. Make sure to set `input_seurat_obj` to TRUE to use this. Note however that MSIGDBR has a limited set of compatible species with pathway genes. You can run `msigdbr::msigdbr_species()` in R to check the available species. If your species of interest is not on the list, you may consider still using the pipeline and selecting the species / taxon closest to your subject of study, but then using the pipeline outputs to run your own pathway analysis using the DEGs.



## Tunable analysis parameters


- `pcs_indi` integer, default = 30; number of PCs to use in individual sample processing / clustering
- `res_indi` numeric, default = 0.5; Louvain resolution for individual sample clustering via Seurat. Per-sample cluster markers are written under `individualsample_analysis/individualsample_clustermarkers/markers-PCs_{pcs_indi}-res_{res_indi}/`, in `all_samples_clustermarkers.csv` (one row per marker with a `Sample` column).
- `pcs_int` integer or `"auto"`, default = 30; number of PCs for integrated clustering. With `"auto"`, PCs are chosen by [bootstrap cluster stability](#3-pcs_int-and-res_int--auto-stability-based-selection-of-integrated-clustering-parameters) before the final integration run.
- `res_int` numeric or `"auto"`, default = 0.5; Louvain resolution for integrated clustering. With `"auto"`, resolution is chosen the same way. Either or both may be `"auto"`.
- `stability_outdir` optional; folder for stability CSVs and checkpoints (default: `<outdir>/multisample_integration/cluster_stability` when auto is used).
- `stability_numreps` bootstrap replicates for auto tuning (default 50).
- `stability_sweep_maxPCs` PC values tested when `pcs_int = "auto"` (default `c(5, 10, 15, 20, 25, 30, 40, 50)`).
- `stability_sweep_res` resolutions tested when `res_int = "auto"` (default `seq(0.1, 1.5, by = 0.2)`).
- `stability_propcells.perrep` fraction of cells per bootstrap (default 0.8).
- `stability_cutoffs` numbers between 0 and 1, default `c(0.6, 0.75, 0.9)`; stability scores for auto tuning. For each, the setting with the most reproducible clusters is taken among those that reach it. `NULL` takes the setting with the highest score.
- `stability_main_cutoff` one of `stability_cutoffs`, default 0.75; its clusters are used for markers, composition, Milo, DE, pathways and ORA.


- `RISC_louvain_neighbors` integer, default = 10; number of nearest neighbors to consider during clustering; see `RISC::scCluster()`


- `crossconditionDE_padj_thres` numeric; adjusted p value threshold for DEG counting and ORA gene sets; default 0.1 if `Pseudobulk_mode` is T, 0.05 if F (see `crosscondition_de_threshold_defaults()`).
- `crossconditionDE_lfc_thres` numeric; absolute LFC threshold for DEG counting and ORA; default 0 if pseudobulk, 0.25 if Wilcox.
- `crossconditionDE_min.pct` numeric; minimum fraction of cells that express a gene, for DEG counting and ORA. It is checked in the group where the gene is higher (`pct.1` if upregulated, `pct.2` if downregulated). Comparisons that are not between two groups, such as interactions, use `pct.max`: the gene must pass in at least one of the groups that are compared. Default 0.1 if pseudobulk, 0 if Wilcox. Pass `NULL` to use mode defaults.
- `crossconditionDE_min.cells` integer, pseudobulk only; a sample is used in the DE test of a cluster if it has at least this many cells there. Default 10. Each compared group then still needs two samples, and the model two residual degrees of freedom. Otherwise the cluster is not tested. With 1, every sample with cells is used. Samples with very few cells give noisy counts, which can cause many false DEGs.
- A cluster that could not be tested is shown as "not tested" with the reason, in the report and in the column `not_tested` of the `_numDEGs_summary.csv` file. In the `_all.csv` file, samples that were not used in a cluster have `NA` in their count columns.
- DEG thresholds are applied consistently via `count_crosscondition_degs()` and `filter_significant_de_results()` in the DE module, HTML report, and ORA.



**Parallelism:**

- `workernum` — workers for final RISC integration (`InPlot`, per-sample prep, `scMultiIntegrate`) and Dream pseudobulk DE.

## Computing Resource Allocation



### CPUs: parallelization to increase speed

Running with multiple CPU threads ("workers") can speed up the analysis, *especially if DoubletFinder is used*, but can cause the pipeline to fail due to overuse of memory.

- `workernum` integer, workers for final RISC integration (`InPlot`, `scMultiIntegrate`), per-sample parallel steps, and Dream DE, default = 1.
- `saving_algorithm` `"qs2"` (default) or `"RDS"`. `"qs2"` writes pipeline objects with the qs2 format, which is faster for large Seurat objects. Sample, reference, and marker inputs may be either `.rds` or `.qs2`.
- `write_separate_tables` T/F, default T; whether to also write the results in separate files per comparison and cluster, as v1.3.1 did. See [Joined and separate tables](#joined-and-separate-tables). Most users can set this to F.
- `stability_workernum` integer or NULL; workers for cluster-stability auto-tuning only (`pcs_int`/`res_int = "auto"`). Defaults to `workernum` when NULL. On HPC, request `max(workernum, stability_workernum)` CPUs when using auto tuning.

If on HPC, make sure to also request the appropriate number of CPUs, for example by adding the following two lines to the SBATCH header for 10 cpus:
```
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=10
```

Equivalent Sun Grid Engine / qsub command:
```
#$ -pe smp 10
```

Parallelization is across samples for QC, per-sample SCT/PCA, per-sample clustering and markers, and label transfer, so setting `workernum` higher than the number of samples will give diminishing returns. In label transfer, every worker needs memory for the whole reference object.



### Memory and Time Allocation

Run time and memory grow with the number of cells and comparisons, and most of all with the cluster-stability sweep (`pcs_int` or `res_int = "auto"`). These are from our test runs on an HPC cluster with 8 CPUs (`workernum = 8`), pseudobulk DE and Milo. Peak memory is the highest total memory use the cluster recorded for the job. Your numbers may differ with your data, nodes and SLURM configuration, so leave some headroom above these peaks.

| Samples (cells) | Comparisons | `integration_method` | Stability sweep | Run time | Memory requested | Peak memory |
|---|---|---|---|---|---|---|
| 6 (40,610) | 1 | `RISC` | no | 43 min | 160G | about 70 GiB |
| 6 (40,610) | 1 | `RISC_Fast` | no | 33 min | 160G | about 70 GiB |
| 47 (255,334) | 31 | `RISC_Fast` | yes | 73 h | 750G | 286 GiB |
| 47 (255,334) | 31 | `HarmonyIntegration` | yes | 74–81 h | 1000G | 511–595 GiB* |
| 47 (255,334) | 31 | `RISC` | no | about 35 h† | 500G | 269 GiB |
| 47 (255,334) | 31 | `RISC` | yes | did not finish (estimated 5 weeks) | 1000G | 341 GiB before it was stopped |

All runs except the last one finished successfully with the memory requested.

\* Measured before a fix that lowered memory use in pathway analysis, so current versions probably need less.

† Added up from two attempts, the second of which resumed from the first one's saved integration.

An earlier scDAPP version ran 24 samples (about 240,000 cells) on 10 CPUs in about 16 hours with about 150 GB of memory.

For RISC with the stability sweep on more than a handful of samples, use `RISC_Fast`.

Ask for memory like this on SLURM-based HPC schedulers:
```
#SBATCH --mem=400gb
```

The equivalent Sun Grid Engine / qsub request divides the total memory by the number of CPUs. For 400 GB over 8 CPUs, ask for 50 GB per CPU:
```
#$ -l h_vmem=50g
```

### Reproducibility

The pipeline sets a random seed (2022) at the start of the run. Steps that run in parallel worker processes set their own seed inside each worker, because a worker does not inherit the main session's seed. This covers RISC reference selection, the stability bootstrap, DoubletFinder (`doubletfinderwrapper(seed = 2022)`) and pathway GSEA (`pathwayanalysis_crosscondition_module(pathway_seed = 2022)`). The GSEA seed is set before each `fgsea()` call, so pathway results do not depend on `workernum`. In a test where each integration method ran twice on the same inputs, every output except pathway GSEA was already identical between reruns before the GSEA seed was added. Different package versions can still change results: two Harmony runs with the same settings gave 7 clusters under Seurat 5.5.1 and 8 under Seurat 6.0.1.


<br />

## Pipeline resume

Re-running the pipeline into an **existing** `outdir` can skip expensive stages when inputs match:

1. **Per-sample QC / processing** (including DoubletFinder, SCT, clustering, optional label transfer)
2. **Cluster-stability auto-tuning** (when `pcs_int` / `res_int` is `"auto"`)
3. **Integration** (loads saved Seurat / RISC objects and InPlot when present)

Caches live under `{outdir}/.scdapp_resume/` and are gated by fingerprints of `sample_metadata` (Sample/Code/Condition), the input files (size and content, not the date), the cells that passed the filters, and the QC, per-sample, and integration parameters. A new scDAPP version also makes a stage again if that version changed what the stage holds. **`comps` and DE/pathway/ORA settings are not part of the fingerprint** — comparative modules always re-run so HTML stays current. Changing a fingerprinted parameter invalidates that stage and all downstream stages. An unfinished stability sweep in `RawOuts/` is continued only if its cells and settings are the same, and is otherwise removed.

Copying a previous run into a new `outdir` (including `.scdapp_resume/`) also resumes matching stages. Sample-stage fingerprints do **not** include `integration_method`, so you can skip QC/label-transfer compute and redo integration (e.g. RISC → Harmony). Label-transfer **plots** still run: they reuse cached predictions and `m_reference`. To force a full recompute, use a **new empty** `outdir` or delete `{outdir}/.scdapp_resume/` (and optionally `multisample_integration/cluster_stability/RawOuts/` if present).

<br />

## Integration assays and reductions

Seurat v5 `IntegrateLayers` methods store batch-corrected coordinates in **reductions**, not in a merged `integrated` expression assay. After every integration method, the pipeline attaches a joined **`RNA`** assay with raw **`counts`** from per-sample matrices (for pseudobulk DE).

| `integration_method` | Cluster reduction | UMAP reduction | Default / plot assay | Integrated expression |
|----------------------|-------------------|----------------|----------------------|------------------------|
| `RISC`, `RISC_Fast` | `pca` | `umap` | `Integrated_RISC` | `Integrated_RISC` assay (log-normalized) |
| `CCAIntegration` | `integrated.cca` | `umap.cca` | `RNA` | reductions only |
| `RPCAIntegration` | `integrated.dr` | `umap.dr` | `RNA` | reductions only |
| `HarmonyIntegration` | `harmony` | `umap.harmony` | `RNA` | reductions only |
| `CCAIntegration_SCT` | `integrated.cca` | `umap.cca` | `SCT` | reductions on SCT PCA |
| `RPCAIntegration_SCT` | `integrated.dr` | `umap.dr` | `SCT` | reductions on SCT PCA |

Integrated cluster column names follow the pattern `{prefix}_npc{pcs_int}_res{res_int}` (for example `RISC_Louvain_npc30_res0.5` or `Integrated_CCA_npc30_res0.5`).

## Cross-condition DE and integration method

Cross-condition DE uses the integrated cluster column and assay settings from `resolve_integration_config()` (see `?scDAPP::resolve_integration_config`).

**Pseudobulk** (`Pseudobulk_mode = TRUE`): always **`RNA` assay, `counts` layer** — raw UMI counts from the concatenated per-sample matrix. This is the same for every `integration_method`; batch correction does not replace count data used by EdgeR or DESeq2.

**Wilcox** (`Pseudobulk_mode = FALSE`): expression assay and slot depend on `integration_method`:

| `integration_method` | Wilcox assay / slot |
|----------------------|---------------------|
| `RISC`, `RISC_Fast` | `Integrated_RISC` / `data` |
| `CCAIntegration`, `RPCAIntegration`, `HarmonyIntegration` | `RNA` / `data` |
| `CCAIntegration_SCT`, `RPCAIntegration_SCT` | `SCT` / `data` |

Integrated **cluster markers** use the `plot_assay` for each method. For SCT-based integration, the pipeline calls `PrepSCTFindMarkers()` before `FindAllMarkers()`, as recommended by Seurat.

<br />

## Integration runtime expectations

Integration of 2 samples with 500 cells each, on an M1 Max with 2 workers (Seurat 6.0.0, December 2026):

| Method | Time |
|--------|------|
| `HarmonyIntegration` | 8 s |
| `RPCAIntegration` | 9 s |
| `CCAIntegration` | 10 s |
| `RISC_Fast` | 14 s |
| `CCAIntegration_SCT` | 16 s |
| `RPCAIntegration_SCT` | 19 s |
| `RISC` | 43 s |

Run time grows with the number of samples and cells. In earlier versions, `RPCAIntegration_SCT` took about 50 minutes for two such samples, because of how scDAPP called Seurat. That is fixed.

With many batches from the same platform, RPCA is the more conservative choice ([RPCA vignette](https://satijalab.org/seurat/articles/integration_rpca)).

For quick integration checks, use `CCAIntegration` or `HarmonyIntegration`.

<br />
<br />

## Outputs and downstream

A full run (RISC, automatic PC and resolution selection, label transfer, cell-type marker ORA, pseudobulk DE, and Milo) writes this folder. Per-sample files are not listed one by one.

```text
outdir/
├── pipeline_parameters.csv
├── scRNAseq_clustering_integration.html
├── .scdapp_resume/                         # fingerprint cache; delete to force a full rerun
├── individualsample_analysis/
│   ├── qualitycontrol_filtering/
│   ├── processed_Seurat_objects/           # SeuratObject-{Sample}.qs2
│   ├── individualsample_clustermarkers/
│   ├── individualsample_plots/
│   ├── celltype_marker_prediction/         # per-sample ORA + all_samples_ora_results.csv
│   └── labeltransfer/
└── multisample_integration/
    ├── data_objects/                       # Seurat-object_integrated.qs2, RISC-object_integrated.qs2, integration_meta.qs2
    ├── cluster_stability/                  # perparam_meanscores.csv, stability_cutoffs.csv, plots/, reference/
    ├── integration_summaryplots/
    ├── markergenes_intclusters/            # intmarkers-npc{PCs}-res{resolution}.csv, for the clusters of each cutoff
    ├── celltype_marker_prediction/
    │   └── integrated/
    ├── labeltransfer/
    ├── compositional_proportion_analysis/  # composition_results.csv
    │   └── Propellertest/{label}/
    ├── differentialexpression_crosscondition/   # all / significant / summary CSVs
    │   ├── plots/{label}.pdf
    │   └── {label}/                            # separate tables
    ├── pathwayanalysis_crosscondition/
    │   ├── pathway_results.csv                 # flat GSEA table
    │   ├── DE_pathways_plot_objects_list.qs2   # same table only; plot objects are not saved
    │   └── {label}/                            # SummaryDotPlots.pdf, LeadingEdgeMeanHeatmaps.pdf (pseudobulk only), separate tables
    └── differential_abundance_Milo/{label}/     # da_results.csv, beeswarm, neighborhood graph, MA plot
```

`unfiltered_Seurat_objects/` is written only when `cluster_unfiltered = TRUE`. `overrepresentation_pathway_analysis/`, with `ora_results.csv`, is written only when `run_ORA = TRUE`. `cluster_stability/` is written only when `pcs_int` or `res_int` is `"auto"`. `differential_abundance_Milo/` is written only when `run_MILO = TRUE` and `Pseudobulk_mode = TRUE`. `labeltransfer/` is written only when `use_labeltransfer = TRUE`. Object files are `.qs2` by default; `saving_algorithm = "RDS"` writes `.rds` instead.

The .HTML file contains a report summarizing all steps and results of the analysis. Its **Run time** section lists wall-clock time for each code chunk in the order it ran, then the total hours for the whole report. Its **Warnings** section lists what was left out or could not be done, such as clusters without enough samples, and the log of the run has all messages. The folders contain information including plots, marker .csv files (which can be opened with Excel), and Seurat / RISC objects which can be used for downstream analysis.

### Joined and separate tables

The results of all comparisons and clusters are always written to one joined table per analysis. The columns `label` and `cluster` say which comparison and cluster a row belongs to, so one table can be filtered for any of them.

With `write_separate_tables = TRUE` (default), the same results are also written to separate files, one per comparison and cluster, with the file names and columns of v1.3.1:

| Analysis | Joined table, always written | Separate files, as in v1.3.1 |
|---|---|---|
| DE | `differentialexpression_crosscondition/crosscondition_DE_..._all.csv` and `..._significant.csv` | `{label}/{cluster}.csv` |
| Numbers of DEGs | `differentialexpression_crosscondition/crosscondition_DE_..._numDEGs_summary.csv` | `{label}_numDEGs_summary.csv` |
| GSEA | `pathwayanalysis_crosscondition/pathway_results.csv` | `{label}/{category}/{cluster}/pathwaytable.csv` |
| ORA | `overrepresentation_pathway_analysis/ora_results.csv` | `{label}/{category}/significantpathways_{cluster}.csv` |
| Composition | `compositional_proportion_analysis/composition_results.csv` | `Propellertest/{label}/CompositionAnalysis.csv`, or `2PropZtest/{label}/...` without replicates |
| Cluster markers of the samples | `individualsample_clustermarkers/markers-.../all_samples_clustermarkers.csv` | `{Code}_clustermarkers.csv` |

All information is in the joined tables. The separate files are kept for backwards compatibility, so that scripts made for v1.3.1 still find their files. Most users may want to set `write_separate_tables = FALSE`. Two details of the separate files:

- In the DE files, the count columns are those of the samples that are compared. A cluster that was not tested has no file, and `NA` in the summary, where v1.3.1 had 0.
- Values can differ from those of v1.3.1, because the analysis itself has changed.

### Cell names

Every cell is named `<Code>_<barcode>`, with the barcode as it is in your input, for example `Control1_AAACCTGAGCAGCGTA-1`. The name is the same in the objects of the samples, in the integrated Seurat object and in the RISC object, so cells can be matched between them by name. The first metadata columns are the same in every Seurat object:

- `Barcode`: the name of the cell
- `RawBarcode`: the barcode as in your input
- `Code`, `Sample`, `Condition`: from `sample_metadata`
- `orig.ident`: the same as `Code`

The barcode is not changed or shortened, because published data has barcodes of many forms. To find the sample or the barcode of a cell, use the columns and do not split the name. Objects made with earlier versions can have other cell names.

### Assays and layers

Assays and layers in the integrated Seurat object at `multisample_integration/data_objects/Seurat-object_integrated.qs2` depend on `integration_method`:

**All methods**
- **RNA** assay: `counts` = concatenated raw UMI counts from all samples (non-batch-corrected). Used for pseudobulk DE. `data` = log-normalized values from `NormalizeData()` on those counts.
- **predictions** assay (optional): [label transfer](https://satijalab.org/seurat/articles/integration_mapping) scores when `use_labeltransfer = TRUE`.

**`integration_method = "RISC"`**
- **Integrated_RISC** assay: `data` = batch-corrected log-normalized matrix from RISC; `counts` ≈ `expm1(data)`. Primary assay for plotting and Wilcox DE on RISC runs. The dot plots of pseudobulk DEGs show the RNA counts.
- **RISC-object_integrated.qs2** in the same folder holds the native RISC object.

**Seurat integration methods** (`CCAIntegration`, `RPCAIntegration`, `HarmonyIntegration`, `*_SCT`)
- Batch correction lives in **reductions** (for example `integrated.cca`, `integrated.dr`, or `harmony`), not in a merged expression assay.
- **SCT** assay is present for `CCAIntegration_SCT` and `RPCAIntegration_SCT` (used for plotting and Wilcox DE).
- Default assay after integration is `RNA` for RNA-based methods and `SCT` for SCT-based methods.


For downstream analysis tips including using aPEAR for network enrichment analysis and ShinyCell for making an exploratory analysis app, see the [downstream instructions guide](downstream_postpipeline/README.md).
