# Runs the comparison modules with every test on one saved integrated object, and saves the tables.
# Run it with two scDAPP versions, then compare the folders with compare_modules.R.
#
#   R_LIBS=<library with scDAPP> Rscript tests/compare/record_modules.R <object> <outdir> <part>
#
# Parts, meant to run side by side: EdgeR-LRT EdgeR-QLF DESeq2 Dream wilcox composition pathways milo milo_paired

args <- commandArgs(trailingOnly = TRUE)
object <- args[1]; outdir <- args[2]; part <- args[3]
root <- Sys.getenv("SCDAPP_PKG_ROOT", unset = getwd())
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(scDAPP))
suppressMessages(scDAPP::attach_scDAPP_pipeline_libraries(load_risc = FALSE, quietly = TRUE))
# The version with one contrast language reads interactions the same way for every test
one_language <- exists(".contrast_weights", asNamespace("scDAPP"), inherits = FALSE)

obj <- scDAPP::read_scdapp_object(object)
md <- utils::read.csv(file.path(root, "tests/private/TEST_DATA/interaction_min8_GeneSymbols/sample_metadata.csv"))
# Made-up pairs: one MILD and one SEV sample of the same batch share a patient
md$Patient <- paste0("P", ave(seq_len(nrow(md)), md$Condition, FUN = seq_along))
clusters <- "seurat_clusters"

rows <- function(suffix = "", interaction = "ConditionCOVID_SEV:BatchJa005E") data.frame(
  c0 = "COVID_MILD", c1 = "COVID_SEV",
  formula = paste0(c("~ Condition", "~ Condition + Batch", "~ Condition * Batch", "~ Condition * Batch"), suffix),
  contrast = c("", "", "", interaction),
  label = c("simple", "batch_adj", "in_Ja001E", "interaction")
)
paired <- rows(" + (1|Patient)")[c(1, 2, 4), ]

de <- function(test, comps, pseudobulk = TRUE) scDAPP::de_across_conditions_module(
  sobjint = obj, sample_metadata = md, comps = comps, grouping_variable = clusters,
  Pseudobulk_mode = pseudobulk, DE_test = test, outdir_int = file.path(outdir, part),
  assay = "RNA", slot = if (pseudobulk) "counts" else "data", cluster_prefix = TRUE, workernum = 2L
)
composition <- function(comps, test) scDAPP::compositional_analysis_module(
  sobjint = obj, comps = comps, sample_metadata = md, outdir_int = file.path(outdir, part, test),
  grouping_variable = clusters, compositional_test = test
)$composition_results
milo <- function(comps) lapply(scDAPP::milo_neighbourhood_da_module(
  sobjint = obj, comps = comps, sample_metadata = md, outdir_int = file.path(outdir, part),
  grouping_variable = clusters, cluster_reduction = "pca", umap_reduction = "umap"
)$comparisons, `[[`, "da")

out <- switch(part,
  "EdgeR-LRT" = , "EdgeR-QLF" = list(de = de(part, rows())),
  "DESeq2" = list(de = de(part, if (one_language) rows() else rows(interaction = "name=ConditionCOVID_SEV.BatchJa005E") |>
    transform(contrast = replace(contrast, contrast == "", NA)))),
  "Dream" = list(de = de(part, paired)),
  "wilcox" = list(de = de(part, rows()[1, ], pseudobulk = FALSE)),
  "composition" = list(propeller = composition(rows(), "propeller"), paired = composition(paired, "propeller"),
                       chisq = composition(rows()[1, ], "chisq")),
  "pathways" = {
    res <- de("EdgeR-LRT", rows())
    sets <- scDAPP::preppathways_pathwayanalysis_crosscondition_module(species = "Homo sapiens", outdir_int = file.path(outdir, part))
    use <- c("HALLMARK", "CP_REACTOME")
    list(gsea = scDAPP::pathwayanalysis_crosscondition_module(res, sets, md, rows(), 0.1, use, 3L, file.path(outdir, part))$pathway_results,
         ora = scDAPP::ORA_crosscondition_module(res, sets, md, rows(), 0.1, 0, 0.1, 0.1, use, 3L, file.path(outdir, part)))
  },
  "milo" = list(milo = do.call(rbind, milo(rows()))),
  "milo_paired" = list(milo = do.call(rbind, milo(paired))),
  stop("Unknown part: ", part, call. = FALSE)
)
saveRDS(out, file.path(outdir, paste0(part, ".rds")))
for (n in names(out)) cat(part, n, nrow(out[[n]]), "rows,", ncol(out[[n]]), "columns\n")
