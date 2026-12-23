# Shared by test-clusters-*.R: a drug whose effect differs between WT and KO, with known answers

cl_md <- sim_metadata(Treatment = c("Vehicle", "Drug"), Genotype = c("WT", "KO"), n = 3)
cl_md$Batch <- rep(c("b1", "b2", "b1"), 4)
# The drug raises A in WT by 1 and in KO by 2.5. KO lowers B by 1.5.
cl_effect <- function(row) c(A = (row$Treatment == "Drug") * (if (row$Genotype == "KO") 2.5 else 1), B = -1.5 * (row$Genotype == "KO"))
cl_object <- function() sim_object(cl_md, cl_effect, cells = 90)
drop_cells <- function(obj, codes, cluster) obj[, !(obj$Code %in% codes & obj$seurat_clusters == cluster)]
cl_codes <- function(...) cl_md$Code[cl_md$Condition %in% c(...)]
cl_comps <- data.frame(
  formula = c(rep("~ Treatment * Genotype", 5), rep("~ Condition", 2)),
  contrast = c("Drug - Vehicle", "KO - WT", "Drug:KO", "Drug - Vehicle + Drug:KO", "Drug - Vehicle + 0.5*Drug:KO", "(Drug_KO - Vehicle_KO) - (Drug_WT - Vehicle_WT)", "Drug_KO - Vehicle_KO"),
  label = c("drug_WT", "KO_in_vehicle", "interaction", "drug_KO", "average", "interaction_C", "drug_KO_C")
)
cl_truth <- list(A = c(drug_WT = 1, KO_in_vehicle = 0, interaction = 1.5, drug_KO = 2.5, average = 1.75, interaction_C = 1.5, drug_KO_C = 2.5),
              B = c(drug_WT = 0, KO_in_vehicle = -1.5, interaction = 0, drug_KO = 0, average = 0, interaction_C = 0, drug_KO_C = 0))
# centered: compare after subtracting the median of the genes that do not change. Dream needs this,
# because the package gives it counts without TMM normalization, which shifts every logFC.
expect_truth <- function(de, centered = FALSE) {
  lfc <- set_lfc(de, c("A", "B"))
  if (centered) {
    flat <- de[!de$gene_symbol %in% unlist(sim_sets()[c("A", "B")]), ]
    shift <- tapply(flat$logFC, paste(flat$label, flat$cluster), stats::median)
    lfc$logFC <- lfc$logFC - shift[paste(lfc$label, lfc$cluster)]
  }
  expect_lt(max(abs(lfc$logFC - mapply(function(s, l) cl_truth[[s]][[l]], lfc$set, lfc$label))), 0.6)
}
same_results <- function(de, a, b) {
  key <- function(l) { d <- de[de$label == l, ]; unname(as.matrix(d[order(d$cluster, d$gene_symbol), c("logFC", "PValue", "pct.max")])) }
  expect_equal(key(a), key(b), tolerance = 1e-4)
}
