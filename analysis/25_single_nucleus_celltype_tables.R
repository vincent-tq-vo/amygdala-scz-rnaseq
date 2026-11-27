## ============================================================
## CELL-TYPE EXPRESSION OF THE 20 SELECTED GENES IN NEUROTYPICAL AMYGDALA
## Single-nucleus RNA-seq of Tran et al. (2021): 5 donors; the two low-quality clusters
## (drop.lowNTx_A, drop.lowNTx_B) are removed, leaving 14,039 nuclei in 19 cell types.
## For each gene: mean logcounts per cell type within each donor, then the mean, minimum and
## maximum across donors, and the cell type with the highest across-donor mean.
## Manuscript: Methods 2.6, Sections 3.4 and 3.5, Supplementary Tables S18-S20
## Input: SCE_AMY-n5_tran-etal.rda in the home folder (downloaded automatically if missing)
## Output: ~/Desktop/Sensitivity_analyses/SingleNucleus/
##         full_20gene_peak_celltype.csv          (Supplementary Table S18)
##         full_20gene_overview_by_celltype.csv   (Supplementary Table S19)
##         full_20gene_donor_summary.csv          (Supplementary Table S20)
##         genes_not_detected.csv
## Run in a fresh R session.
## ============================================================
suppressPackageStartupMessages({ library(SingleCellExperiment)
    library(dplyr) })

genes <- c("HAPLN1", "PCDHGC5", "PCDHGB5", "PCDHGA1", "FLNA", "PDLIM1", "TUBB2A",
           "APBA1", "KCNAB1", "SPRN", "GPR75", "F9", "MYL7", "APOA1", "NNMT",
           "CD160", "POLD1", "FOXH1", "PLEKHA4", "PAPPA2")
out_dir <- path.expand("~/Desktop/Sensitivity_analyses/SingleNucleus")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ---------- Load the Tran et al. amygdala object ----------
destfile <- path.expand("~/SCE_AMY-n5_tran-etal.rda")

if (!file.exists(destfile)) {
    options(timeout = 3600)
    download.file("https://libd-snrnaseq-pilot.s3.us-east-2.amazonaws.com/SCE_AMY-n5_tran-etal.rda",
                  destfile, mode = "wb", method = "libcurl")
}
loaded_names <- load(destfile)
sce <- get(loaded_names[1])
keep <- !(as.character(sce$cellType) %in% c("drop.lowNTx_A", "drop.lowNTx_B"))
sce <- sce[, keep]
sce$cellType <- droplevels(factor(sce$cellType))
cat("nuclei:", ncol(sce), "(reported: 14039) | donors:", length(unique(sce$donor)),
    "(reported: 5) | cell types:", nlevels(sce$cellType), "(reported: 19)\n")
missing <- setdiff(genes, rownames(sce))
if (length(missing) > 0) stop("genes not in the object: ", paste(missing, collapse = ", "))

## ---------- Genes with zero counts in every nucleus ----------
total_counts <- Matrix::rowSums(counts(sce)[genes, ])
not_detected <- data.frame(gene = genes, total_counts = as.numeric(total_counts)) %>%
    filter(total_counts == 0)
write.csv(not_detected, file.path(out_dir, "genes_not_detected.csv"), row.names = FALSE)
cat("not detected in any nucleus:", paste(not_detected$gene, collapse = ", "),
    "(reported: GPR75, PCDHGB5, PCDHGC5)\n")

## ---------- Mean logcounts per gene x cell type x donor ----------
expr <- as.matrix(logcounts(sce)[genes, ])
meta <- as.data.frame(colData(sce))
donor_summary <- do.call(rbind, lapply(genes, function(g) {
    data.frame(gene = g, cellType = meta$cellType, donor = meta$donor, expr = expr[g, ]) %>%
        group_by(gene, cellType, donor) %>%
        summarise(mean_logcount = mean(expr), n_cells = n(), .groups = "drop")
}))

## ---------- Across-donor overview and peak cell type per gene ----------
overview <- donor_summary %>%
    group_by(gene, cellType) %>%
    summarise(mean_across_donors = mean(mean_logcount), min_donor = min(mean_logcount),
              max_donor = max(mean_logcount), n_donors_present = n(), .groups = "drop")
peak <- overview %>%
    group_by(gene) %>%
    slice_max(mean_across_donors, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    arrange(desc(mean_across_donors))
## donors with nonzero expression in the peak cell type
nz <- donor_summary %>% group_by(gene, cellType) %>%
    summarise(n_donors_nonzero = sum(mean_logcount > 0), .groups = "drop")
peak <- left_join(peak, nz, by = c("gene", "cellType"))
peak$Note <- ifelse(peak$gene %in% not_detected$gene,
                    paste0("not detected (0 counts in all ", format(ncol(sce), big.mark = ","),
                           " nuclei); peak cell type not meaningful"),
             ifelse(peak$mean_across_donors < 0.01,
                    "very low expression (mean logcount < 0.01); treat peak cell type with caution",
             ifelse(peak$n_donors_nonzero == 1,
                    "nonzero expression in this cell type in only 1 donor (see Supplementary Table S20)", "")))
peak$n_donors_nonzero <- NULL

write.csv(peak,          file.path(out_dir, "full_20gene_peak_celltype.csv"), row.names = FALSE)
write.csv(overview,      file.path(out_dir, "full_20gene_overview_by_celltype.csv"), row.names = FALSE)
write.csv(donor_summary, file.path(out_dir, "full_20gene_donor_summary.csv"), row.names = FALSE)

cat("\nPeak cell type per gene (Supplementary Table S18)\n")
print(as.data.frame(peak), row.names = FALSE)
cat("Reported: KCNAB1 and HAPLN1 peak in Inhib_D; CD160 in Tcell (one donor)\n")
cat("\nSaved in:", out_dir, "\n")
