## ============================================================
## INDEPENDENT-COHORT CHECK AGAINST ZHANG ET AL. (2026)
## Zhang et al. (2026), Supplementary Table S1, sheet Control_vs_SZ: DESeq2 results for
## schizophrenia vs control amygdala (n = 15 per group; positive log2 fold change = higher in
## schizophrenia). Criteria were set before the table was viewed:
##   agrees          = p < 0.05, same direction as in this study
##   disagrees       = p < 0.05, opposite direction
##   not significant = in their table, p >= 0.05
##   not tested      = absent from their table
## Genes are matched by Ensembl gene ID (version suffix removed). Their tested set is taken as
## the rows with a gene symbol (15,812 genes; the 128 rows without a symbol are excluded).
## Chance expectation = 19 x (nominally significant / tested) x 0.5.
## Manuscript: Methods 2.4, Discussion, Supplementary Table S24
## Input: Table_S1.xlsx from the Zhang et al. supplementary zip
##        (sbae193_suppl_supplementary_figures_s1-s5_tables_s1-s4.zip) and All_Tables.xlsx,
##        both on the Desktop or in Downloads
## Output: ~/Desktop/Sensitivity_analyses/Zhang_2026_check.csv (Supplementary Table S24)
## Run in a fresh R session.
## ============================================================
suppressPackageStartupMessages(library(readxl))
find_file <- function(name) {
    hit <- c(list.files("~/Desktop", pattern = paste0("^", name, "$"), recursive = TRUE, full.names = TRUE),
             list.files("~/Downloads", pattern = paste0("^", name, "$"), recursive = TRUE, full.names = TRUE))
    if (length(hit) == 0) stop(name, " not found on the Desktop or in Downloads")
    hit[1]
}
zhang_file  <- find_file("Table_S1.xlsx")
tables_file <- find_file("All_Tables.xlsx")
out_dir <- path.expand("~/Desktop/Sensitivity_analyses")
dir.create(out_dir, showWarnings = FALSE)
strip <- function(x) sub("\\..*$", "", x)

## ---------- Zhang et al. table ----------
z <- as.data.frame(suppressMessages(read_excel(zhang_file, sheet = "Control_vs_SZ")))
z <- z[!is.na(z$SYMBOL), ]
z$ens <- strip(z$ENSEMBL)
n_tested <- nrow(z)
n_sig <- sum(z$pvalue < 0.05, na.rm = TRUE)
cat("Zhang et al. tested genes:", n_tested, "(reported: 15812) | p < 0.05:", n_sig, "(reported: 2877)\n")

## ---------- The 19 interpretable genes in this study ----------
genes19 <- c("KCNAB1", "SPRN", "GPR75", "HAPLN1", "PCDHGC5", "PCDHGB5", "PCDHGA1", "PAPPA2", "TUBB2A",
             "FLNA", "PDLIM1", "CD160", "F9", "MYL7", "APOA1", "NNMT", "FOXH1", "PLEKHA4", "POLD1")
de <- as.data.frame(read_excel(tables_file, sheet = "S8_DE_all_genes", col_types = "text"))
de <- de[match(genes19, de$gene_name), ]
stopifnot(!any(is.na(de$gene_id)))
direction_this_study <- ifelse(as.numeric(de$log2FoldChange) > 0, "Increased", "Decreased")

m <- match(strip(de$gene_id), z$ens)
lfc <- z$log2FoldChange[m]
p <- z$pvalue[m]
same <- ifelse(is.na(lfc), NA, ifelse(sign(lfc) == ifelse(direction_this_study == "Increased", 1, -1), "yes", "no"))
category <- ifelse(is.na(m), "not tested",
            ifelse(p >= 0.05, "not significant", ifelse(same == "yes", "agrees", "disagrees")))
res <- data.frame(Gene = genes19, Direction_in_this_study = direction_this_study,
                  Zhang_log2_fold_change = round(lfc, 2), Zhang_p_value = signif(p, 3),
                  Category = category, Same_direction_descriptive = same)
write.csv(res, file.path(out_dir, "Zhang_2026_check.csv"), row.names = FALSE)
print(res, row.names = FALSE)

expected <- 19 * (n_sig / n_tested) * 0.5
cat("\nagrees:", sum(category == "agrees"), "(reported: 1, POLD1) | disagrees:", sum(category == "disagrees"),
    "| not significant:", sum(category == "not significant"), "| not tested:", sum(category == "not tested"), "\n")
cat("expected agreements by chance:", round(expected, 2), "(reported: 1.73)\n")
k <- sum(same == "yes", na.rm = TRUE)
n <- sum(!is.na(same))
cat("same direction regardless of significance:", k, "of", n,
    "| two-sided binomial p =", signif(binom.test(k, n)$p.value, 2), "(reported: 10 of 14, p = 0.18)\n")
