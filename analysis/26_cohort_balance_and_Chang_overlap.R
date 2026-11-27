## ============================================================
## COHORT BALANCE AND OVERLAP WITH CHANG ET AL. (2017)
## 1. Diagnostic groups compared on age, brain pH and PMI (Wilcoxon rank-sum) and on
##    drug-related death, substance-use diagnosis and smoking (Fisher's exact test)
## 2. Overlap of the 2,790 differentially expressed genes with the 761 genes reported by
##    Chang et al. (2017, their Supplementary Table S4): hypergeometric test against the
##    27,943 tested genes, and agreement in direction
## Manuscript: Methods 2.1, Sections 3.1 and 3.2, Supplementary Tables S7 and S8
## Input: the supplementary tables file (All_Tables.xlsx): Table 1 and sheet S8_DE_all_genes,
##        whose last column gives each gene's direction in the Chang et al. list
## Run in a fresh R session.
## ============================================================
suppressPackageStartupMessages(library(readxl))
find_file <- function(name) {
    hit <- c(list.files("~/Desktop", pattern = paste0("^", name, "$"), recursive = TRUE, full.names = TRUE),
             list.files("~/Downloads", pattern = paste0("^", name, "$"), recursive = TRUE, full.names = TRUE))
    if (length(hit) == 0) stop(name, " not found on the Desktop or in Downloads")
    hit[1]
}
tables_file <- find_file("All_Tables.xlsx")   # supplementary tables of the manuscript

## ---------- 1. Cohort balance ----------
t1 <- as.data.frame(read_excel(tables_file, sheet = "Table 1", col_types = "text"))
names(t1) <- c("srr", "brain_id", "group", "sex", "age", "ph", "pmi", "cause", "drug_death", "smoker", "substance")
t1 <- t1[!is.na(t1$group), ]
## age, pH and PMI at full precision from covariates_n27.csv (made by script 01) when available
cov_file <- path.expand("~/Desktop/CSVs/covariates_n27.csv")
if (file.exists(cov_file)) {
    cv <- read.csv(cov_file)
    cv$SRR <- trimws(cv$SRR)
    m <- match(t1$srr, cv$SRR)
    t1$age <- cv$Age[m]
    t1$ph <- cv$pH[m]
    t1$pmi <- cv$PMI[m]
    cat("age, pH and PMI taken from covariates_n27.csv\n")
} else cat("covariates_n27.csv not found; age, pH and PMI taken from Table 1 (rounded values)\n")
for (v in c("age", "ph", "pmi")) t1[[v]] <- as.numeric(t1[[v]])
scz <- t1$group == "Schizophrenia"
cat("donors:", nrow(t1), "| control", sum(!scz), "| schizophrenia", sum(scz), "(reported: 27 | 17 | 10)\n")
cont <- c(age = "Age (years)", ph = "Brain pH", pmi = "PMI (hours)")
bal <- data.frame(Variable = cont,
                  Control = sapply(names(cont), function(v) median(t1[[v]][!scz])),
                  Schizophrenia = sapply(names(cont), function(v) median(t1[[v]][scz])),
                  Test = "Wilcoxon rank-sum (median shown)",
                  P_value = sapply(names(cont), function(v)
                      suppressWarnings(wilcox.test(t1[[v]][scz], t1[[v]][!scz])$p.value)))
cats <- c(drug_death = "Drug-related death", substance = "Substance-use diagnosis", smoker = "Smoker")
for (k in names(cats)) {
    yes <- tolower(t1[[k]]) == "yes"
    bal <- rbind(bal, data.frame(Variable = cats[[k]],
        Control = paste0(sum(yes & !scz), "/", sum(!scz)), Schizophrenia = paste0(sum(yes & scz), "/", sum(scz)),
        Test = "Fisher's exact", P_value = fisher.test(table(factor(yes, c(FALSE, TRUE)), scz))$p.value))
}
bal$P_value <- signif(bal$P_value, 2)
rownames(bal) <- NULL
cat("\nCohort balance (Supplementary Table S7)\n")
print(bal, row.names = FALSE)
out_dir <- path.expand("~/Desktop/Sensitivity_analyses")
dir.create(out_dir, showWarnings = FALSE)
write.csv(bal, file.path(out_dir, "cohort_balance.csv"), row.names = FALSE)

## ---------- 2. Overlap with Chang et al. (2017) ----------
de <- as.data.frame(read_excel(tables_file, sheet = "S8_DE_all_genes", col_types = "text"))
chang_col <- grep("Chang et al", names(de), value = TRUE)[1]   # "Chang" alone also matches log2FoldChange
de$padj <- as.numeric(de$padj)
de$log2FoldChange <- as.numeric(de$log2FoldChange)
sig <- !is.na(de$padj) & de$padj < 0.05
in_chang <- !is.na(de[[chang_col]]) & de[[chang_col]] %in% c("Increased", "Decreased")
N <- nrow(de)
K <- sum(sig)
n <- sum(in_chang)
k <- sum(sig & in_chang)
expected <- n * K / N
p_hyper <- phyper(k - 1, K, N - K, n, lower.tail = FALSE)
direction_this_study <- ifelse(de$log2FoldChange > 0, "Increased", "Decreased")
same_dir <- sum(sig & in_chang & direction_this_study == de[[chang_col]])
cat("\ngenes tested:", N, "(reported: 27943) | differentially expressed:", K, "(reported: 2790)\n")
cat("Chang et al. genes among the tested genes:", n, "(reported: 712)\n")
cat("also differentially expressed here:", k, "(reported: 296) | expected by chance:", round(expected, 1),
    "| fold enrichment:", round(k / expected, 1), "| hypergeometric p =", signif(p_hyper, 2), "\n")
cat("same direction:", same_dir, "of", k, "\n")
