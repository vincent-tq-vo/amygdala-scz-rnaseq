## ============================================================
## FULL COHORT (46 donors): primary pipeline on all samples, adults only with sex, age and trauma covariates, excluded donors alone, and diagnosis-by-cohort interaction
## Manuscript: Methods 2.4, Section 3.3, Table 3 (full-cohort column)
## Run in a fresh R session. Input locations are listed in README.md.
## ============================================================
## Part 1. The 16 selected genes not in the Chang et al. (2017) list: tests whether their absence
## reflects the cohort restriction or the analysis pipeline
## Same pipeline as the main analysis, run on all 46 Chang et al. samples
suppressPackageStartupMessages({ library(DESeq2)
    library(tximport) })
all46 <- c("SRR5361428","SRR5361429","SRR5361430","SRR5361431","SRR5361432","SRR5361433","SRR5361434","SRR5361435","SRR5361436","SRR5361437","SRR5361438","SRR5361439","SRR5361440","SRR5361441","SRR5361442","SRR5361443","SRR5361444","SRR5361445","SRR5361446","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361454","SRR5361455","SRR5361456","SRR5361457","SRR5361458","SRR5361459","SRR5361460","SRR5361461","SRR5361462","SRR5361463","SRR5361464","SRR5361465","SRR5361466","SRR5361467","SRR5361468","SRR5361469","SRR5361470","SRR5361471","SRR5361472","SRR5361473")
scz46 <- c("SRR5361429","SRR5361433","SRR5361435","SRR5361436","SRR5361439","SRR5361440","SRR5361445","SRR5361446","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455","SRR5361457","SRR5361458","SRR5361461","SRR5361462","SRR5361465","SRR5361466","SRR5361469","SRR5361472","SRR5361473")
fem46 <- c("SRR5361429","SRR5361433","SRR5361442","SRR5361454","SRR5361457","SRR5361464","SRR5361470","SRR5361471")
genes_not_in_chang <- c("F9","POLD1","APOA1","FOXH1","MYL7","NNMT","KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")
in_chang <- c("CD160","PDLIM1","FLNA","PLEKHA4")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else if (file.exists(b)) b else NA }
paths <- sapply(all46, fpath)
have <- all46[!is.na(paths)]
cat("\nSalmon files found:", length(have), "of 46\n")
if (length(have) < 46) cat("Missing:", paste(setdiff(all46, have), collapse = ", "), "\n")
if (length(have) < 40) stop("Too few samples quantified - the missing samples need Salmon runs in Galaxy first (see message above).")
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]
txi <- tximport(setNames(paths[have], have), type = "salmon", tx2gene = tx2gene)
st <- data.frame(row.names = have, condition = factor(ifelse(have %in% scz46, "schizo", "control"), c("control", "schizo")),
sex = factor(ifelse(have %in% fem46, "F", "M")))
cat(sum(st$condition == "schizo"), "schizophrenia,", sum(st$condition == "control"), "control,", sum(st$sex == "F"), "female\n")
fit <- function(design) {
    d <- DESeqDataSetFromTximport(txi, colData = st, design = design)
    d <- d[rowMeans(counts(d)) > 5, ]
    d <- DESeq(d, quiet = TRUE)
    r <- as.data.frame(results(d, name = "condition_schizo_vs_control"))
    r$gene_name <- nm$gene_name[match(rownames(r), nm$gene_id)]
    r[!duplicated(r$gene_name) & !is.na(r$gene_name), ] }
r1 <- fit(~ condition)
r2 <- fit(~ sex + condition)
show <- function(g) data.frame(gene = g, LFC_diag_only = round(r1$log2FoldChange[match(g, r1$gene_name)], 2),
padj_diag_only = signif(r1$padj[match(g, r1$gene_name)], 2), LFC_sex_adj = round(r2$log2FoldChange[match(g, r2$gene_name)], 2),
padj_sex_adj = signif(r2$padj[match(g, r2$gene_name)], 2))
t16 <- show(genes_not_in_chang)
t4 <- show(in_chang)
cat("\nThe 16 genes NOT in Chang's list, in the full cohort with this pipeline:\n")
print(t16, row.names = FALSE)
cat("\nThe 4 genes that ARE in Chang's list (positive controls):\n")
print(t4, row.names = FALSE)
cat("\nOf the 16: padj < 0.05 in full cohort (diagnosis only):", sum(t16$padj_diag_only < 0.05, na.rm = TRUE),
"| (sex-adjusted):", sum(t16$padj_sex_adj < 0.05, na.rm = TRUE), "| not tested (too low):", sum(is.na(t16$padj_diag_only)), "\n")
dir.create(path.expand("~/Desktop/Sensitivity_analyses"), showWarnings = FALSE)
write.csv(rbind(cbind(t16, set = "not in Chang"), cbind(t4, set = "in Chang")), path.expand("~/Desktop/Sensitivity_analyses/full_cohort_46_test.csv"), row.names = FALSE)

## Part 2. Covariates, adults only, excluded donors alone, diagnosis-by-cohort interaction
## All fold changes UNSHRUNKEN (DESeq2 results()), so every column is on the same scale
suppressPackageStartupMessages({ library(DESeq2)
    library(tximport) })
all46 <- c("SRR5361428","SRR5361429","SRR5361430","SRR5361431","SRR5361432","SRR5361433","SRR5361434","SRR5361435","SRR5361436","SRR5361437","SRR5361438","SRR5361439","SRR5361440","SRR5361441","SRR5361442","SRR5361443","SRR5361444","SRR5361445","SRR5361446","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361454","SRR5361455","SRR5361456","SRR5361457","SRR5361458","SRR5361459","SRR5361460","SRR5361461","SRR5361462","SRR5361463","SRR5361464","SRR5361465","SRR5361466","SRR5361467","SRR5361468","SRR5361469","SRR5361470","SRR5361471","SRR5361472","SRR5361473")
scz46 <- c("SRR5361429","SRR5361433","SRR5361435","SRR5361436","SRR5361439","SRR5361440","SRR5361445","SRR5361446","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455","SRR5361457","SRR5361458","SRR5361461","SRR5361462","SRR5361465","SRR5361466","SRR5361469","SRR5361472","SRR5361473")
fem46 <- c("SRR5361429","SRR5361433","SRR5361442","SRR5361454","SRR5361457","SRR5361464","SRR5361470","SRR5361471")
trauma46 <- c("SRR5361433","SRR5361436","SRR5361440","SRR5361441","SRR5361442","SRR5361446","SRR5361469","SRR5361470","SRR5361471","SRR5361473")
ages <- c(SRR5361428=55.91,SRR5361429=51.9,SRR5361430=46.12,SRR5361431=41.01,SRR5361432=40.38,SRR5361433=47.56,SRR5361434=16.53,SRR5361435=21.06,SRR5361436=33.71,SRR5361437=37.78,SRR5361438=36.53,SRR5361439=22.1,SRR5361440=30.97,SRR5361441=17.0,SRR5361442=17.08,SRR5361443=54.9,SRR5361444=43.15,SRR5361445=45.76,SRR5361446=38.41,SRR5361447=54.73,SRR5361448=44.7,SRR5361449=50.8,SRR5361450=40.08,SRR5361451=40.96,SRR5361452=45.09,SRR5361453=55.68,SRR5361454=41.18,SRR5361455=55.85,SRR5361456=55.51,SRR5361457=41.09,SRR5361458=50.17,SRR5361459=42.04,SRR5361460=46.88,SRR5361461=55.68,SRR5361462=42.71,SRR5361463=42.81,SRR5361464=13.1,SRR5361465=42.06,SRR5361466=43.96,SRR5361467=49.53,SRR5361468=55.4,SRR5361469=48.08,SRR5361470=15.16,SRR5361471=1.62,SRR5361472=42.62,SRR5361473=43.38)
ids27 <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438","SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459","SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
top20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT","KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]
txi <- tximport(setNames(sapply(all46, fpath), all46), type = "salmon", tx2gene = tx2gene)
st <- data.frame(row.names = all46,
condition = factor(ifelse(all46 %in% scz46, "schizo", "control"), c("control", "schizo")),
sex = factor(ifelse(all46 %in% fem46, "F", "M"), c("M", "F")),
trauma = factor(ifelse(all46 %in% trauma46, "yes", "no"), c("no", "yes")),
subset = factor(ifelse(all46 %in% ids27, "restricted", "excluded"), c("excluded", "restricted")),
age = ages[all46])
gid <- setNames(nm$gene_id[match(top20, nm$gene_name)], top20)
fit <- function(keep, design, coef = "condition_schizo_vs_control") {
    s <- st[keep, , drop = FALSE]
    s$age_z <- as.numeric(scale(s$age))
    s <- droplevels(s)
    t <- txi
    for (k in c("abundance", "counts", "length")) t[[k]] <- txi[[k]][, keep]
    d <- DESeqDataSetFromTximport(t, colData = s, design = design)
    d <- d[rowMeans(counts(d)) > 5, ]
    d <- DESeq(d, quiet = TRUE)
    r <- as.data.frame(results(d, name = coef))
    r[gid, c("log2FoldChange", "padj", "pvalue")] }
run <- function(lab, keep, design, coef = "condition_schizo_vs_control") {
    cat("fitting:", lab, "| n =", sum(keep), "\n")
    r <- tryCatch(fit(keep, design, coef), error = function(e) { cat("    failed:", conditionMessage(e), "\n")
        NULL })
    if (is.null(r)) return(data.frame(a = rep(NA, 20), b = rep(NA, 20)))
    data.frame(round(r$log2FoldChange, 2), signif(if (grepl("\\.", coef)) r$pvalue else r$padj, 2)) }
all <- rep(TRUE, 46)
adult <- st$age >= 18
r27 <- all46 %in% ids27
exc <- !r27
res <- data.frame(gene = top20, direction = ifelse(seq_along(top20) <= 10, "up", "down"))
add <- function(df, lab) { names(df) <- paste0(lab, c("_LFC", "_padj"))
    cbind(res, df) }
res <- add(run("restricted 27 (primary, unshrunken)", r27, ~ condition), "n27")
res <- add(run("all 46, diagnosis only", all, ~ condition), "n46")
res <- add(run("all 46 + sex + age + trauma", all, ~ sex + age_z + trauma + condition), "n46_cov")
res <- add(run("adults (18+) + sex + age + trauma", adult, ~ sex + age_z + trauma + condition), "adult_cov")
res <- add(run("excluded 19 alone", exc, ~ condition), "excl19")
ia <- run("interaction: does the effect differ restricted vs excluded?", all, ~ subset * condition, "subsetrestricted.conditionschizo")
names(ia) <- c("interaction_LFC", "interaction_p")
res <- cbind(res, ia)
print(res, row.names = FALSE)
dn <- res$direction == "down"
up <- !dn
cat("\nsignificant (padj < 0.05) | all 46 diag-only: up", sum(res$n46_padj[up] < 0.05, na.rm = TRUE), "/ 10, down", sum(res$n46_padj[dn] < 0.05, na.rm = TRUE), "/ 10",
"\n                         | all 46 + covariates: up", sum(res$n46_cov_padj[up] < 0.05, na.rm = TRUE), "/ 10, down", sum(res$n46_cov_padj[dn] < 0.05, na.rm = TRUE), "/ 10",
"\n                         | adults + covariates: up", sum(res$adult_cov_padj[up] < 0.05, na.rm = TRUE), "/ 10, down", sum(res$adult_cov_padj[dn] < 0.05, na.rm = TRUE), "/ 10",
"\nexcluded 19 alone, same direction as restricted: up", sum(sign(res$excl19_LFC[up]) == sign(res$n27_LFC[up]), na.rm = TRUE), "/ 10, down",
sum(sign(res$excl19_LFC[dn]) == sign(res$n27_LFC[dn]), na.rm = TRUE), "/ 10",
"\ninteraction p < 0.05 (effect differs between groups): up", sum(res$interaction_p[up] < 0.05, na.rm = TRUE), "/ 10, down", sum(res$interaction_p[dn] < 0.05, na.rm = TRUE), "/ 10\n")
write.csv(res, path.expand("~/Desktop/Sensitivity_analyses/full_cohort_46_followup.csv"), row.names = FALSE)
cat("saved full_cohort_46_followup.csv\n")
