## ============================================================
## BRAINSPAN DEVELOPMENTAL STATISTICS FOR THE 20 SELECTED GENES
## BrainSpan donors contribute several samples (many neocortical subregions and up to six
## regions each), so samples are not independent:
##   Region-stratified: log2(RPKM + 1) is averaged across subregions within each donor, so each
##     donor contributes one value per region; lm(y ~ log10(post-conception days)) is then fitted
##     per gene and region (n = donors; regions with fewer than 5 donors are not tested).
##   Pooled: linear mixed model y ~ log10(PCD) + region + (1 | donor) on the donor-by-region
##     values; region as a fixed effect for baseline differences, donor random intercept for
##     repeated measures; Satterthwaite degrees of freedom (lmerTest).
##   Benjamini-Hochberg adjustment across all region tests, and separately across pooled tests.
## Slope units: change in log2(RPKM + 1) per 10-fold increase in post-conception days.
## Manuscript: Methods 2.7, Section 3.6, Supplementary Tables S21-S23
## Input: BrainSpan developmental transcriptome, "RNA-Seq Gencode v10 summarized to genes"
##        (expression_matrix.csv, rows_metadata.csv, columns_metadata.csv), any folder on the Desktop
## Output: ~/Desktop/Sensitivity_analyses/BrainSpan/
##         Region_stratified_regression_donor_level.csv  (Supplementary Table S21)
##         Pooled_mixed_model_regression.csv             (Supplementary Table S22)
##         Gene_summary_for_cross_analysis_table.csv     (Supplementary Table S23)
## Run in a fresh R session.
## ============================================================
suppressPackageStartupMessages({ library(dplyr)
    library(lme4)
    library(lmerTest) })

genes <- c("HAPLN1", "PCDHGC5", "PCDHGB5", "PCDHGA1", "FLNA", "PDLIM1", "TUBB2A",
           "APBA1", "KCNAB1", "SPRN", "GPR75", "F9", "MYL7", "APOA1", "NNMT",
           "CD160", "POLD1", "FOXH1", "PLEKHA4", "PAPPA2")
out_dir <- path.expand("~/Desktop/Sensitivity_analyses/BrainSpan")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## ---------- Load BrainSpan ----------
hit <- list.files("~/Desktop", pattern = "^columns_metadata\\.csv$", recursive = TRUE, full.names = TRUE)
if (length(hit) == 0) stop("BrainSpan columns_metadata.csv not found under ~/Desktop")
unzip_dir <- dirname(hit[1])
cat("BrainSpan folder:", unzip_dir, "\n")
expr      <- read.csv(file.path(unzip_dir, "expression_matrix.csv"), header = FALSE)
rows_meta <- read.csv(file.path(unzip_dir, "rows_metadata.csv"))
cols_meta <- read.csv(file.path(unzip_dir, "columns_metadata.csv"))
expr <- expr[, -1]
colnames(expr) <- cols_meta$column_num
expr$gene_symbol <- rows_meta$gene_symbol

age_to_pcd <- function(age_str) {
    num <- as.numeric(gsub("[^0-9.]", "", age_str))
    if (grepl("pcw", age_str)) return(num * 7)
    if (grepl("mos", age_str)) return(280 + num * 30.44)
    if (grepl("yrs", age_str)) return(280 + num * 365.25)
    NA
}
region_map <- c(
    "occipital neocortex" = "NCX", "parietal neocortex" = "NCX", "temporal neocortex" = "NCX",
    "primary motor-sensory cortex (samples)" = "NCX", "dorsolateral prefrontal cortex" = "NCX",
    "ventrolateral prefrontal cortex" = "NCX", "orbital frontal cortex" = "NCX",
    "anterior (rostral) cingulate (medial prefrontal) cortex" = "NCX",
    "primary motor cortex (area M1, area 4)" = "NCX",
    "primary somatosensory cortex (area S1, areas 3,1,2)" = "NCX",
    "primary visual cortex (striate cortex, area V1/17)" = "NCX", "primary auditory cortex (core)" = "NCX",
    "posterior (caudal) superior temporal cortex (area 22c)" = "NCX",
    "inferolateral temporal cortex (area TEv, area 20)" = "NCX",
    "posteroventral (inferior) parietal cortex" = "NCX",
    "hippocampus (hippocampal formation)" = "HIPPO", "striatum" = "STR",
    "mediodorsal nucleus of thalamus" = "MD", "dorsal thalamus" = "MD",
    "amygdaloid complex" = "AMY", "cerebellar cortex" = "CBC", "cerebellum" = "CBC")
region_full <- c(AMY = "Amygdala", CBC = "Cerebellar cortex", HIPPO = "Hippocampus",
                 MD = "Mediodorsal thalamus", NCX = "Neocortex", STR = "Striatum")

cols_meta$region <- region_map[cols_meta$structure_name]
cols_meta$pcd    <- sapply(cols_meta$age, age_to_pcd)
meta_region <- cols_meta[!is.na(cols_meta$region), ]
cat("samples:", nrow(meta_region), "(reported: 516) | donors:",
    length(unique(meta_region$donor_id)), "(reported: 42)\n")
cat("Samples per region before donor averaging:\n")
print(table(meta_region$region))
age_check <- meta_region %>% group_by(donor_id) %>% summarise(n_ages = n_distinct(pcd))
stopifnot(all(age_check$n_ages == 1))      # age must be constant within donor

## ---------- One value per donor per region ----------
donor_level <- function(g) {
    rows <- expr[expr$gene_symbol == g, as.character(meta_region$column_num), drop = FALSE]
    data.frame(y = log2(colMeans(rows) + 1), donor = meta_region$donor_id,
               region = meta_region$region, pcd = meta_region$pcd) %>%
        group_by(donor, region) %>%
        summarise(y = mean(y), pcd = first(pcd), .groups = "drop") %>%
        mutate(log10_pcd = log10(pcd), region = factor(region, levels = names(region_full)))
}
bs_genes <- genes[genes %in% expr$gene_symbol]
cat("genes in BrainSpan:", length(bs_genes), "of", length(genes),
    "| missing:", paste(setdiff(genes, bs_genes), collapse = ", "), "\n")

## ---------- 1. Region-stratified regression ----------
region_rows <- list()
for (g in bs_genes) {
    d <- donor_level(g)
    for (r in names(region_full)) {
        s <- d[d$region == r, ]
        row <- data.frame(Gene = g, Region = region_full[[r]], n_donors = nrow(s),
                          Slope = NA, SE = NA, Pearson_r = NA, R_squared = NA, P_value = NA, Note = "")
        if (nrow(s) < 5) {
            row$Note <- "too few donors"
        } else if (sd(s$y) == 0) {
            row$Note <- "not estimable: no detectable expression"
        } else {
            m <- summary(lm(y ~ log10_pcd, data = s))
            row$Slope <- m$coefficients[2, 1]
            row$SE <- m$coefficients[2, 2]
            row$Pearson_r <- cor(s$log10_pcd, s$y)
            row$R_squared <- m$r.squared
            row$P_value <- m$coefficients[2, 4]
        }
        region_rows[[length(region_rows) + 1]] <- row
    }
}
region_stats <- do.call(rbind, region_rows)
region_stats$P_adj_BH <- p.adjust(region_stats$P_value, method = "BH")
region_stats <- region_stats %>% arrange(Gene, P_value)

## ---------- 2. Pooled mixed model ----------
pooled_rows <- list()
for (g in bs_genes) {
    d <- donor_level(g)
    row <- data.frame(Gene = g, n_observations = nrow(d), n_donors = length(unique(d$donor)),
                      Slope = NA, SE = NA, CI_low = NA, CI_high = NA, df = NA, P_value = NA, Note = "")
    if (sd(d$y) == 0) {
        row$Note <- "not estimable: no detectable expression"
    } else {
        fit <- tryCatch(lmer(y ~ log10_pcd + region + (1 | donor), data = d), error = function(e) NULL)
        if (is.null(fit)) {
            row$Note <- "model failed to fit"
        } else {
            co <- summary(fit)$coefficients["log10_pcd", ]
            row$Slope <- co["Estimate"]
            row$SE <- co["Std. Error"]
            row$df <- co["df"]
            row$P_value <- co["Pr(>|t|)"]
            tcrit <- qt(0.975, co["df"])
            row$CI_low  <- co["Estimate"] - tcrit * co["Std. Error"]
            row$CI_high <- co["Estimate"] + tcrit * co["Std. Error"]
            if (isSingular(fit)) row$Note <- "singular fit (donor variance ~0)"
        }
    }
    pooled_rows[[length(pooled_rows) + 1]] <- row
}
pooled_stats <- do.call(rbind, pooled_rows)
pooled_stats$P_adj_BH <- p.adjust(pooled_stats$P_value, method = "BH")
pooled_stats <- pooled_stats %>% arrange(P_value)

## ---------- 3. Per-gene summary ----------
gene_summary <- do.call(rbind, lapply(genes, function(g) {
    if (!(g %in% bs_genes))
        return(data.frame(Gene = g, Best_region = "not in BrainSpan", Best_padj = NA, Direction = "",
                          Regions_significant = "", Pooled_slope = NA, Pooled_padj = NA))
    s <- region_stats[region_stats$Gene == g & !is.na(region_stats$P_adj_BH), ]
    p <- pooled_stats[pooled_stats$Gene == g, ]
    if (nrow(s) == 0)
        return(data.frame(Gene = g, Best_region = "", Best_padj = NA, Direction = "not estimable",
                          Regions_significant = "0/0", Pooled_slope = p$Slope, Pooled_padj = p$P_adj_BH))
    b <- s[which.min(s$P_value), ]
    sig <- s$P_adj_BH < 0.05
    dir_sig <- unique(sign(s$Slope[sig]))
    direction <- if (!any(sig)) "not significant" else
                 if (length(dir_sig) > 1) "mixed across regions" else
                 if (dir_sig > 0) "increasing" else "decreasing"
    data.frame(Gene = g, Best_region = if (any(sig)) b$Region else "", Best_padj = b$P_adj_BH,
               Direction = direction, Regions_significant = paste0(sum(sig), "/", nrow(s)),
               Pooled_slope = p$Slope, Pooled_padj = p$P_adj_BH)
}))

## ---------- Format and save ----------
fsig <- function(x) ifelse(is.na(x), "", formatC(signif(x, 3), format = "g", digits = 3))
fexp <- function(x) ifelse(is.na(x), "", formatC(x, format = "E", digits = 2))
region_out <- region_stats %>% mutate(across(c(Slope, SE, Pearson_r, R_squared), fsig),
                                      across(c(P_value, P_adj_BH), fexp))
pooled_out <- pooled_stats %>% mutate(across(c(Slope, SE, CI_low, CI_high), fsig),
                                      df = ifelse(is.na(df), "", formatC(df, format = "f", digits = 1)),
                                      across(c(P_value, P_adj_BH), fexp))
summary_out <- gene_summary %>% mutate(Pooled_slope = fsig(Pooled_slope),
                                       across(c(Best_padj, Pooled_padj), fexp))
write.csv(region_out,  file.path(out_dir, "Region_stratified_regression_donor_level.csv"), row.names = FALSE)
write.csv(pooled_out,  file.path(out_dir, "Pooled_mixed_model_regression.csv"), row.names = FALSE)
write.csv(summary_out, file.path(out_dir, "Gene_summary_for_cross_analysis_table.csv"), row.names = FALSE)

cat("\nPooled mixed model (Supplementary Table S22)\n")
print(pooled_out, row.names = FALSE)
cat("Reported pooled p: POLD1 2.46E-12, KCNAB1 3.83E-09\n")
cat("\nGene summary (Supplementary Table S23)\n")
print(summary_out, row.names = FALSE)
cat("\nSaved in:", out_dir, "\n")
