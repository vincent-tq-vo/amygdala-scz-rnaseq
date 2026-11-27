## ============================================================
## ARTIFACT CHECK + RESCORING (run in a fresh R session)
## Part A: contribution of single samples to the low-detection increased genes (FOXH1, F9, CD160, MYL7, APOA1)
##         includes DESeq2 outlier replacement and a fit with replacement turned off
## Part B: rescore all 20 genes in all six adjusted models with UNSHRUNKEN fold changes,
##         using the full prespecified rule: same direction, >= 50% of fold change, padj < 0.05
## Output: console + ~/Desktop/Sensitivity_analyses/rescore_*.csv, artifact_*.csv/png
## ============================================================
suppressPackageStartupMessages({ library(DESeq2)
    library(tximport)
    library(ggplot2) })
out <- path.expand("~/Desktop/Sensitivity_analyses")
dir.create(out, showWarnings = FALSE)
op <- function(f) file.path(out, f)
say <- function(...) cat("\n", ..., "\n")

ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438",
  "SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450",
  "SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459",
  "SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455",
         "SRR5361458","SRR5361462","SRR5361465","SRR5361466")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]
cov <- read.csv(path.expand("~/Desktop/CSVs/covariates_n27.csv"), stringsAsFactors = FALSE)
cov$SRR <- trimws(cov$SRR)
cv <- cov[match(ids, cov$SRR), ]
top20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT",
           "KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")

txi <- tximport(setNames(sapply(ids, fpath), ids), type = "salmon", tx2gene = tx2gene)
st <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")),
    Age_z = as.numeric(scale(cv$Age)), pH_z = as.numeric(scale(cv$pH)), PMI_z = as.numeric(scale(cv$PMI)),
    Tox = factor(ifelse(grepl("adverse|poison|overdose|toxicity|intoxication", cv$Cause, ignore.case = TRUE), "yes", "no"), c("no", "yes")))
dds0 <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
dds0 <- dds0[rowMeans(counts(dds0)) > 5, ]
dds <- DESeq(dds0, quiet = TRUE)
gid <- setNames(nm$gene_id[match(top20, nm$gene_name)], top20)
gid <- gid[gid %in% rownames(dds)]
norm <- counts(dds, normalized = TRUE)

## ================= PART A: ARTIFACT CHECK =================
check <- c("FOXH1", "F9", "CD160", "MYL7", "APOA1", "KCNAB1", "HAPLN1", "PCDHGC5")
replaced <- if ("replace" %in% names(mcols(dds))) mcols(dds)$replace else rep(FALSE, nrow(dds))
names(replaced) <- rownames(dds)
dds_norep <- DESeq(dds0, minReplicatesForReplace = Inf, quiet = TRUE)
r_prim <- results(dds, name = "condition_schizo_vs_control")
r_norep <- results(dds_norep, name = "condition_schizo_vs_control")
cooks <- assays(dds_norep)[["cooks"]]
art <- do.call(rbind, lapply(check, function(g) {
    i <- gid[g]
    x <- norm[i, ]
    s <- x[st$condition == "schizo"]
    c0 <- x[st$condition == "control"]
    data.frame(gene = g, raw_mean = round(mean(counts(dds)[i, ]), 1), zero_samples = sum(counts(dds)[i, ] == 0),
        scz_median = round(median(s), 1), ctrl_median = round(median(c0), 1),
        top2_scz_share_pct = round(100 * sum(head(sort(s, TRUE), 2)) / sum(s)),
        wilcoxon_p = signif(wilcox.test(s, c0)$p.value, 3),
        counts_replaced_in_primary = unname(replaced[i]),
        LFC_primary = round(r_prim[i, "log2FoldChange"], 2), padj_primary = signif(r_prim[i, "padj"], 3),
        LFC_no_replacement = round(r_norep[i, "log2FoldChange"], 2), padj_no_replacement = signif(r_norep[i, "padj"], 3),
        max_cooks = round(max(cooks[i, ]), 2), max_cooks_sample = names(which.max(cooks[i, ])))
}))
write.csv(art, op("artifact_summary.csv"), row.names = FALSE)
say("PART A  artifact summary (top2_scz_share_pct = % of all SCZ counts held by the 2 highest SCZ samples; 20% expected if even):")
print(art)
tab <- do.call(rbind, lapply(check, function(g) data.frame(gene = g, sample = ids, group = st$condition, normalized = norm[gid[g], ])))
write.csv(tab, op("artifact_per_sample_counts.csv"), row.names = FALSE)
p <- ggplot(tab, aes(group, normalized + 1, colour = group)) + geom_jitter(width = 0.15, size = 2) + scale_y_log10() +
    facet_wrap(~ gene, scales = "free_y", nrow = 2) + theme_bw() + labs(y = "Normalized count + 1 (log scale)", x = NULL) +
    theme(legend.position = "none")
ggsave(op("artifact_strip_plot.png"), p, width = 11, height = 5.5, dpi = 200, bg = "white")

## ================= PART B: RESCORING WITH UNSHRUNKEN FOLD CHANGES =================
score <- function(genes) { g <- nm$gene_id[nm$gene_name %in% genes]
    g <- g[g %in% rownames(norm)]
    colMeans(t(scale(t(log2(norm[g, , drop = FALSE] + 1))))) }
colData(dds0)$blood_z <- as.numeric(scale(score(c("HBB", "HBA1", "HBA2"))))
mk <- list(Inhib = c("GAD1","GAD2","SLC32A1"), Excit = c("SLC17A7","SLC17A6"), Astro = c("GFAP","AQP4","ALDH1L1"),
           Oligo = c("MBP","PLP1","MOBP"), Endo = c("CLDN5","FLT1"))
for (k in names(mk)) colData(dds0)[[paste0(k, "_z")]] <- as.numeric(scale(score(mk[[k]])))
models <- list(pH_PMI = ~ pH_z + PMI_z + condition, age_pH_PMI = ~ Age_z + pH_z + PMI_z + condition,
               drug_death = ~ pH_z + PMI_z + Tox + condition, blood = ~ blood_z + condition,
               inhib_marker = ~ Inhib_z + condition, all_markers = ~ Inhib_z + Excit_z + Astro_z + Oligo_z + Endo_z + condition)
prim_lfc <- r_prim[gid, "log2FoldChange"]
res_tab <- data.frame(gene = names(gid), LFC_primary_unshrunken = round(prim_lfc, 2), padj_primary = signif(r_prim[gid, "padj"], 3))
for (m in names(models)) {
    d <- dds0
    design(d) <- models[[m]]
    d <- DESeq(d, quiet = TRUE)
    r <- results(d, name = "condition_schizo_vs_control")[gid, ]
    ratio <- r$log2FoldChange / prim_lfc
    res_tab[[paste0("LFC_", m)]] <- round(r$log2FoldChange, 2)
    res_tab[[paste0("ratio_", m)]] <- round(ratio, 2)
    res_tab[[paste0("padj_", m)]] <- signif(r$padj, 3)
    res_tab[[paste0("pass_", m)]] <- !is.na(r$padj) & r$padj < 0.05 & ratio >= 0.5
    say("PART B ", m, ": genes meeting the full prespecified rule:", sum(res_tab[[paste0("pass_", m)]]), "/ 20")
}
res_tab$passed_of_6 <- rowSums(res_tab[, grep("^pass_", names(res_tab))])
res_tab <- res_tab[order(-res_tab$passed_of_6), ]
write.csv(res_tab, op("rescore_unshrunken_full_rule.csv"), row.names = FALSE)
say("PART B  passed out of 6 (same direction, >= 50% of unshrunken fold change, padj < 0.05):")
print(res_tab[, c("gene", "LFC_primary_unshrunken", grep("^pass_", names(res_tab), value = TRUE), "passed_of_6")])
say("DONE.")
