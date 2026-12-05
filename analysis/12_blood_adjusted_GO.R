## ============================================================
## BLOOD-ADJUSTED GENE ONTOLOGY RERUN  (run in a fresh R session)
## Tests whether the immune-response enrichment among increased genes remains
##           after adjustment for the blood score (HBB, HBA1, HBA2)
## Steps: 1. rebuild the n = 27 primary model exactly as in the paper (with checks)
##        2. fit ~ blood_z + condition
##        3. GO BP enrichment (same settings as Figure 1C) for both models
##        4. size-matched check: the same number of top genes from each model,
##           so lower power in the blood model cannot be mistaken for a lost signal
## Input:  Salmon quantification files for the 27 analyzed samples and tx2gene.csv
## Output: ~/Desktop/Sensitivity_analyses/bloodGO_term_comparison.csv (Supplementary Table S24)
##         and bloodGO_term_comparison_size_matched.csv
## Runtime: about 5-10 min
## ============================================================
suppressPackageStartupMessages({
    library(DESeq2)
    library(tximport)
    library(clusterProfiler)
    library(org.Hs.eg.db)
})
out <- path.expand("~/Desktop/Sensitivity_analyses")
dir.create(out, showWarnings = FALSE)
op <- function(f) file.path(out, f)
say <- function(...) cat("\n", ..., "\n")

## ---------- helper functions ----------
SIG_P <- 0.05
SIG_Q <- 0.2   # clusterProfiler defaults used in the paper
sig_terms <- function(df) df[!is.na(df$p.adjust) & df$p.adjust < SIG_P & !is.na(df$qvalue) & df$qvalue < SIG_Q, ]

## One row per GO term significant in EITHER model, per direction
compare_go <- function(prim_all, bl_all) {
    do.call(rbind, lapply(c("Decreased", "Increased"), function(cl) {
        p <- prim_all[prim_all$Cluster == cl, ]
        b <- bl_all[bl_all$Cluster == cl, ]
        ids <- union(sig_terms(p)$ID, sig_terms(b)$ID)
        if (!length(ids)) return(NULL)
        pi <- match(ids, p$ID)
        bi <- match(ids, b$ID)
        d <- data.frame(direction = cl, ID = ids,
            Description = ifelse(is.na(pi), b$Description[bi], p$Description[pi]),
            count_primary = p$Count[pi], padj_primary = signif(p$p.adjust[pi], 3),
            count_blood = b$Count[bi], padj_blood = signif(b$p.adjust[bi], 3), stringsAsFactors = FALSE)
        d$sig_primary <- ids %in% sig_terms(p)$ID
        d$sig_blood <- ids %in% sig_terms(b)$ID
        d$status <- ifelse(d$sig_primary & d$sig_blood, "kept",
                    ifelse(d$sig_primary, "lost after blood adjustment", "new after blood adjustment"))
        d[order(!d$sig_primary, pi, d$padj_blood), ]   # primary-model terms are listed in their Figure 1C order
    }))
}

## Count table for the console
summarize_go <- function(cmp) {
    do.call(rbind, lapply(split(cmp, cmp$direction), function(d) data.frame(
        direction = d$direction[1], terms_primary = sum(d$sig_primary), terms_blood = sum(d$sig_blood),
        kept = sum(d$status == "kept"), lost = sum(d$status == "lost after blood adjustment"),
        new = sum(d$status == "new after blood adjustment"))))
}

## Status of the six terms shown in Figure 1C for each direction
fig1c_status <- function(cmp, n = 6) {
    do.call(rbind, lapply(split(cmp, cmp$direction), function(d)
        head(d[d$sig_primary, c("direction", "Description", "padj_primary", "padj_blood", "status")], n)))
}
## ---------- end helper functions ----------

## ---------- 1. DATA: the 27 analyzed samples ----------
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

txi <- tximport(setNames(sapply(ids, fpath), ids), type = "salmon", tx2gene = tx2gene)
st <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")))
dds0 <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
dds0 <- dds0[rowMeans(counts(dds0)) > 5, ]
dds <- DESeq(dds0, quiet = TRUE)
r_pr <- results(dds, name = "condition_schizo_vs_control")
## direction from shrunken fold changes (normal prior), exactly as in the paper
r_pr$log2FoldChange <- lfcShrink(dds, coef = "condition_schizo_vs_control", res = r_pr, type = "normal", quiet = TRUE)$log2FoldChange
say("primary: genes tested", nrow(r_pr), "(reported: 27943) | padj < 0.05:", sum(r_pr$padj < 0.05, na.rm = TRUE),
    "(reported: 2790) | decreased:", sum(r_pr$padj < 0.05 & r_pr$log2FoldChange < 0, na.rm = TRUE), "(reported: 1036)")

## ---------- 2. BLOOD SCORE AND BLOOD-ADJUSTED MODEL ----------
norm <- counts(dds, normalized = TRUE)
hb <- nm$gene_id[nm$gene_name %in% c("HBB", "HBA1", "HBA2")]
hb <- hb[hb %in% rownames(norm)]
blood <- colMeans(t(scale(t(log2(norm[hb, , drop = FALSE] + 1)))))
say("blood score: genes used", length(hb), "(reported: 3) | SCZ vs control Wilcoxon p =",
    signif(wilcox.test(blood[st$condition == "schizo"], blood[st$condition == "control"])$p.value, 2), "(reported: 0.001)")
d_bl <- dds0
colData(d_bl)$blood_z <- as.numeric(scale(blood))
design(d_bl) <- ~ blood_z + condition
d_bl <- DESeq(d_bl, quiet = TRUE)
r_bl <- results(d_bl, name = "condition_schizo_vs_control")
r_bl$log2FoldChange <- lfcShrink(d_bl, coef = "condition_schizo_vs_control", res = r_bl, type = "normal", quiet = TRUE)$log2FoldChange
say("Blood model: padj < 0.05:", sum(r_bl$padj < 0.05, na.rm = TRUE),
    "| decreased:", sum(r_bl$padj < 0.05 & r_bl$log2FoldChange < 0, na.rm = TRUE),
    "| increased:", sum(r_bl$padj < 0.05 & r_bl$log2FoldChange > 0, na.rm = TRUE))
say("Correlation of fold changes, primary vs blood model, all tested genes: Pearson r =",
    round(cor(r_pr$log2FoldChange, r_bl$log2FoldChange, use = "complete.obs"), 3))

## ---------- 3. GO ENRICHMENT, SAME SETTINGS AS FIGURE 1C ----------
ent <- function(x) unique(suppressMessages(suppressWarnings(
    bitr(sub("\\..*", "", x), "ENSEMBL", "ENTREZID", org.Hs.eg.db)))$ENTREZID)
uni <- ent(rownames(dds))     # same tested genes in both models
go_all <- function(dn, up) {  # cutoffs of 1 keep every term; significance is applied afterwards with sig_terms()
    cc <- compareCluster(list(Decreased = ent(dn), Increased = ent(up)), fun = "enrichGO", OrgDb = org.Hs.eg.db,
                         ont = "BP", universe = uni, pvalueCutoff = 1, qvalueCutoff = 1)
    as.data.frame(cc)
}
sig_ids <- function(r, dir) rownames(r)[which(r$padj < 0.05 & sign(r$log2FoldChange) == dir)]
go_pr <- go_all(sig_ids(r_pr, -1), sig_ids(r_pr, 1))
go_bl <- go_all(sig_ids(r_bl, -1), sig_ids(r_bl, 1))
say("primary GO: significant terms decreased", sum(sig_terms(go_pr)$Cluster == "Decreased"), "(reported: 57) | increased",
    sum(sig_terms(go_pr)$Cluster == "Increased"), "(reported: 54)")

cmp <- compare_go(go_pr, go_bl)
write.csv(cmp, op("bloodGO_term_comparison.csv"), row.names = FALSE)
say("RESULT 1: GO terms by direction (padj < 0.05, q < 0.2)")
print(summarize_go(cmp), row.names = FALSE)
say("RESULT 2: the six terms shown in Figure 1C")
print(fig1c_status(cmp), row.names = FALSE)

## ---------- 4. SIZE-MATCHED CHECK ----------
## The blood score differs between groups (p = 0.001), so the blood model has less power and fewer
## significant genes. Taking the same number of top genes (by p-value) from the blood model as were
## significant in the primary model separates a loss of power from a loss of the immune signal.
top_n <- function(r, dir, n) { k <- which(!is.na(r$pvalue) & sign(r$log2FoldChange) == dir)
    rownames(r)[k][order(r$pvalue[k])][seq_len(min(n, length(k)))] }
n_dn <- length(sig_ids(r_pr, -1))
n_up <- length(sig_ids(r_pr, 1))
go_bl_matched <- go_all(top_n(r_bl, -1, n_dn), top_n(r_bl, 1, n_up))
cmp_m <- compare_go(go_pr, go_bl_matched)
write.csv(cmp_m, op("bloodGO_term_comparison_size_matched.csv"), row.names = FALSE)
say("RESULT 3: size-matched (top", n_dn, "decreased and top", n_up, "increased genes from the blood model)")
print(summarize_go(cmp_m), row.names = FALSE)
print(fig1c_status(cmp_m), row.names = FALSE)
say("New terms in the size-matched blood analysis:")
print(cmp_m[cmp_m$status == "new after blood adjustment", c("direction", "Description", "count_blood", "padj_blood")], row.names = FALSE)
say("Terms significant in the blood-adjusted model (all genes padj < 0.05):")
print(cmp[cmp$sig_blood, c("direction", "Description", "count_blood", "padj_blood")], row.names = FALSE)

say("DONE.")
