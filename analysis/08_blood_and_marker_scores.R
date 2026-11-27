## ============================================================
## BLOOD SCORE, MARKER-GENE SCORES AND RELATED CHECKS (run in a fresh R session)
## Primary model throughout: diagnosis only (n = 27)
## 1. GPR75 vs unnamed gene (symbol rule)
## 2. Blood: score by group, by drug-related death, and blood-adjusted top 20 (incl. FOXH1)
## 3. Marker-gene cell-type scores: by group, inhibitory-only adjustment, all-marker adjustment
## 4. n = 28 results (shrunken fold changes, same thresholds)
## 5. GO dotplot (universe = tested genes; Figure 1C)
## Output: ~/Desktop/Sensitivity_analyses/
## ============================================================
suppressPackageStartupMessages({
    library(DESeq2)
    library(tximport)
    library(clusterProfiler)
    library(org.Hs.eg.db)
    library(enrichplot)
    library(ggplot2)
})
out <- path.expand("~/Desktop/Sensitivity_analyses")
dir.create(out, showWarnings = FALSE)
op <- function(f) file.path(out, f)
say <- function(...) cat("\n", ..., "\n")

ids_28 <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438",
  "SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450",
  "SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459",
  "SRR5361460","SRR5361461","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455",
         "SRR5361458","SRR5361461","SRR5361462","SRR5361465","SRR5361466")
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
top20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT",
           "KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")

make_dds <- function(ids) {
    txi <- tximport(setNames(sapply(ids, fpath), ids), type = "salmon", tx2gene = tx2gene)
    st <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")))
    d <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
    d <- d[rowMeans(counts(d)) > 5, ]
    DESeq(d, quiet = TRUE)
}
shrunk <- function(d) { r <- as.data.frame(lfcShrink(d, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE))
    r$gene_name <- nm$gene_name[match(rownames(r), nm$gene_id)]
    r }
raw_res <- function(d) { r <- as.data.frame(results(d, name = "condition_schizo_vs_control"))
    r$gene_name <- nm$gene_name[match(rownames(r), nm$gene_id)]
    r }
tab20 <- function(r, lab) { x <- r[r$gene_name %in% top20, c("gene_name", "log2FoldChange", "padj")]
    x <- x[!duplicated(x$gene_name), ]
    names(x)[2:3] <- paste0(names(x)[2:3], "_", lab)
    x }
adjusted_top20 <- function(d, form, lab) {
    design(d) <- form
    d <- DESeq(d, quiet = TRUE)
    r <- raw_res(d)
    t <- merge(tab20(res, "orig"), tab20(r, lab), by = "gene_name")
    write.csv(t, op(paste0("followup_top20_", lab, ".csv")), row.names = FALSE)
    say(lab, ": top 20 still significant", sum(t[[paste0("padj_", lab)]] < 0.05, na.rm = TRUE), "/ 20 | same direction",
        sum(sign(t$log2FoldChange_orig) == sign(t[[paste0("log2FoldChange_", lab)]])), "/ 20 | DE genes overall",
        sum(r$padj < 0.05, na.rm = TRUE), "(vs 2790)")
    print(t, digits = 3)
    invisible(t)
}

dds <- make_dds(setdiff(ids_28, "SRR5361461"))
res <- shrunk(dds)
norm <- counts(dds, normalized = TRUE)
ids <- colnames(dds)
grp <- colData(dds)$condition
cv <- cov[match(ids, cov$SRR), ]
drug <- grepl("adverse|poison|overdose|toxicity|intoxication", cv$Cause, ignore.case = TRUE)
score <- function(genes) { gid <- rownames(res)[res$gene_name %in% genes]
    if (!length(gid)) return(rep(NA, ncol(norm)))
    colMeans(t(scale(t(log2(norm[gid, , drop = FALSE] + 1))))) }

## ---------- 1. GPR75 vs ENSG00000277277 ----------
g <- res[grepl("^ENSG00000277277", rownames(res)), ]
say("1. ENSG00000277277 symbol in tx2gene:", ifelse(is.na(g$gene_name) | g$gene_name == "", "NONE (no annotated symbol)", g$gene_name),
    "| org.Hs.eg.db symbol:", suppressMessages(mapIds(org.Hs.eg.db, "ENSG00000277277", "SYMBOL", "ENSEMBL")))

## ---------- 2. Blood ----------
blood <- score(c("HBB", "HBA1", "HBA2"))
say("2. blood score SCZ vs control: Wilcoxon p =", signif(wilcox.test(blood ~ grp)$p.value, 3))
say("2. blood score drug-related deaths (n =", sum(drug), ") vs all other donors: Wilcoxon p =",
    signif(wilcox.test(blood[drug], blood[!drug])$p.value, 3))
sz <- grp == "schizo"
say("2. within SCZ only, drug-related (n =", sum(drug & sz), ") vs natural (n =", sum(!drug & sz), "): Wilcoxon p =",
    signif(wilcox.test(blood[drug & sz], blood[!drug & sz])$p.value, 3),
    "| medians:", round(median(blood[drug & sz]), 2), "vs", round(median(blood[!drug & sz]), 2))
d2 <- dds
colData(d2)$blood_z <- as.numeric(scale(blood))
tb <- adjusted_top20(d2, ~ blood_z + condition, "blood_adj")
say("2. FOXH1 after blood adjustment: log2FC", round(tb$log2FoldChange_blood_adj[tb$gene_name == "FOXH1"], 2),
    "| padj", signif(tb$padj_blood_adj[tb$gene_name == "FOXH1"], 3))

## ---------- 3. Marker-gene cell-type scores ----------
markers <- list(Inhib = c("GAD1", "GAD2", "SLC32A1"), Excit = c("SLC17A7", "SLC17A6"),
                Astro = c("GFAP", "AQP4", "ALDH1L1"), Oligo = c("MBP", "PLP1", "MOBP"),
                Micro = c("CX3CR1", "P2RY12", "CSF1R"), Endo = c("CLDN5", "FLT1"), Mural = c("PDGFRB", "RGS5"))
sc <- sapply(markers, score)
rownames(sc) <- ids
write.csv(sc, op("followup3_marker_scores.csv"))
mt <- do.call(rbind, lapply(names(markers), function(k) data.frame(cell_type = k,
    markers_found = sum(res$gene_name %in% markers[[k]]), control_mean = round(mean(sc[!sz, k]), 3),
    scz_mean = round(mean(sc[sz, k]), 3), p_wilcoxon = signif(wilcox.test(sc[, k] ~ grp)$p.value, 3))))
write.csv(mt, op("followup3_marker_scores_by_group.csv"), row.names = FALSE)
say("3. marker-gene scores (mean z-scored log2 expression), SCZ vs control:")
print(mt)
d3 <- dds
colData(d3)$inhib_z <- as.numeric(scale(sc[, "Inhib"]))
adjusted_top20(d3, ~ inhib_z + condition, "inhib_marker_adj")
d4 <- dds
for (k in c("Inhib", "Excit", "Astro", "Oligo", "Endo")) colData(d4)[[paste0(k, "_z")]] <- as.numeric(scale(sc[, k]))
adjusted_top20(d4, ~ Inhib_z + Excit_z + Astro_z + Oligo_z + Endo_z + condition, "all_marker_adj")

## ---------- 4. n = 28 results ----------
r28 <- shrunk(make_dds(ids_28))
s27 <- rownames(res)[which(res$padj < 0.05 & abs(res$log2FoldChange) > 1)]
s28 <- rownames(r28)[which(r28$padj < 0.05 & abs(r28$log2FoldChange) > 1)]
d27 <- rownames(res)[which(res$padj < 0.05)]
say("4. n = 28: DE genes", sum(r28$padj < 0.05, na.rm = TRUE), "(n = 27: 2790) | strict (shrunken)", length(s28),
    "(n = 27: 165) | of the 165, still strict at n = 28:", length(intersect(s27, s28)),
    "| of the 2790, still padj < 0.05 at n = 28:", sum(r28[d27, "padj"] < 0.05, na.rm = TRUE))

## ---------- 5. GO dot plot (Figure 1C) ----------
sig <- res[!is.na(res$padj) & res$padj < 0.05, ]
ent <- function(x) unique(suppressMessages(suppressWarnings(bitr(sub("\\..*", "", x), "ENSEMBL", "ENTREZID", org.Hs.eg.db)))$ENTREZID)
uni <- ent(rownames(res))
cc <- compareCluster(list(Decreased = ent(rownames(sig)[sig$log2FoldChange < 0]),
                          Increased = ent(rownames(sig)[sig$log2FoldChange > 0])),
                     fun = "enrichGO", OrgDb = org.Hs.eg.db, ont = "BP", universe = uni, pvalueCutoff = 0.05)
write.csv(as.data.frame(cc), op("followup5_GO_compareCluster.csv"), row.names = FALSE)
p <- dotplot(cc, showCategory = 6, label_format = 40) +
    ggtitle("GO biological processes (universe = 27,943 tested genes)") + theme(plot.title = element_text(size = 11))
ggsave(op("Figure1D_GO_replacement.png"), p, width = 7.5, height = 6.5, dpi = 300, bg = "white")
say("5. GO dotplot saved: Figure1D_GO_replacement.png | terms decreased:", sum(as.data.frame(cc)$Cluster == "Decreased"),
    "| increased:", sum(as.data.frame(cc)$Cluster == "Increased"))

say("DONE.")
