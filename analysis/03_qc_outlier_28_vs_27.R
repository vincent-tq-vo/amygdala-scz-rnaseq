## ============================================================
## OUTLIER CHECK: results with SRR5361461 included (n = 28) vs excluded (n = 27)
## Reruns the primary DESeq2 analysis on all 28 samples and compares it
## with the 27-sample analysis (same pipeline, same thresholds).
## Output: ~/Desktop/Paper_CSVs/outlier_check/   (~5 min)
## Run in a fresh R session.
## ============================================================

suppressPackageStartupMessages({ library(DESeq2)
    library(tximport)
    library(ggplot2)
    library(ggrepel)
    library(pheatmap) })

out_dir <- path.expand("~/Desktop/Paper_CSVs/outlier_check")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
op <- function(f) file.path(out_dir, f)

ids28 <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438",
           "SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449",
           "SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456",
           "SRR5361458","SRR5361459","SRR5361460","SRR5361461","SRR5361462","SRR5361463",
           "SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455",
         "SRR5361458","SRR5361461","SRR5361462","SRR5361465","SRR5361466")
ids27 <- setdiff(ids28, "SRR5361461")

base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
build_path <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
                            if (file.exists(a)) a else if (file.exists(b)) b else NA }
files <- setNames(sapply(ids28, build_path), ids28)
stopifnot(!any(is.na(files)))
tx_path <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(tx_path[file.exists(tx_path)][1])
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]

run <- function(ids) {
    st <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"),
                                                         levels = c("control", "schizo")))
    txi <- tximport(files[ids], type = "salmon", tx2gene = tx2gene)
    d <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
    d <- DESeq(d[rowMeans(counts(d)) > 5, ], quiet = TRUE)
    r <- as.data.frame(lfcShrink(d, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE))
    r$gene_id <- rownames(r)
    r$gene_name <- nm$gene_name[match(r$gene_id, nm$gene_id)]
    list(dds = d, res = r)
}
cat("Fitting 27-sample model...\n")
m27 <- run(ids27)
cat("Fitting 28-sample model...\n")
m28 <- run(ids28)

## ---- Genome-wide comparison ----
strict <- function(r) r$gene_id[!is.na(r$padj) & r$padj < 0.05 & abs(r$log2FoldChange) > 1]
both <- merge(m27$res[, c("gene_id", "log2FoldChange")], m28$res[, c("gene_id", "log2FoldChange")],
              by = "gene_id", suffixes = c("_27", "_28"))
gw <- data.frame(Measure = c("Genes tested", "padj < 0.05", "Strict (padj < 0.05, |LFC| > 1)",
                             "Strict genes shared with 27-sample analysis", "Genome-wide LFC correlation"),
                 n27 = c(nrow(m27$res), sum(m27$res$padj < 0.05, na.rm = TRUE), length(strict(m27$res)), NA, NA),
                 n28 = c(nrow(m28$res), sum(m28$res$padj < 0.05, na.rm = TRUE), length(strict(m28$res)),
                         length(intersect(strict(m27$res), strict(m28$res))),
                         round(cor(both$log2FoldChange_27, both$log2FoldChange_28), 3)))
write.csv(gw, op("genomewide_27_vs_28.csv"), row.names = FALSE)
cat("\n=== GENOME-WIDE ===\n")
print(gw, row.names = FALSE)

## ---- Top 20: same rule as the covariate checks ----
top20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT",
           "KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")
t <- merge(m27$res[, c("gene_id", "gene_name", "log2FoldChange", "padj")],
           m28$res[, c("gene_id", "log2FoldChange", "padj")], by = "gene_id", suffixes = c("_27", "_28"))
t <- t[t$gene_name %in% top20, ]
t <- t[order(t$padj_27), ]
t <- t[!duplicated(t$gene_name), ]
t$ratio  <- t$log2FoldChange_28 / t$log2FoldChange_27
t$status <- ifelse(t$ratio >= 0.5 & !is.na(t$padj_28) & t$padj_28 < 0.05, "robust",
                   ifelse(t$ratio >= 0.5, "direction held (weaker p)", "attenuated"))
write.csv(t, op("top20_27_vs_28.csv"), row.names = FALSE)
cat("\n=== TOP 20 ===\n")
print(data.frame(Gene = t$gene_name, LFC_27 = round(t$log2FoldChange_27, 2), LFC_28 = round(t$log2FoldChange_28, 2),
                 padj_28 = signif(t$padj_28, 3), ratio = round(t$ratio, 2), status = t$status), row.names = FALSE)
cat("\nrobust:", sum(t$status == "robust"), "| direction held:", sum(t$status != "attenuated"), "of", nrow(t), "\n")

## ---- Supplementary figure: where the outlier sits (28 samples) ----
vsd <- vst(m28$dds, blind = TRUE)
pca <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pv <- round(100 * attr(pca, "percentVar"))
pca$Group <- ifelse(pca$condition == "control", "Control", "Schizophrenia")
pca$lab <- ifelse(pca$name == "SRR5361461", "SRR5361461", "")
p <- ggplot(pca, aes(PC1, PC2, colour = Group)) + geom_point(size = 3) +
    geom_point(data = pca[pca$lab != "", ], shape = 21, size = 6, colour = "black", stroke = 1) +
    geom_text_repel(aes(label = lab), colour = "black", size = 3.5, seed = 1) +
    labs(title = "PCA with all 28 samples", x = paste0("PC1: ", pv[1], "% variance"),
         y = paste0("PC2: ", pv[2], "% variance")) + theme_minimal(base_size = 13)
ggsave(op("Supp_PCA_28_samples.png"), p, width = 8, height = 6, dpi = 300, bg = "white")
d28 <- dist(t(assay(vsd)))
ann <- data.frame(Group = ifelse(colnames(vsd) %in% scz, "Schizophrenia", "Control"), row.names = colnames(vsd))
pheatmap(as.matrix(d28), clustering_distance_rows = d28, clustering_distance_cols = d28,
         annotation_col = ann, annotation_row = ann, fontsize = 7,
         annotation_colors = list(Group = c(Control = "#2E5A88", Schizophrenia = "#9B2226")),
         main = "Sample-to-sample distances, all 28 samples",
         filename = op("Supp_Sample_distance_28_samples.png"), width = 8, height = 10)

## ---- Objective outlier score, same rule for every sample ----
## Mean distance of each sample to all others, as a robust z-score
## (median and MAD). Common cutoff: z > 3.
dm <- as.matrix(d28)
diag(dm) <- NA
md <- rowMeans(dm, na.rm = TRUE)
z  <- (md - median(md)) / mad(md)
score <- data.frame(SRR = names(z), Group = ann[names(z), "Group"],
                    mean_distance = round(md, 1), robust_z = round(z, 2))
score <- score[order(-score$robust_z), ]
write.csv(score, op("outlier_scores_28_samples.csv"), row.names = FALSE)
cat("\n=== OUTLIER SCORES (top 6; flag if robust_z > 3) ===\n")
print(head(score, 6), row.names = FALSE)

cat("\nSaved in:", out_dir, "\n")
