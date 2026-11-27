## ============================================================
## PRIMARY ANALYSIS: DIFFERENTIAL EXPRESSION, 20-GENE SELECTION AND COHORT-LEVEL CHECKS
## Run after script 01 (needs tx2gene.csv and covariates_n27.csv).
##   1. DESeq2, design ~ condition, 27 samples; genes with mean raw count > 5 tested;
##      Wald test, Benjamini-Hochberg; fold changes shrunken with lfcShrink (normal prior)
##   2. Result tables: all tested genes, padj < 0.05, and padj < 0.05 with |log2FC| > 1
##   3. 20-gene selection (Methods 2.3): consistency score = -log10(padj) / mean within-group
##      coefficient of variation of normalized counts; protein-coding genes (NCBI gene type in
##      org.Hs.eg.db) with a gene symbol; top 10 increased and top 10 decreased
##   4. Principal components (500 most variable genes) vs brain pH and PMI (Spearman)
##   5. KEGG WNT signaling pathway (hsa04310): Fisher's exact test
##   6. Genome-wide effect of adjusting for pH + PMI, and for pH + PMI + drug-related death
## Manuscript: Methods 2.3-2.5, Sections 3.1-3.3, Table 2, Supplementary Tables S5, S8-S10,
##             S15 and S17
## Output: ~/Desktop/Primary_analysis/
## Runtime: about 5-10 min. Needs internet once (KEGG gene lists).
## Run in a fresh R session.
## ============================================================
suppressPackageStartupMessages({
    library(DESeq2)
    library(tximport)
    library(AnnotationDbi)
    library(org.Hs.eg.db)
    library(clusterProfiler)
})
out_dir <- path.expand("~/Desktop/Primary_analysis")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
op <- function(f) file.path(out_dir, f)

## ---------- input ----------
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438",
  "SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450",
  "SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459",
  "SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455",
         "SRR5361458","SRR5361462","SRR5361465","SRR5361466")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
quant_file <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
                            if (file.exists(a)) a else if (file.exists(b)) b else NA }
files <- setNames(sapply(ids, quant_file), ids)
if (any(is.na(files))) stop("Salmon files not found for: ", paste(ids[is.na(files)], collapse = ", "))
txp <- path.expand(c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv"))
if (!any(file.exists(txp))) stop("tx2gene.csv not found; run script 01 first")
tx2gene <- read.csv(txp[file.exists(txp)][1])
gene_names <- unique(tx2gene[, c("gene_id", "gene_name")])
gene_names <- gene_names[!duplicated(gene_names$gene_id), ]
cov <- read.csv(path.expand("~/Desktop/CSVs/covariates_n27.csv"), stringsAsFactors = FALSE)
cov$SRR <- trimws(cov$SRR)
cov <- cov[match(ids, cov$SRR), ]
stopifnot(identical(cov$SRR, ids))

## ---------- 1. primary DESeq2 model ----------
txi <- tximport(files, type = "salmon", tx2gene = tx2gene)
coldata <- data.frame(row.names = ids,
                      condition  = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")),
                      pH_z       = as.numeric(scale(cov$pH)),
                      PMI_z      = as.numeric(scale(cov$PMI)),
                      drug_death = factor(grepl("adverse|poison|overdose|toxicity|intoxication", cov$Cause, ignore.case = TRUE)))
dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = ~ condition)
dds <- dds[rowMeans(counts(dds)) > 5, ]
dds <- DESeq(dds, quiet = TRUE)
unshrunk <- results(dds, name = "condition_schizo_vs_control")
shrunk   <- lfcShrink(dds, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE)

res <- data.frame(gene_id = rownames(dds),
                  gene_name = gene_names$gene_name[match(rownames(dds), gene_names$gene_id)],
                  baseMean = unshrunk$baseMean,
                  log2FoldChange = shrunk$log2FoldChange,            # shrunken (normal prior)
                  lfcSE = shrunk$lfcSE,
                  log2FoldChange_unshrunken = unshrunk$log2FoldChange,
                  stat = unshrunk$stat, pvalue = unshrunk$pvalue, padj = unshrunk$padj)
res <- res[order(res$padj), ]

## ---------- 2. result tables ----------
sig    <- res[!is.na(res$padj) & res$padj < 0.05, ]
strict <- sig[abs(sig$log2FoldChange) > 1, ]
write.csv(res,    op("DE_all_tested_genes.csv"), row.names = FALSE)   # Supplementary Table S8
write.csv(sig,    op("DE_padj_0.05.csv"),         row.names = FALSE)   # Supplementary Table S9
write.csv(strict, op("DE_strict_165.csv"),        row.names = FALSE)   # Supplementary Table S10
write.csv(as.data.frame(counts(dds, normalized = TRUE)), op("normalized_counts.csv"))
cat("genes tested:", nrow(res), "(reported: 27943)\n")
cat("padj < 0.05:", nrow(sig), "(reported: 2790) | decreased:", sum(sig$log2FoldChange < 0), "(reported: 1036)\n")
cat("padj < 0.05 and |log2FC| > 1:", nrow(strict), "(reported: 165) | increased:", sum(strict$log2FoldChange > 0), "(reported: 134)\n")

## ---------- 3. 20-gene selection ----------
norm <- counts(dds, normalized = TRUE)
is_scz <- ids %in% scz
cv <- function(m) apply(m, 1, sd) / rowMeans(m)
sel <- strict
sel$mean_cv <- (cv(norm[sel$gene_id, !is_scz, drop = FALSE]) + cv(norm[sel$gene_id, is_scz, drop = FALSE])) / 2
sel$consistency_score <- -log10(sel$padj) / sel$mean_cv
ens <- sub("\\..*$", "", sel$gene_id)
sel$ncbi_gene_type <- unname(suppressMessages(mapIds(org.Hs.eg.db, keys = ens, keytype = "ENSEMBL",
                                                     column = "GENETYPE", multiVals = "first")))
sel <- sel[sel$ncbi_gene_type %in% "protein-coding" & !is.na(sel$gene_name) & !grepl("^ENSG", sel$gene_name), ]
sel <- sel[order(-sel$consistency_score), ]
sel <- sel[!duplicated(sel$gene_name), ]
top20 <- rbind(cbind(direction = "Increased", head(sel[sel$log2FoldChange > 0, ], 10)),
               cbind(direction = "Decreased", head(sel[sel$log2FoldChange < 0, ], 10)))
write.csv(top20[, c("direction", "gene_name", "gene_id", "log2FoldChange", "log2FoldChange_unshrunken", "padj",
                    "mean_cv", "consistency_score")], op("selected_20_genes.csv"), row.names = FALSE)   # Table 2
reported20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT",
                "KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")
cat("\nSelected 20 genes:\n")
print(top20[, c("direction", "gene_name", "log2FoldChange", "padj", "consistency_score")], row.names = FALSE)
cat("Same 20 genes as reported in Table 2:", setequal(top20$gene_name, reported20), "\n")

## ---------- 4. principal components vs pH and PMI ----------
vsd <- vst(dds, blind = TRUE)
mat <- assay(vsd)
mat <- mat[order(-apply(mat, 1, var))[1:500], ]
pca <- prcomp(t(mat))
pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2))
pc_cov <- do.call(rbind, lapply(1:3, function(k) do.call(rbind, lapply(c("pH", "PMI"), function(v) {
    ct <- suppressWarnings(cor.test(pca$x[, k], cov[[v]], method = "spearman"))
    data.frame(PC = sprintf("PC%d (%d%%)", k, pct[k]), Covariate = ifelse(v == "pH", "Brain pH", "PMI"),
               Spearman_rho = round(unname(ct$estimate), 3), P_value = signif(ct$p.value, 3))
}))))
write.csv(pc_cov, op("PC_vs_pH_PMI.csv"), row.names = FALSE)   # Supplementary Table S5
cat("\nPrincipal components vs pH and PMI (reported: PC1 29%, PC2 14%; all p > 0.10):\n")
print(pc_cov, row.names = FALSE)

## ---------- 5. KEGG WNT signaling pathway ----------
kegg <- download_KEGG("hsa")
wnt_entrez <- kegg$KEGGPATHID2EXTID$to[kegg$KEGGPATHID2EXTID$from == "hsa04310"]
entrez <- suppressMessages(mapIds(org.Hs.eg.db, keys = sub("\\..*$", "", res$gene_id), keytype = "ENSEMBL",
                                  column = "ENTREZID", multiVals = "first"))
in_wnt <- !is.na(entrez) & entrez %in% wnt_entrez
is_sig <- !is.na(res$padj) & res$padj < 0.05
## WNT genes vs all other tested genes (Methods 2.5)
wnt_tab <- table(factor(in_wnt, c(TRUE, FALSE)), factor(is_sig, c(TRUE, FALSE)))
wnt_p <- fisher.test(wnt_tab)$p.value
write.csv(res[in_wnt, ], op("WNT_pathway_genes.csv"), row.names = FALSE)   # Supplementary Table S15
cat("\nWNT pathway: padj < 0.05 in", sum(in_wnt & is_sig), "of", sum(in_wnt), "tested genes (reported: 19 of 167) | Fisher p =",
    signif(wnt_p, 2), "(reported: 0.52)\n")

## ---------- 6. genome-wide effect of covariate adjustment ----------
fit_adjusted <- function(design) {
    d <- dds
    design(d) <- design
    d <- DESeq(d, quiet = TRUE)
    s <- lfcShrink(d, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE)
    list(dds = d, lfc = s$log2FoldChange, padj = s$padj)
}
adj1 <- fit_adjusted(~ pH_z + PMI_z + condition)
adj2 <- fit_adjusted(~ pH_z + PMI_z + drug_death + condition)
strict_of <- function(a) rownames(dds)[which(a$padj < 0.05 & abs(a$lfc) > 1)]
n_cov <- function(a, name) sum(results(a$dds, name = name)$padj < 0.05, na.rm = TRUE)
gw <- data.frame(
    Model = c("Primary (~ condition)", "pH + PMI adjusted", "pH + PMI + drug-related death adjusted"),
    Strict_genes = c(nrow(strict), length(strict_of(adj1)), length(strict_of(adj2))),
    Shared_with_primary_165 = c(nrow(strict), length(intersect(strict_of(adj1), strict$gene_id)),
                                length(intersect(strict_of(adj2), strict$gene_id))),
    padj05_genes = c(nrow(sig), sum(adj1$padj < 0.05, na.rm = TRUE), sum(adj2$padj < 0.05, na.rm = TRUE)),
    LFC_correlation_with_primary = round(c(1, cor(shrunk$log2FoldChange, adj1$lfc, use = "complete.obs"),
                                           cor(shrunk$log2FoldChange, adj2$lfc, use = "complete.obs")), 3),
    Covariate_effect = c("", sprintf("pH affects %d genes, PMI %d (padj < 0.05)", n_cov(adj1, "pH_z"), n_cov(adj1, "PMI_z")),
                         sprintf("drug-related death affects %d genes (padj < 0.05)", n_cov(adj2, "drug_death_TRUE_vs_FALSE"))))
write.csv(gw, op("genomewide_covariate_adjustment.csv"), row.names = FALSE)   # Supplementary Table S17
cat("\nGenome-wide effect of covariate adjustment (reported: pH + PMI, Pearson r = 0.975):\n")
print(gw, row.names = FALSE)

writeLines(capture.output(sessionInfo()), op("sessionInfo_primary_analysis.txt"))
cat("\nDONE. Files are in", out_dir, "\n")
