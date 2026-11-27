## ============================================================
## SHRINKAGE ESTIMATORS: apeglm (default and nbinomR optimizers) and ashr vs the normal prior
## Manuscript: Methods 2.3, Table 3 (ashr and apeglm columns)
## Run in a fresh R session. Input locations are listed in README.md.
## ============================================================
## apeglm vs normal prior: overlap of strict gene sets and the 20 selected genes
suppressPackageStartupMessages({ library(DESeq2)
    library(tximport) })
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438",
"SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450",
"SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459",
"SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455",
"SRR5361458","SRR5361462","SRR5361465","SRR5361466")
top20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT",
"KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")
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
dds <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
dds <- dds[rowMeans(counts(dds)) > 5, ]
dds <- DESeq(dds, quiet = TRUE)
rn <- as.data.frame(lfcShrink(dds, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE))
ra <- suppressWarnings(as.data.frame(lfcShrink(dds, coef = "condition_schizo_vs_control", type = "apeglm", quiet = TRUE)))
sn <- rownames(rn)[which(rn$padj < 0.05 & abs(rn$log2FoldChange) > 1)]
sa <- rownames(ra)[which(ra$padj < 0.05 & abs(ra$log2FoldChange) > 1)]
g20 <- nm$gene_id[match(top20, nm$gene_name)]
cat("\nstrict genes: normal", length(sn), "| apeglm", length(sa), "| of the", length(sn), "normal-prior genes, also strict with apeglm:", length(intersect(sn, sa)), "\n")
cat("of the 20 selected genes, |log2FC| > 1 and padj < 0.05 with apeglm:", sum(g20 %in% sa), "of 20 | apeglm log2FC range:",
paste(round(range(abs(ra[g20, "log2FoldChange"])), 2), collapse = " to "), "\n")
print(data.frame(gene = top20, LFC_normal = round(rn[g20, "log2FoldChange"], 2), LFC_apeglm = round(ra[g20, "log2FoldChange"], 2)), row.names = FALSE)

## Re-estimate TUBB2A, PCDHGB5, PCDHGA1: apeglm (alternative optimizer) + ashr
if (!requireNamespace("ashr", quietly = TRUE)) install.packages("ashr")
suppressPackageStartupMessages({ library(DESeq2)
    library(tximport) })
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438",
"SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450",
"SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459",
"SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455",
"SRR5361458","SRR5361462","SRR5361465","SRR5361466")
top20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT",
"KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")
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
dds <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
dds <- dds[rowMeans(counts(dds)) > 5, ]
dds <- DESeq(dds, quiet = TRUE)
g20 <- setNames(nm$gene_id[match(top20, nm$gene_name)], top20)
co <- "condition_schizo_vs_control"
raw <- as.data.frame(results(dds, name = co))
ape_r <- suppressWarnings(as.data.frame(lfcShrink(dds, coef = co, type = "apeglm", apeMethod = "nbinomR", quiet = TRUE)))
ash <- as.data.frame(lfcShrink(dds, coef = co, type = "ashr", quiet = TRUE))
tab <- data.frame(gene = top20, unshrunken = round(raw[g20, "log2FoldChange"], 2), padj = signif(raw[g20, "padj"], 3),
apeglm_nbinomR = round(ape_r[g20, "log2FoldChange"], 2), ashr = round(ash[g20, "log2FoldChange"], 2))
strict <- function(r) r[g20, "padj"] < 0.05 & abs(r[g20, "log2FoldChange"]) > 1
tab$strict_apeglm_nbinomR <- strict(ape_r)
tab$strict_ashr <- strict(ash)
print(tab, row.names = FALSE)
cat("\nstrict of 20: apeglm (nbinomR)", sum(tab$strict_apeglm_nbinomR, na.rm = TRUE), "| ashr", sum(tab$strict_ashr, na.rm = TRUE), "\n")
cat("three genes:\n")
print(tab[tab$gene %in% c("TUBB2A", "PCDHGB5", "PCDHGA1"), ], row.names = FALSE)
cat("ashr strict genes overall:", sum(ash$padj < 0.05 & abs(ash$log2FoldChange) > 1, na.rm = TRUE), "\n")
