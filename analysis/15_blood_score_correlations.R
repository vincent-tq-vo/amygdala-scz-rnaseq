## ============================================================
## BLOOD SCORE (mean z-scored log2 HBB, HBA1, HBA2): correlations and group comparisons
## Manuscript: Methods 2.4
## Run in a fresh R session. Input locations are listed in README.md.
## ============================================================
## Blood-score correlations using the paper's defined blood score (mean z-scored log2 HBB, HBA1, HBA2)
suppressPackageStartupMessages({ library(DESeq2)
    library(tximport) })
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438","SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459","SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455","SRR5361458","SRR5361462","SRR5361465","SRR5361466")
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
dds <- estimateSizeFactors(dds)
norm <- counts(dds, normalized = TRUE)
hb <- nm$gene_id[nm$gene_name %in% c("HBB", "HBA1", "HBA2")]
hb <- hb[hb %in% rownames(norm)]
blood <- colMeans(t(scale(t(log2(norm[hb, ] + 1)))))
for (g in c("F9", "APOA1", "MYL7", "FOXH1", "CD160")) {
    x <- norm[nm$gene_id[nm$gene_name == g][1], ]
    ct <- suppressWarnings(cor.test(blood, x, method = "spearman"))
    cat(sprintf("%-6s vs blood score: Spearman rho = %.2f, p = %.2g\n", g, ct$estimate, ct$p.value))
}
