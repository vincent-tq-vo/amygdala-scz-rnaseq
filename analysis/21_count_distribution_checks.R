## ============================================================
## COUNT-DISTRIBUTION CHECKS for the five low-detection increased genes (FOXH1, F9, CD160, MYL7, APOA1)
## Manuscript: Methods 2.4, Supplementary Table S3
## Run in a fresh R session. Input locations are listed in README.md.
## ============================================================
## Count-distribution checks for the five low-detection increased genes (Supplementary Table S3)
suppressPackageStartupMessages({ library(DESeq2)
    library(tximport) })
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438","SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459","SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455","SRR5361458","SRR5361462","SRR5361465","SRR5361466")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
files <- setNames(sapply(ids, fpath), ids)
cat("Salmon files found:", sum(file.exists(files)), "of 27\n")
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
txi <- suppressMessages(tximport(files, type = "salmon", tx2gene = tx2gene))
st <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")))
dds0 <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
dds0 <- dds0[rowMeans(counts(dds0)) > 5, ]
cat("Running DESeq2 twice (about 3 minutes)...\n")
dds  <- DESeq(dds0, quiet = TRUE)
ddsN <- DESeq(dds0, quiet = TRUE, minReplicatesForReplace = Inf)
r  <- results(dds,  name = "condition_schizo_vs_control")
rN <- results(ddsN, name = "condition_schizo_vs_control")
cat("DE genes (padj<0.05):", sum(r$padj < 0.05, na.rm = TRUE), "(reported: 2790)\n")
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]
cooks <- assays(ddsN)[["cooks"]]
raw <- counts(dds0)
rep <- if ("replaceCounts" %in% assayNames(dds)) assays(dds)[["replaceCounts"]] else raw
for (g in c("FOXH1", "F9", "CD160", "MYL7", "APOA1")) {
    i <- which(rownames(dds0) %in% nm$gene_id[nm$gene_name == g])[1]
    if (is.na(i)) { cat(g, "not found\n")
        next }
    cat(sprintf("%-6s zero-count samples: %d (ctrl %d, scz %d) | max Cook's: %.2f | padj with replacement %.2g | without %.2g | replaced counts: %d\n",
    g, sum(raw[i, ] == 0), sum(raw[i, st$condition == "control"] == 0), sum(raw[i, st$condition == "schizo"] == 0),
    max(cooks[i, ]), r$padj[i], rN$padj[i], sum(round(rep[i, ]) != round(raw[i, ]))))
}
cat("F-distribution Cook's cutoff for this design (99th percentile):", round(qf(0.99, 2, 27 - 2), 2), "\n")
