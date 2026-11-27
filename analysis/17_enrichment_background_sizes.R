## ============================================================
## ENRICHMENT BACKGROUND: tested genes with Entrez identifiers, GO annotation and KEGG pathway membership
## Manuscript: Methods 2.5
## Run in a fresh R session. Input locations are listed in README.md.
## ============================================================
## KEGG background size: tested genes with Entrez IDs that are in at least one human KEGG pathway
suppressPackageStartupMessages({ library(DESeq2)
    library(tximport)
    library(clusterProfiler)
    library(org.Hs.eg.db) })
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438","SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459","SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455","SRR5361458","SRR5361462","SRR5361465","SRR5361466")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
txi <- tximport(setNames(sapply(ids, fpath), ids), type = "salmon", tx2gene = tx2gene)
st <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")))
dds <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
dds <- dds[rowMeans(counts(dds)) > 5, ]
cat("tested genes:", nrow(dds), "(reported: 27943)\n")
map <- suppressMessages(suppressWarnings(bitr(unique(sub("\\..*", "", rownames(dds))), "ENSEMBL", "ENTREZID", org.Hs.eg.db)))
uni <- unique(map$ENTREZID)
kegg_genes <- unique(download_KEGG("hsa")$KEGGPATHID2EXTID$to)
cat("tested genes with Entrez IDs:", length(uni), "| of these, in at least one KEGG pathway:", length(intersect(uni, kegg_genes)), "\n")
