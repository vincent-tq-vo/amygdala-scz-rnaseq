## ============================================================
## SMOKING-ADJUSTED MODEL, scored with the prespecified robustness rule
## Manuscript: Methods 2.4, Table 3 (smoking column)
## Run in a fresh R session. Input locations are listed in README.md.
## ============================================================
## Smoking-adjusted model, scored with the same prespecified rule as the six other models
suppressPackageStartupMessages({ library(DESeq2)
    library(tximport) })
ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438","SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459","SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455","SRR5361458","SRR5361462","SRR5361465","SRR5361466")
## smokers: Smoker column of Chang et al. (2017), Supplementary Table S1 (7 schizophrenia, 5 control donors)
smokers <- c("SRR5361445","SRR5361447","SRR5361451","SRR5361453","SRR5361458","SRR5361462","SRR5361466",
"SRR5361430","SRR5361437","SRR5361444","SRR5361452","SRR5361460")
top20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT","KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]
txi <- tximport(setNames(sapply(ids, fpath), ids), type = "salmon", tx2gene = tx2gene)
st <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")),
smoker = factor(ifelse(ids %in% smokers, "yes", "no"), c("no", "yes")))
cat("smokers: SCZ", sum(st$smoker == "yes" & st$condition == "schizo"), "/ 10 | control", sum(st$smoker == "yes" & st$condition == "control"), "/ 17 (reported: 7 and 5)\n")
gid <- nm$gene_id[match(top20, nm$gene_name)]
fit <- function(design) { d <- DESeqDataSetFromTximport(txi, colData = st, design = design)
    d <- d[rowMeans(counts(d)) > 5, ]
    d <- DESeq(d, quiet = TRUE)
    as.data.frame(results(d, name = "condition_schizo_vs_control"))[gid, ] }
p <- fit(~ condition)
s <- fit(~ smoker + condition)
out <- data.frame(gene = top20, primary_LFC = round(p$log2FoldChange, 2), smoking_LFC = round(s$log2FoldChange, 2),
pct_of_primary = round(100 * s$log2FoldChange / p$log2FoldChange), padj = signif(s$padj, 2))
## criteria applied to the unrounded fold-change ratio
out$met <- !is.na(s$padj) & s$padj < 0.05 & s$log2FoldChange / p$log2FoldChange >= 0.5
print(out, row.names = FALSE)
cat("\nsmoking model, criteria met:", sum(out$met), "/ 20 | same direction:", sum(sign(out$smoking_LFC) == sign(out$primary_LFC)), "/ 20 | % of primary range:",
paste(range(out$pct_of_primary), collapse = "-"), "\n")
dir.create(path.expand("~/Desktop/Sensitivity_analyses"), showWarnings = FALSE)
write.csv(out, path.expand("~/Desktop/Sensitivity_analyses/smoking_model.csv"), row.names = FALSE)
