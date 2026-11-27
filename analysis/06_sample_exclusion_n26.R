## ============================================================
## SAMPLE-EXCLUSION ANALYSIS (n = 26): exclude both QC-flagged samples (SRR5361461, SRR5361465)
##  1. Genes picked by the 20-gene selection rule at n = 26
##  2. Direction, fold change and significance of the 20 selected genes at n = 26
##  3. Genome-wide counts of differentially expressed genes
## Step 0 confirms the rule reproduces the 20 selected genes on 27 samples.
## Output: ~/Desktop/Paper_CSVs/outlier_check/   (~5 min). Run in a fresh R session.
## ============================================================
suppressPackageStartupMessages({ library(DESeq2)
    library(tximport) })
out_dir <- path.expand("~/Desktop/Paper_CSVs/outlier_check")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ids28 <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438",
           "SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449",
           "SRR5361450","SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456",
           "SRR5361458","SRR5361459","SRR5361460","SRR5361461","SRR5361462","SRR5361463",
           "SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455",
         "SRR5361458","SRR5361461","SRR5361462","SRR5361465","SRR5361466")
ids27 <- setdiff(ids28, "SRR5361461")
ids26 <- setdiff(ids28, c("SRR5361461", "SRR5361465"))
selected20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT",
                "KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")

base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
bp <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
                    if (file.exists(a)) a else if (file.exists(b)) b else NA }
files <- setNames(sapply(ids28, bp), ids28)
stopifnot(!any(is.na(files)))
tx_path <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(tx_path[file.exists(tx_path)][1])
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]

analyse <- function(ids) {
    grp <- factor(ifelse(ids %in% scz, "schizo", "control"), levels = c("control", "schizo"))
    txi <- tximport(files[ids], type = "salmon", tx2gene = tx2gene)
    d <- DESeqDataSetFromTximport(txi, colData = data.frame(row.names = ids, condition = grp), design = ~ condition)
    d <- DESeq(d[rowMeans(counts(d)) > 5, ], quiet = TRUE)
    r <- as.data.frame(lfcShrink(d, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE))
    r$gene_id <- rownames(r)
    r$gene_name <- nm$gene_name[match(r$gene_id, nm$gene_id)]
    s <- r[!is.na(r$padj) & r$padj < 0.05 & abs(r$log2FoldChange) > 1, ]
    nc <- counts(d, normalized = TRUE)[s$gene_id, , drop = FALSE]
    cv <- function(m) apply(m, 1, sd) / rowMeans(m)
    s$score <- -log10(s$padj) / ((cv(nc[, grp == "control"]) + cv(nc[, grp == "schizo"])) / 2)
    keep <- !is.na(s$gene_name) & s$gene_name != "" & !grepl("^ENSG", s$gene_name) &
            !grepl("^LINC", s$gene_name) & !grepl("P[0-9]*$", s$gene_name)
    s <- s[keep, ]
    s <- s[order(-s$score), ]
    s <- s[!duplicated(s$gene_name), ]
    list(res = r, strict = s,
         top = c(head(s$gene_name[s$log2FoldChange > 0], 10), head(s$gene_name[s$log2FoldChange < 0], 10)))
}
cat("Step 0: 27 samples...\n")
a27 <- analyse(ids27)
cat("Step 1: 26 samples...\n")
a26 <- analyse(ids26)

cat("\n=== STEP 0: rule reproduces the selected 20 on 27 samples?", setequal(a27$top, selected20), "\n")

cat("\n=== 1. SELECTION AT n = 26 ===\n")
cat("Same genes:", length(intersect(a26$top, selected20)), "of 20\n")
cat("Dropped:", setdiff(selected20, a26$top), "\n")
cat("New:", setdiff(a26$top, selected20), "\n")
rank_in <- function(a, g) { d <- sign(a$res$log2FoldChange[match(g, a$res$gene_name)])
    s <- a$strict[sign(a$strict$log2FoldChange) == d, ]
    w <- which(s$gene_name == g)
    if (length(w)) w[1] else NA }
ranks <- data.frame(gene = selected20,
                    rank_27 = sapply(selected20, rank_in, a = a27),
                    rank_26 = sapply(selected20, rank_in, a = a26))
print(ranks, row.names = FALSE)

cat("\n=== 2. ORIGINAL 20 AT n = 26 ===\n")
pick <- function(r, g) { x <- r[r$gene_name == g, ]
    x[which.min(x$padj), ] }
rob <- do.call(rbind, lapply(selected20, function(g) {
    o <- pick(a27$res, g)
    n <- pick(a26$res, g)
    data.frame(gene = g, LFC_27 = round(o$log2FoldChange, 2), LFC_26 = round(n$log2FoldChange, 2),
               padj_26 = signif(n$padj, 3), ratio = n$log2FoldChange / o$log2FoldChange)
}))
rob$status <- ifelse(rob$ratio >= 0.5 & rob$padj_26 < 0.05, "robust",
                     ifelse(rob$ratio >= 0.5, "direction held (weaker p)", "attenuated"))
rob$ratio <- round(rob$ratio, 2)   # rounded for display after the 50% rule is applied
print(rob, row.names = FALSE)
cat("Robust:", sum(rob$status == "robust"), "| direction held:", sum(rob$status != "attenuated"), "of 20\n")

cat("\n=== 3. GENOME-WIDE ===\n")
both <- merge(a27$res[, c("gene_id", "log2FoldChange")], a26$res[, c("gene_id", "log2FoldChange")], by = "gene_id")
cat("padj < 0.05:", sum(a27$res$padj < 0.05, na.rm = TRUE), "(27) vs", sum(a26$res$padj < 0.05, na.rm = TRUE), "(26)\n")
cat("Strict:", nrow(a27$strict), "(27, after symbol filters) vs", nrow(a26$strict), "(26)\n")
cat("Fold-change correlation:", round(cor(both[, 2], both[, 3]), 3), "\n")

write.csv(ranks, file.path(out_dir, "selection_ranks_27_vs_26.csv"), row.names = FALSE)
write.csv(rob,   file.path(out_dir, "selected20_at_n26.csv"), row.names = FALSE)
