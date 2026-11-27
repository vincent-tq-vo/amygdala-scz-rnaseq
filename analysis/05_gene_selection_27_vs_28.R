## ============================================================
## 20-GENE SELECTION WITH 28 SAMPLES (SRR5361461 RESTORED) VS 27 SAMPLES
## Applies the selection rule from Methods 2.3 to both analyses:
##   strict genes (padj < 0.05, |shrunken log2FC| > 1)
##   -> consistency score = -log10(padj) / mean within-group CV of normalized counts
##   -> drop genes with no symbol, LINC*, and symbols ending in P or P + digits
##   -> top 10 up and top 10 down
## Step 1 checks the rule reproduces the 20 selected genes on 27 samples.
## Output: ~/Desktop/Paper_CSVs/outlier_check/   (~5 min)
## Run in a fresh R session.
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
selected20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT",
                "KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")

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

select20 <- function(ids) {
    grp <- factor(ifelse(ids %in% scz, "schizo", "control"), levels = c("control", "schizo"))
    st <- data.frame(row.names = ids, condition = grp)
    txi <- tximport(files[ids], type = "salmon", tx2gene = tx2gene)
    d <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
    d <- DESeq(d[rowMeans(counts(d)) > 5, ], quiet = TRUE)
    r <- as.data.frame(lfcShrink(d, coef = "condition_schizo_vs_control", type = "normal", quiet = TRUE))
    r$gene_id <- rownames(r)
    r$gene_name <- nm$gene_name[match(r$gene_id, nm$gene_id)]
    s <- r[!is.na(r$padj) & r$padj < 0.05 & abs(r$log2FoldChange) > 1, ]
    nc <- counts(d, normalized = TRUE)[s$gene_id, , drop = FALSE]
    cv <- function(m) apply(m, 1, sd) / rowMeans(m)
    s$mean_cv <- (cv(nc[, grp == "control"]) + cv(nc[, grp == "schizo"])) / 2
    s$score <- -log10(s$padj) / s$mean_cv
    keep <- !is.na(s$gene_name) & s$gene_name != "" & !grepl("^ENSG", s$gene_name) &
            !grepl("^LINC", s$gene_name) & !grepl("P[0-9]*$", s$gene_name)
    s <- s[keep, ]
    s <- s[order(-s$score), ]
    s <- s[!duplicated(s$gene_name), ]
    up <- head(s[s$log2FoldChange > 0, ], 10)
    dn <- head(s[s$log2FoldChange < 0, ], 10)
    list(up = up, down = dn, all = s)
}

cat("Step 1: 27 samples (expected to reproduce the 20 selected genes)...\n")
s27 <- select20(ids27)
cat("Step 2: 28 samples...\n")
s28 <- select20(ids28)

g27 <- c(s27$up$gene_name, s27$down$gene_name)
g28 <- c(s28$up$gene_name, s28$down$gene_name)
cat("\n=== Step 1: selection rule reproduces the 20 selected genes on 27 samples: ",
    setequal(g27, selected20), " (", length(intersect(g27, selected20)), " of 20 match)\n", sep = "")
if (!setequal(g27, selected20)) cat("  Missing:", setdiff(selected20, g27), "| Extra:", setdiff(g27, selected20), "\n")

cat("\n=== 28-SAMPLE SELECTION vs ORIGINAL 20 ===\n")
cat("Same genes:", length(intersect(g28, selected20)), "of 20\n")
cat("Dropped from the selected 20:", setdiff(selected20, g28), "\n")
cat("New in 28-sample top 20:", setdiff(g28, selected20), "\n")
cat("\nUp (28):  ", s28$up$gene_name, "\nDown (28):", s28$down$gene_name, "\n")

rank_in <- function(sel, genes) {          # rank of each selected gene within its direction at n = 28
    sapply(genes, function(g) { a <- sel$all
        a <- a[sign(a$log2FoldChange) == sign(a$log2FoldChange[a$gene_name == g][1]), ]
                                w <- which(a$gene_name == g)
        if (length(w)) w[1] else NA })
}
tab <- data.frame(gene = selected20, rank_27 = rank_in(s27, selected20), rank_28 = rank_in(s28, selected20))
write.csv(tab, file.path(out_dir, "selected20_rank_27_vs_28.csv"), row.names = FALSE)
write.csv(rbind(cbind(direction = "up", s28$up), cbind(direction = "down", s28$down)),
          file.path(out_dir, "top20_selected_28_samples.csv"), row.names = FALSE)
cat("\nRank of each selected gene within its direction (top 10 = selected):\n")
print(tab, row.names = FALSE)
