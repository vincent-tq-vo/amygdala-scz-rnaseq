## ============================================================
## CONSISTENCY + OVERLAP CHECK (run in a fresh R session)
## 1. Library strandedness: finds Salmon's lib_format_counts.json files if they were downloaded
## 2. Overlapping genes: FOXH1 vs KIFC2, CD160 vs PDZK1 / RNF115 across samples
## 3. Robust decreased genes (KCNAB1, HAPLN1, PCDHGC5, PCDHGB5): consistency of the decrease across donors
## Output: console + ~/Desktop/Sensitivity_analyses/consistency_*.csv
## ============================================================
suppressPackageStartupMessages({ library(DESeq2)
    library(tximport)
    library(jsonlite) })
out <- path.expand("~/Desktop/Sensitivity_analyses")
dir.create(out, showWarnings = FALSE)
say <- function(...) cat("\n", ..., "\n")

ids <- c("SRR5361428","SRR5361430","SRR5361431","SRR5361432","SRR5361437","SRR5361438",
  "SRR5361443","SRR5361444","SRR5361445","SRR5361447","SRR5361448","SRR5361449","SRR5361450",
  "SRR5361451","SRR5361452","SRR5361453","SRR5361455","SRR5361456","SRR5361458","SRR5361459",
  "SRR5361460","SRR5361462","SRR5361463","SRR5361465","SRR5361466","SRR5361467","SRR5361468")
scz <- c("SRR5361445","SRR5361447","SRR5361449","SRR5361451","SRR5361453","SRR5361455",
         "SRR5361458","SRR5361462","SRR5361465","SRR5361466")
base_path <- "~/Desktop/Salmon quant on collection 88: transcript quantification/"
fpath <- function(s) { a <- paste0(base_path, s, ".tabular")
    b <- paste0(base_path, s, ":.tabular")
    if (file.exists(a)) a else b }
txp <- c("~/Desktop/tx2gene.csv", "~/Desktop/CSVs/tx2gene.csv")
tx2gene <- read.csv(txp[file.exists(txp)][1])
nm <- unique(tx2gene[, c("gene_id", "gene_name")])
nm <- nm[!duplicated(nm$gene_id), ]

## ---------- 1. Library strandedness ----------
lf <- list.files(path.expand(c("~/Desktop", "~/Downloads", "~/Documents")), pattern = "lib_format_counts.*json$|lib_format",
                 recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
if (length(lf)) {
    for (f in head(lf, 5)) {
        j <- tryCatch(fromJSON(f), error = function(e) NULL)
        say("1. ", basename(f), ": expected format =", if (!is.null(j$expected_format)) j$expected_format else "?",
            "| compatible fragment ratio =", if (!is.null(j$compatible_fragment_ratio)) round(j$compatible_fragment_ratio, 3) else "?")
    }
    say("1. Library type key: IU / U = UNSTRANDED; ISR, ISF, SR, SF = STRANDED")
} else say("1. No lib_format_counts.json files found; strandedness was not checked (Salmon reports it as 'Detected library type' in each run log).")

## ---------- data ----------
txi <- tximport(setNames(sapply(ids, fpath), ids), type = "salmon", tx2gene = tx2gene)
st <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")))
dds <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
dds <- dds[rowMeans(counts(dds)) > 5, ]
dds <- estimateSizeFactors(dds)
norm <- counts(dds, normalized = TRUE)
is_scz <- st$condition == "schizo"
ex <- function(g) { i <- nm$gene_id[nm$gene_name == g][1]
    if (is.na(i) || !(i %in% rownames(norm))) return(NULL)
    norm[i, ] }

## ---------- 2. Overlapping genes ----------
pairs <- list(c("FOXH1", "KIFC2"), c("CD160", "PDZK1"), c("CD160", "RNF115"))
for (p in pairs) {
    a <- ex(p[1])
    b <- ex(p[2])
    if (is.null(b)) { say("2. ", p[2], "not among tested genes (too low); cannot correlate")
        next }
    say(sprintf("2. %s vs %s: Spearman rho all samples = %.2f | within SCZ = %.2f | within controls = %.2f | %s median SCZ %.1f vs control %.1f (Wilcoxon p %.3g)",
        p[1], p[2], cor(a, b, method = "spearman"), cor(a[is_scz], b[is_scz], method = "spearman"),
        cor(a[!is_scz], b[!is_scz], method = "spearman"), p[2], median(b[is_scz]), median(b[!is_scz]),
        wilcox.test(b[is_scz], b[!is_scz])$p.value))
}

## ---------- 3. Donor consistency of the robust decreased genes ----------
robust_down <- c("KCNAB1", "HAPLN1", "PCDHGC5", "PCDHGB5")
cons <- do.call(rbind, lapply(robust_down, function(g) { x <- ex(g)
    s <- x[is_scz]
    c0 <- x[!is_scz]
    data.frame(gene = g, scz_median = round(median(s), 1), ctrl_median = round(median(c0), 1),
        scz_below_lowest_control = sum(s < min(c0)), scz_below_control_median = sum(s < median(c0)),
        scz_within_control_range = sum(s >= min(c0) & s <= max(c0)),
        lowest2_scz_share_of_deficit_pct = round(100 * sum(head(sort(median(c0) - s, decreasing = TRUE), 2)) / sum(pmax(median(c0) - s, 0))),
        wilcoxon_p = signif(wilcox.test(s, c0)$p.value, 3)) }))
write.csv(cons, file.path(out, "consistency_robust_decreased_genes.csv"), row.names = FALSE)
say("3. Robust decreased genes (10 SCZ donors). 'below control median' = how many SCZ donors are lower than the typical control;",
    "'lowest2 share of deficit' = % of the total SCZ shortfall carried by the 2 lowest donors (20% if even):")
print(cons, row.names = FALSE)
say("DONE.")
