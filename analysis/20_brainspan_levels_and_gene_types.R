## ============================================================
## BRAINSPAN EXPRESSION LEVELS, GENCODE GENE TYPES OF THE 20 GENES, AND FOXH1/KIFC2 OVERLAP
## Manuscript: Methods 2.7, Section 3.6
## Run in a fresh R session. Input locations are listed in README.md.
## ============================================================
## Checks whether FOXH1's developmental trends rest on near-zero expression, and whether all 20 genes are protein-coding in GENCODE
suppressPackageStartupMessages(library(data.table))
## locate the BrainSpan genes matrix anywhere on the Desktop
hit <- list.files("~/Desktop", pattern = "^columns_metadata\\.csv$", recursive = TRUE, full.names = TRUE)
stopifnot(length(hit) >= 1)
d <- dirname(hit[1])
cat("BrainSpan folder:", d, "\n")
expr <- as.matrix(fread(file.path(d, "expression_matrix.csv"), header = FALSE)[, -1])
rows <- fread(file.path(d, "rows_metadata.csv"))
cols <- fread(file.path(d, "columns_metadata.csv"))
post <- !grepl("pcw", cols$age)
regions <- c(amygdala = "amygdal", hippocampus = "hippocamp", striatum = "striatum", thalamus = "thalamus", cerebellum = "cerebell")
for (g in c("FOXH1", "CD160", "NNMT", "KCNAB1", "POLD1")) {
    x <- expr[which(rows$gene_symbol == g)[1], ]
    amy <- grepl(regions["amygdala"], cols$structure_name, ignore.case = TRUE)
    cat(sprintf("%-6s amygdala RPKM: prenatal median %.2f | postnatal median %.2f (max %.1f) | %% of amygdala samples with RPKM < 1: %.0f%% | all-sample median %.2f\n",
    g, median(x[amy & !post]), median(x[amy & post]), max(x[amy & post]), 100 * mean(x[amy] < 1), median(x)))
}
## GENCODE gene_type for the 20 genes (primary chromosomes)
top20 <- c("F9","PDLIM1","POLD1","APOA1","FLNA","PLEKHA4","FOXH1","CD160","MYL7","NNMT","KCNAB1","HAPLN1","PCDHGC5","SPRN","APBA1","TUBB2A","PCDHGB5","PAPPA2","PCDHGA1","GPR75")
gtf <- fread(cmd = paste("gzip -dc", shQuote(path.expand("~/Desktop/gencode.v50.chr_patch_hapl_scaff.annotation.gtf.gz")), "| awk -F'\\t' '$3==\"gene\"' | cut -f1,9"),
sep = "\t", header = FALSE, col.names = c("chr", "attr"))
gtf[, gene_name := sub('.*gene_name "([^"]+)".*', "\\1", attr)][, gene_type := sub('.*gene_type "([^"]+)".*', "\\1", attr)]
g20 <- unique(gtf[gene_name %in% top20 & grepl("^chr[0-9XYM]+$", chr), .(gene_name, gene_type)])
cat("GENCODE gene_type:", paste(names(table(g20$gene_type)), table(g20$gene_type), sep = "=", collapse = ", "),
"| genes found:", length(unique(g20$gene_name)), "of 20 | not protein_coding:", paste(g20$gene_name[g20$gene_type != "protein_coding"], collapse = ", "), "\n")
## BrainSpan expression level for all 19 genes (one rule for all) + FOXH1/KIFC2 overlap test
suppressPackageStartupMessages(library(data.table))
hit <- list.files("~/Desktop", pattern = "^columns_metadata\\.csv$", recursive = TRUE, full.names = TRUE)
d <- dirname(hit[1])
expr <- as.matrix(fread(file.path(d, "expression_matrix.csv"), header = FALSE)[, -1])
rows <- fread(file.path(d, "rows_metadata.csv"))
cols <- fread(file.path(d, "columns_metadata.csv"))
amy <- grepl("amygdal", cols$structure_name, ignore.case = TRUE)
post <- !grepl("pcw", cols$age)
g19 <- c("KCNAB1","SPRN","GPR75","HAPLN1","PCDHGC5","PCDHGA1","PAPPA2","TUBB2A","FLNA","PDLIM1","CD160","F9","MYL7","APOA1","NNMT","FOXH1","PLEKHA4","POLD1","PCDHGB5")
for (g in g19) {
    i <- which(rows$gene_symbol == g)
    if (length(i) == 0) { cat(g, "| not in BrainSpan\n")
        next }
    x <- expr[i[1], ]
    cat(sprintf("%-7s | all-sample median %.2f | amygdala median %.2f | %% all samples < 1 RPKM: %3.0f%% | %% amygdala < 1 RPKM: %3.0f%% | rows: %d\n",
    g, median(x), median(x[amy]), 100 * mean(x < 1), 100 * mean(x[amy] < 1), length(i)))
}
f <- expr[which(rows$gene_symbol == "FOXH1")[1], ]
k <- expr[which(rows$gene_symbol == "KIFC2")[1], ]
cat(sprintf("FOXH1 vs KIFC2 in BrainSpan: Spearman rho all samples %.2f | amygdala %.2f | KIFC2 amygdala median %.2f RPKM\n",
cor(f, k, method = "spearman"), cor(f[amy], k[amy], method = "spearman"), median(k[amy])))
