## ============================================================
## DONOR CHECK for FOXH1 and CD160 (run in a fresh R session)
## 1. Schizophrenia donors with high expression, and their number
## 2. Association of high expression with blood score, drug-related death, age, pH, PMI and sequencing depth
## 3. Overlap between FOXH1-high and CD160-high donors
## 4. Neighboring genes that overlap FOXH1 or CD160 (possible read misassignment; needs internet)
## Output: console + ~/Desktop/Sensitivity_analyses/donor_check_*.csv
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
cov <- read.csv(path.expand("~/Desktop/CSVs/covariates_n27.csv"), stringsAsFactors = FALSE)
cov$SRR <- trimws(cov$SRR)
cv <- cov[match(ids, cov$SRR), ]

txi <- tximport(setNames(sapply(ids, fpath), ids), type = "salmon", tx2gene = tx2gene)
st <- data.frame(row.names = ids, condition = factor(ifelse(ids %in% scz, "schizo", "control"), c("control", "schizo")))
dds <- DESeqDataSetFromTximport(txi, colData = st, design = ~ condition)
dds <- dds[rowMeans(counts(dds)) > 5, ]
dds <- estimateSizeFactors(dds)
norm <- counts(dds, normalized = TRUE)
gid <- function(g) nm$gene_id[nm$gene_name == g][1]
hb <- nm$gene_id[nm$gene_name %in% c("HBB", "HBA1", "HBA2")]
hb <- hb[hb %in% rownames(norm)]
blood <- colMeans(t(scale(t(log2(norm[hb, ] + 1)))))
drug <- grepl("adverse|poison|overdose|toxicity|intoxication", cv$Cause, ignore.case = TRUE)
depth <- colSums(counts(dds)) / 1e6
is_scz <- st$condition == "schizo"

info <- data.frame(sample = ids, group = st$condition, FOXH1 = round(norm[gid("FOXH1"), ], 1), CD160 = round(norm[gid("CD160"), ], 1),
                   blood_score = round(blood, 2), drug_death = drug, age = cv$Age, pH = cv$pH, PMI = cv$PMI,
                   cause = cv$Cause, million_reads = round(depth, 1))
for (g in c("FOXH1", "CD160")) {
    thr <- max(info[[g]][!is_scz])
    info[[paste0(g, "_high")]] <- is_scz & info[[g]] > thr
    s <- info[is_scz, ]
    hi <- s[[paste0(g, "_high")]]
    say(g, ": control maximum =", thr, "| SCZ donors above every control:", sum(hi), "of", nrow(s),
        "| SCZ donors at zero:", sum(s[[g]] == 0))
    if (sum(hi) > 0 && sum(!hi) > 0) {
        say(g, " high vs other SCZ donors (Wilcoxon / Fisher):",
            "| blood score p =", signif(wilcox.test(s$blood_score[hi], s$blood_score[!hi])$p.value, 3),
            "| age p =", signif(wilcox.test(s$age[hi], s$age[!hi])$p.value, 3),
            "| pH p =", signif(wilcox.test(s$pH[hi], s$pH[!hi])$p.value, 3),
            "| PMI p =", signif(wilcox.test(s$PMI[hi], s$PMI[!hi])$p.value, 3),
            "| reads p =", signif(wilcox.test(s$million_reads[hi], s$million_reads[!hi])$p.value, 3),
            "| drug-related deaths: high", sum(s$drug_death[hi]), "/", sum(hi), "vs other", sum(s$drug_death[!hi]), "/", sum(!hi),
            "(Fisher p =", signif(fisher.test(table(hi, s$drug_death))$p.value, 3), ")")
    }
    say(g, " vs blood score across all 27 samples: Spearman rho =",
        round(cor(info[[g]], info$blood_score, method = "spearman"), 2), "| within SCZ only: rho =",
        round(cor(s[[g]], s$blood_score, method = "spearman"), 2))
}
s <- info[is_scz, ]
say("FOXH1 vs CD160 within SCZ: Spearman rho =", round(cor(s$FOXH1, s$CD160, method = "spearman"), 2),
    "| donors high for both:", sum(s$FOXH1_high & s$CD160_high))
say("Schizophrenia donors, sorted by FOXH1:")
print(s[order(-s$FOXH1), c("sample", "FOXH1", "FOXH1_high", "CD160", "CD160_high", "blood_score", "drug_death", "cause", "million_reads")], row.names = FALSE)
write.csv(info, file.path(out, "donor_check_per_sample.csv"), row.names = FALSE)

## 4. Overlapping genes (Ensembl REST API)
for (g in c("FOXH1", "CD160")) {
    id <- sub("\\..*", "", gid(g))
    say(g, "(", id, ") transcripts in tx2gene:", sum(tx2gene$gene_name == g))
    ov <- tryCatch(fromJSON(paste0("https://rest.ensembl.org/overlap/id/", id, "?feature=gene;content-type=application/json")),
                   error = function(e) NULL)
    if (is.null(ov)) { say(g, ": could not reach Ensembl (no internet?) - check manually in a genome browser")
        next }
    ov <- ov[ov$id != id, intersect(c("external_name", "id", "biotype", "strand", "start", "end"), names(ov)), drop = FALSE]
    if (!nrow(ov)) say(g, ": no other genes overlap its genomic region") else { say(g, ": genes overlapping its region:")
        print(ov, row.names = FALSE) }
}
say("DONE.")
