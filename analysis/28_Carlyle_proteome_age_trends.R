## ============================================================
## PROTEIN ABUNDANCE OF THE SELECTED GENES IN POSTNATAL AMYGDALA (CARLYLE ET AL., 2017)
## Label-free quantitative proteome of BrainSpan tissue (Carlyle et al., 2017,
## doi: 10.1038/s41593-017-0011-2): Supplementary Table 6a (protein level, 77 samples) and
## Supplementary Table 1 (sample metadata, for donor ages).
##   Detection floor: within each protein, a value equal to the row minimum in 5 or more of the
##     77 samples. A protein with any amygdala value at the floor is not quantified.
##   For each quantified protein: Spearman correlation of amygdala abundance (12 samples) with
##     log10(post-conception days); Benjamini-Hochberg adjustment across proteins.
## Manuscript: Methods 2.7, Section 3.6
## Input (Desktop or Downloads): 41593_2017_11_MOESM8_ESM.xlsx (Table 6a) and the file holding
##        Supplementary Table 1 (41593_2017_11_MOESM3_ESM.*; the name is searched for below)
## Output: ~/Desktop/Sensitivity_analyses/Carlyle_proteome_age_trends.csv
## Run in a fresh R session.
## ============================================================
suppressPackageStartupMessages(library(readxl))
find_file <- function(pattern) {
    hit <- c(list.files("~/Desktop", pattern = pattern, recursive = TRUE, full.names = TRUE),
             list.files("~/Downloads", pattern = pattern, recursive = TRUE, full.names = TRUE))
    hit[!grepl("^~\\$", basename(hit))]
}
read_any <- function(f) {
    if (grepl("\\.xlsx?$", f)) as.data.frame(suppressMessages(read_excel(f, sheet = 1)))
    else read.delim(f, check.names = FALSE)
}
out_dir <- path.expand("~/Desktop/Sensitivity_analyses")
dir.create(out_dir, showWarnings = FALSE)

genes19 <- c("KCNAB1", "SPRN", "GPR75", "HAPLN1", "PCDHGC5", "PCDHGB5", "PCDHGA1", "PAPPA2", "TUBB2A",
             "FLNA", "PDLIM1", "CD160", "F9", "MYL7", "APOA1", "NNMT", "FOXH1", "PLEKHA4", "POLD1")

## ---------- Protein table (Supplementary Table 6a) ----------
table_s6_file <- find_file("^41593_2017_11_MOESM8_ESM\\.xlsx$")
if (length(table_s6_file) == 0) stop("41593_2017_11_MOESM8_ESM.xlsx (Carlyle Supplementary Table 6) not found")
prot <- as.data.frame(suppressMessages(read_excel(table_s6_file[1], sheet = "Table_S6a_ProteinLevel_genesDet")))
samples <- setdiff(names(prot), c("GeneSymbol", "EnsemblID"))
amy <- grep("_AMY$", samples, value = TRUE)
cat("proteins:", nrow(prot), "(reported: 5039) | samples:", length(samples),
    "(reported: 77) | amygdala samples:", length(amy), "(reported: 12)\n")

x <- prot[prot$GeneSymbol %in% genes19, ]
v <- as.matrix(x[, samples])
floor_val <- apply(v, 1, function(r) { m <- min(r)
    if (sum(abs(r - m) < 1e-9) >= 5) m else NA })
amy_at_floor <- sapply(seq_len(nrow(x)), function(i)
    if (is.na(floor_val[i])) 0L else sum(abs(v[i, amy] - floor_val[i]) < 1e-9))
status <- data.frame(Gene = x$GeneSymbol, amygdala_samples_at_floor = amy_at_floor,
                     quantified = amy_at_floor == 0)
absent <- setdiff(genes19, x$GeneSymbol)
cat("in the proteome:", nrow(x), "of 19 | absent:", length(absent), "(reported: 13)\n")
cat("at the detection floor:", paste(status$Gene[!status$quantified], collapse = ", "),
    "(reported: KCNAB1, PDLIM1)\n")

## ---------- Donor ages (Supplementary Table 1) ----------
## Supplementary Table 1 is looked for among the study's supplementary files (MOESM numbers
## other than 6 and 8): the first one with an HSB sample-ID column and an age column is used.
cands <- find_file("^41593_2017_11_MOESM[0-9]+_ESM\\.(xlsx|xls|txt|csv|tsv)$")
cands <- cands[!grepl("MOESM(6|8)_ESM", cands)]
meta <- NULL
for (f in cands) {
    m <- tryCatch(read_any(f), error = function(e) NULL)
    if (is.null(m)) next
    ic <- names(m)[sapply(m, function(c) any(grepl("HSB[0-9]+", as.character(c))))][1]
    ac <- grep("age", names(m), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(ic) && !is.na(ac)) { meta <- m
        id_col <- ic
        age_col <- ac
        cat("ages from:", f, "\n")
        break }
}
if (is.null(meta))
    stop("Carlyle Supplementary Table 1 (sample metadata with HSB IDs and age) was not found among: ",
         if (length(cands)) paste(basename(cands), collapse = ", ") else "no MOESM files on the Desktop or in Downloads")
age_to_pcd <- function(a) {
    a <- tolower(trimws(as.character(a)))
    num <- as.numeric(gsub("[^0-9.]", "", a))
    ifelse(grepl("pcw|wk|week", a), num * 7,
    ifelse(grepl("m", a) & !grepl("y", a), 280 + num * 30.44,
    ifelse(grepl("d", a) & !grepl("y", a), 280 + num,
           280 + num * 365.25)))                         # plain numbers and "Y"/"yrs" = years
}
meta$donor <- sub(".*(HSB[0-9]+).*", "\\1", as.character(meta[[id_col]]))
meta$pcd <- age_to_pcd(meta[[age_col]])
donor_pcd <- tapply(meta$pcd, meta$donor, function(p) unique(p)[1])
amy_donor <- sub("_AMY$", "", amy)
pcd <- donor_pcd[amy_donor]
if (any(is.na(pcd))) stop("No age found for: ", paste(amy_donor[is.na(pcd)], collapse = ", "))
cat("amygdala donor ages (years after birth):", paste(round((pcd - 280) / 365.25, 1), collapse = ", "),
    "| range", round(min(pcd - 280) / 365.25, 1), "to", round(max(pcd - 280) / 365.25, 1), "(reported: 0.3 to 40)\n")

## ---------- Spearman correlation with age, quantified proteins only ----------
q <- x[status$quantified, ]
res <- do.call(rbind, lapply(seq_len(nrow(q)), function(i) {
    ct <- suppressWarnings(cor.test(as.numeric(q[i, amy]), log10(pcd), method = "spearman"))
    data.frame(Gene = q$GeneSymbol[i], n_samples = length(amy),
               Spearman_rho = unname(ct$estimate), P_value = ct$p.value)
}))
res$P_adj_BH <- p.adjust(res$P_value, method = "BH")
res <- res[order(res$P_value), ]
out <- rbind(
    transform(res, Status = "quantified"),
    data.frame(Gene = status$Gene[!status$quantified], n_samples = length(amy), Spearman_rho = NA,
               P_value = NA, P_adj_BH = NA, Status = "at detection floor in amygdala"),
    data.frame(Gene = absent, n_samples = NA, Spearman_rho = NA, P_value = NA, P_adj_BH = NA,
               Status = "absent from proteome"))
write.csv(out, file.path(out_dir, "Carlyle_proteome_age_trends.csv"), row.names = FALSE)
print(transform(res, Spearman_rho = round(Spearman_rho, 2), P_value = signif(P_value, 2),
                P_adj_BH = signif(P_adj_BH, 2)), row.names = FALSE)
cat("Reported: HAPLN1 rho -0.78 (padj 0.012), TUBB2A rho -0.66 (padj 0.037), FLNA and APOA1 padj >= 0.38\n")
