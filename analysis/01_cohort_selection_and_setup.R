## ====================================================================
## COHORT SELECTION AND SETUP FILES (run before the other scripts)
##
##   Part 1  Selecting the analysis cohort from the 46 samples
##   Part 2  Building tx2gene.csv from the GENCODE v50 GTF
##   Part 3  Building covariates_n27.csv (pH, PMI, age, cause of death, smoking) for the
##           covariate sensitivity analyses
##
## Upstream of this (not in R): SRA download and Salmon quantification were run
## on the Galaxy server (usegalaxy.org); tool versions and settings are in Methods 2.2.
##
## Runs top to bottom; Part 2 is skipped automatically if the GTF file is absent.
## Expected output: the 28 analysed sample IDs (check prints TRUE), the 27-sample
## cohort (17 control, 10 schizophrenia) and covariates_n27.csv.
## ====================================================================

## --------------------------------------------------------------------
## Part 1. Cohort selection (46 -> 28 -> 27)
##
## Inputs
##   (a) Chang et al. 2017 Table S1 (Excel file from the journal; downloaded below if
##       missing). Its first row is a title row, so it is skipped.
##       Columns used: Brain ID, Age of Death, Sex, group, CauseOfDeath.
##   (b) SRR -> Brain ID map (embedded; from the NCBI SRA Run Selector, PRJNA379666)
## --------------------------------------------------------------------
table_s1_path <- path.expand("~/Desktop/CSVs/Chang2017_TableS1.xlsx")
if (!file.exists(table_s1_path)) download.file(
  "https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Ftp.2017.154/MediaObjects/41398_2017_BFtp2017154_MOESM180_ESM.xlsx",
  table_s1_path, mode = "wb")

srr_map <- data.frame(
  srr = paste0("SRR5361", 428:473),
  brain_id = c(10684, 10683, 10677, 10676, 10675, 10673, 10660, 10659, 10658, 10657,
               10656, 10655, 10654, 10496, 10494, 10492, 10491, 10488, 10487, 10486,
               10485, 10484, 10481, 10479, 10478, 10477, 10476, 10475, 10474, 10473,
               10472, 10471, 10468, 10467, 10466, 10465, 10464, 10462, 10460, 10459,
               10458, 10457, 10456, 10455, 10450, 10449)
)
stopifnot(nrow(srr_map) == 46, !any(duplicated(srr_map$brain_id)))

s1 <- as.data.frame(readxl::read_excel(table_s1_path, skip = 1))
s1[["Brain ID"]] <- as.numeric(s1[["Brain ID"]])
s1 <- s1[!is.na(s1[["Brain ID"]]), ]
s1$cause <- trimws(s1$CauseOfDeath)

meta <- merge(srr_map, s1, by.x = "brain_id", by.y = "Brain ID")
stopifnot(nrow(meta) == 46)
meta$age <- as.numeric(meta[["Age of Death"]])

## Step 1: stated inclusion rule
##   male, age 32-56 years, and no blunt-trauma cause of death
##   (flagged by the word "blunt" in the recorded cause of death)
meta$is_male       <- meta$Sex == "M"
meta$age_ok        <- meta$age >= 32 & meta$age <= 56
meta$blunt_trauma  <- grepl("blunt", meta$cause, ignore.case = TRUE)
step1 <- meta[meta$is_male & meta$age_ok & !meta$blunt_trauma, ]
cat("Samples meeting the stated rule:", nrow(step1), "(reported: 30)\n")

## Step 2: explicit exclusions applied on top of the rule (Brain ID, reason)
explicit_exclusions <- data.frame(
  brain_id = c(10457, 10450),
  reason   = c("drowning: additional confounding factors",
               ""),
  stringsAsFactors = FALSE
)
step2 <- step1[!(step1$brain_id %in% explicit_exclusions$brain_id), ]
cat("After explicit exclusions:", nrow(step2), "\n")

## Step 3: sample removed as an outlier after QC (robust z-score of mean sample distance; script 03)
outlier_srr <- "SRR5361461"
cohort_28 <- step2$srr
cohort_27 <- setdiff(cohort_28, outlier_srr)

## Check against the 28 sample IDs used in the analysis scripts
ids_28 <- c(
  "SRR5361428", "SRR5361430", "SRR5361431", "SRR5361432", "SRR5361437",
  "SRR5361438", "SRR5361443", "SRR5361444", "SRR5361445", "SRR5361447",
  "SRR5361448", "SRR5361449", "SRR5361450", "SRR5361451", "SRR5361452",
  "SRR5361453", "SRR5361455", "SRR5361456", "SRR5361458", "SRR5361459",
  "SRR5361460", "SRR5361461", "SRR5361462", "SRR5361463", "SRR5361465",
  "SRR5361466", "SRR5361467", "SRR5361468"
)
cat("Reproduces the 28 hard-coded sample IDs:", setequal(cohort_28, ids_28), "\n")
cat("Final cohort:", length(cohort_27), "samples;",
    sum(step2$group[step2$srr %in% cohort_27] == "Control"), "control,",
    sum(step2$group[step2$srr %in% cohort_27] == "Schizo"), "schizophrenia\n")

## Selection flow, one row per sample (suitable as a supplementary table)
meta$outcome <- ifelse(meta$srr %in% cohort_27, "included (final cohort)",
                ifelse(meta$srr == outlier_srr, "excluded: QC outlier",
                ifelse(meta$brain_id %in% explicit_exclusions$brain_id, "excluded: explicit exclusion",
                ifelse(!meta$is_male, "excluded: female",
                ifelse(!meta$age_ok, "excluded: age outside 32-56",
                ifelse(meta$blunt_trauma, "excluded: blunt-trauma cause of death", "check"))))))
flow <- meta[order(meta$srr), c("srr", "brain_id", "group", "Sex", "age", "cause", "outcome")]
dir.create(path.expand("~/Desktop/CSVs"), showWarnings = FALSE)
write.csv(flow, path.expand("~/Desktop/CSVs/cohort_selection_46_samples.csv"), row.names = FALSE)   # Supplementary Table S6
print(table(flow$outcome))

## --------------------------------------------------------------------
## Part 2. tx2gene.csv from the GENCODE v50 GTF
##   One row per transcript: transcript_id, gene_id, gene_name (versions kept).
## --------------------------------------------------------------------
gtf_path        <- "~/Desktop/gencode.v50.annotation.gtf"   # GTF used for the Salmon index
if (file.exists(path.expand(gtf_path))) {
    suppressPackageStartupMessages(library(rtracklayer))
    existing_tx2gene <- "~/Desktop/tx2gene.csv"                  # tx2gene.csv used by the analysis scripts

    gtf <- import(gtf_path)
    tx  <- gtf[gtf$type == "transcript"]
    tx2gene_rebuilt <- data.frame(transcript_id = tx$transcript_id,
                            gene_id       = tx$gene_id,
                            gene_name     = tx$gene_name,
                            stringsAsFactors = FALSE)
    cat("Transcripts in GTF:", nrow(tx2gene_rebuilt), "(tx2gene.csv used in the analysis: 644,292)\n")

    if (file.exists(path.expand(existing_tx2gene))) {
        tx2gene_existing <- read.csv(path.expand(existing_tx2gene), stringsAsFactors = FALSE)
        cat("Identical to the existing tx2gene.csv:", isTRUE(all.equal(
        tx2gene_rebuilt[order(tx2gene_rebuilt$transcript_id), ],
        tx2gene_existing[order(tx2gene_existing$transcript_id), c("transcript_id", "gene_id", "gene_name")],
        check.attributes = FALSE)), "\n")
    }
    ## the analysis scripts read ~/Desktop/tx2gene.csv; it is written here if it does not exist yet
    if (!file.exists(path.expand(existing_tx2gene))) {
        write.csv(tx2gene_rebuilt, path.expand(existing_tx2gene), row.names = FALSE)
        cat("Saved", existing_tx2gene, "\n")
    }
} else {
    cat("Part 2 skipped: GTF not found at", gtf_path, "- the existing tx2gene.csv is used\n")
}

## tximport reported that 12,136 transcripts in the Salmon output were not found in
## tx2gene and were dropped (Methods 2.2; these transcripts are examined in script 18).

## --------------------------------------------------------------------
## Part 3. covariates_n27.csv for the sensitivity analyses
##   Brain pH stands in for RNA quality (RIN was not reported by Chang et al.).
##   Drug-related deaths are flagged from the cause-of-death text in the
##   sensitivity-analysis scripts.
## --------------------------------------------------------------------
cov <- meta[meta$srr %in% cohort_27, ]
cov <- data.frame(SRR = cov$srr, BrainID = cov$brain_id,
                  pH = as.numeric(cov$Ph), PMI = as.numeric(cov$PMI), Age = cov$age,
                  Cause = cov$cause, Smoker = cov$Smoker, group_S1 = cov$group)
stopifnot(nrow(cov) == 27, !any(is.na(cov$pH)), !any(is.na(cov$PMI)),
          sum(cov$group_S1 == "Schizo") == 10)
dir.create(path.expand("~/Desktop/CSVs"), showWarnings = FALSE)
write.csv(cov, path.expand("~/Desktop/CSVs/covariates_n27.csv"), row.names = FALSE)
cat("Saved covariates_n27.csv:", nrow(cov), "samples\n")
