## ============================================================
## PUBMED SEARCH TERMS: NCBI Gene symbol, unambiguous aliases, official name and UniProt protein names for the 20 genes
## Manuscript: Methods 2.3, Supplementary Table S2
## Run in a fresh R session. Input locations are listed in README.md.
## ============================================================
## Official aliases for the 20 genes from NCBI Gene (org.Hs.eg.db), with an objective ambiguity rule
suppressPackageStartupMessages(library(org.Hs.eg.db))
genes <- c("APBA1","KCNAB1","SPRN","GPR75","HAPLN1","PCDHGC5","PCDHGB5","PCDHGA1","PAPPA2","TUBB2A",
"FLNA","PDLIM1","CD160","F9","MYL7","APOA1","NNMT","FOXH1","PLEKHA4","POLD1")
all_symbols <- keys(org.Hs.eg.db, keytype = "SYMBOL")
cat("org.Hs.eg.db version", as.character(packageVersion("org.Hs.eg.db")), "\n")
for (g in genes) {
    eg <- mapIds(org.Hs.eg.db, g, "ENTREZID", "SYMBOL")
    al <- unique(AnnotationDbi::select(org.Hs.eg.db, eg, "ALIAS", "ENTREZID")$ALIAS)
    al <- setdiff(al, g)
    other_gene <- al[al %in% all_symbols]
    too_short  <- al[nchar(al) <= 3 & !(al %in% other_gene)]
    keep <- setdiff(al, c(other_gene, too_short))
    cat(g, "| name:", mapIds(org.Hs.eg.db, g, "GENENAME", "SYMBOL"),
    "| KEEP:", paste(keep, collapse = ", "),
    "| EXCLUDED other gene's symbol:", paste(other_gene, collapse = ", "),
    "| EXCLUDED <=3 chars:", paste(too_short, collapse = ", "), "\n")
}
## Final PubMed search terms: NCBI Gene symbol + unambiguous aliases + official name + UniProt protein names
suppressPackageStartupMessages(library(org.Hs.eg.db))
genes <- c("APBA1","KCNAB1","SPRN","GPR75","HAPLN1","PCDHGC5","PCDHGB5","PCDHGA1","PAPPA2","TUBB2A",
"FLNA","PDLIM1","CD160","F9","MYL7","APOA1","NNMT","FOXH1","PLEKHA4","POLD1")
all_symbols <- keys(org.Hs.eg.db, keytype = "SYMBOL")
n_genes_for_alias <- function(a) length(unique(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, a, "ENTREZID", "ALIAS"))$ENTREZID))
uniprot_names <- function(g) {
    u <- paste0("https://rest.uniprot.org/uniprotkb/search?query=gene_exact:", g,
    "+AND+organism_id:9606+AND+reviewed:true&fields=protein_name&format=tsv")
    x <- tryCatch(readLines(u, warn = FALSE), error = function(e) character(0))
    if (length(x) < 2) return(character(0))
    s <- sub("\\s*\\[.*$", "", x[2])
    nm <- trimws(c(sub("\\s*\\(.*$", "", s), regmatches(s, gregexpr("(?<=\\()[^()]+(?=\\))", s, perl = TRUE))[[1]]))
    unique(nm[nchar(nm) > 3])
}
cat("org.Hs.eg.db", as.character(packageVersion("org.Hs.eg.db")), "| UniProt queried", format(Sys.Date()), "\n")
for (g in genes) {
    eg <- mapIds(org.Hs.eg.db, g, "ENTREZID", "SYMBOL")
    al <- setdiff(unique(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, eg, "ALIAS", "ENTREZID"))$ALIAS), g)
    amb <- al[sapply(al, n_genes_for_alias) > 1 | al %in% all_symbols]
    short <- setdiff(al[nchar(al) <= 3], amb)
    keep <- setdiff(al, c(amb, short))
    name <- mapIds(org.Hs.eg.db, g, "GENENAME", "SYMBOL")
    up <- uniprot_names(g)
    terms <- unique(c(g, keep, name, up))
    cat(g, "| TERMS:", paste0('"', terms, '"', collapse = " OR "),
    "| DROPPED ambiguous:", paste(amb, collapse = ", "), "| DROPPED <=3 chars:", paste(short, collapse = ", "),
    "| UniProt found:", length(up) > 0, "\n")
}
