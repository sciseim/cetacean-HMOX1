setwd("~/Downloads/")

# ============================================================================
# COMPLETE GENE PRIORITIZATION WITH SENSITIVITY ANALYSIS
# Includes protein-length normalisation of the AA score.
# ============================================================================
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(reshape2)
library(corrplot)

# ============================================================================
# 1. Load and parse all files
# ============================================================================
psg <- read.delim("PSG.txt", sep = "\t", stringsAsFactors = FALSE)
colnames(psg)[1] <- "gene"

psg_clean <- psg %>%
  select(gene, omega = Omega, p_value = P.value, fdr = FDR) %>%
  mutate(
    omega   = as.numeric(omega),
    p_value = as.numeric(p_value),
    fdr     = as.numeric(fdr),
    is_PSG  = omega > 1 & fdr < 0.05,
    PSG_score = ifelse(is_PSG, omega * (-log10(p_value + 1e-10)), 0)
  ) %>%
  filter(!is.na(gene), gene != "")

reg <- read.delim("REG.txt", sep = "\t", stringsAsFactors = FALSE)
colnames(reg)[1] <- "gene"

reg_clean <- reg %>%
  select(gene, omega = Omega, p_value = P.value, fdr = FDR) %>%
  mutate(
    omega   = as.numeric(omega),
    p_value = as.numeric(p_value),
    fdr     = as.numeric(fdr),
    is_REG  = omega > 2 | fdr < 0.05,
    REG_score = omega
  ) %>%
  filter(!is.na(gene), gene != "")

busted <- read.delim("BUSTED.txt", sep = "\t", stringsAsFactors = FALSE)
colnames(busted)[1] <- "gene"

busted_clean <- busted %>%
  select(gene, LRT, Alt_lnL, Null_lnL,
         test_omega_raw = Test_sel_omega,
         test_prop      = Test_sel_proportion,
         fdr            = FDR_adjusted_p) %>%
  mutate(
    LRT            = as.numeric(LRT),
    test_omega_raw = as.numeric(test_omega_raw),
    test_prop      = as.numeric(test_prop),
    fdr            = as.numeric(fdr),
    test_omega     = ifelse(test_omega_raw > 100, 100, test_omega_raw),
    is_BUSTED      = LRT > 0 & fdr < 0.05 & test_omega > 1,
    BUSTED_score   = ifelse(is_BUSTED,
                            (-log10(fdr + 1e-10)) * log10(test_omega + 1), 0)
  ) %>%
  filter(!is.na(gene), gene != "")

aa <- read.delim("AA.txt", sep = "\t", stringsAsFactors = FALSE)

# ============================================================================
# 2. Fetch protein lengths from UniProt (cached)
# ============================================================================
length_file <- "protein_lengths_cache.csv"

fetch_uniprot_lengths <- function(genes, exact = TRUE, batch_size = 100,
                                  sleep = 0.4) {
  genes <- unique(genes[!is.na(genes) & genes != ""])
  if (length(genes) == 0)
    return(data.frame(gene = character(), protein_length = numeric()))
  
  field <- if (exact) "gene_exact" else "gene"
  out   <- list()
  
  for (i in seq(1, length(genes), by = batch_size)) {
    batch <- genes[i:min(i + batch_size - 1, length(genes))]
    q <- paste0("(", paste0(field, ":", batch, collapse = " OR "), ")",
                " AND organism_id:9606 AND reviewed:true")
    url <- paste0(
      "https://rest.uniprot.org/uniprotkb/search?",
      "query=", utils::URLencode(q, reserved = TRUE),
      "&fields=gene_primary,length&format=tsv&size=500"
    )
    
    res <- tryCatch({
      tmp <- tempfile(fileext = ".tsv")
      utils::download.file(url, tmp, quiet = TRUE, method = "libcurl")
      df <- read.delim(tmp, stringsAsFactors = FALSE, check.names = FALSE)
      unlink(tmp)
      df
    }, error = function(e) {
      warning("UniProt fetch failed for batch starting at ", i,
              ": ", conditionMessage(e))
      NULL
    })
    
    if (is.null(res) || nrow(res) == 0 || ncol(res) < 2) next
    
    gene_col <- grep("Gene.*[Nn]ames.*primary", names(res), value = TRUE)[1]
    if (is.na(gene_col))
      gene_col <- grep("Gene.*[Nn]ames",         names(res), value = TRUE)[1]
    len_col  <- grep("^Length$",                 names(res), value = TRUE)[1]
    if (is.na(gene_col) || is.na(len_col)) {
      warning("Batch at ", i, " missing expected columns; got: ",
              paste(names(res), collapse = ", "))
      next
    }
    
    out[[length(out) + 1]] <- data.frame(
      gene           = res[[gene_col]],
      protein_length = suppressWarnings(as.numeric(res[[len_col]])),
      stringsAsFactors = FALSE
    )
    
    Sys.sleep(sleep)
  }
  
  if (length(out) == 0)
    return(data.frame(gene = character(), protein_length = numeric()))
  
  bind_rows(out) %>%
    filter(!is.na(gene), gene != "", !is.na(protein_length)) %>%
    group_by(gene) %>%
    slice_max(protein_length, n = 1) %>%
    ungroup() %>%
    select(gene, protein_length)
}

if (file.exists(length_file)) {
  message("Loading cached protein lengths from ", length_file)
  prot_len <- read.csv(length_file, stringsAsFactors = FALSE)
} else {
  message("Fetching protein lengths from UniProt (first run only) ...")
  
  all_genes <- unique(c(psg_clean$gene, reg_clean$gene, busted_clean$gene,
                        str_extract(aa$Protein, "^[A-Z0-9]+")))
  
  prot_len <- fetch_uniprot_lengths(all_genes, exact = TRUE)
  
  missing <- setdiff(all_genes[!is.na(all_genes) & all_genes != ""],
                     prot_len$gene)
  if (length(missing) > 0) {
    message(sprintf("Retrying %d unmatched genes with 'gene:' query ...",
                    length(missing)))
    prot_len2 <- fetch_uniprot_lengths(missing, exact = FALSE)
    prot_len  <- bind_rows(prot_len, prot_len2) %>%
      distinct(gene, .keep_all = TRUE)
  }
  
  write.csv(prot_len, length_file, row.names = FALSE)
  message("Cached ", nrow(prot_len), " protein lengths to ", length_file)
}

# ---------------------------------------------------------------------------
# 2b. MANUAL OVERRIDE — patch any gene UniProt could not return.
#     The value is the canonical protein length in amino acids. Fill in
#     from UniProt (https://rest.uniprot.org/uniprotkb?query=<GENE>) or
#     NCBI Gene. Note HGNC renames — e.g. DUSP27 is now STYXL2 in UniProt,
#     so the automated lookup misses it.
# ---------------------------------------------------------------------------
manual_lengths <- c(
  DUSP27 = 1158    # <-- replace NA_real_ with the true length, e.g. DUSP27 = 1234
  # , OTHERGENE = 432
)
manual_lengths <- manual_lengths[!is.na(manual_lengths)]
if (length(manual_lengths) > 0) {
  patch <- data.frame(gene           = names(manual_lengths),
                      protein_length = as.numeric(manual_lengths),
                      stringsAsFactors = FALSE)
  prot_len <- bind_rows(prot_len %>% filter(!gene %in% patch$gene), patch)
  message("Applied ", nrow(patch), " manual protein-length override(s): ",
          paste(patch$gene, collapse = ", "))
}
cat(sprintf("Protein lengths available for %d genes\n", nrow(prot_len)))

# ============================================================================
# 3. AA clean — length-normalised score
# ============================================================================
aa_clean <- aa %>%
  mutate(
    gene = str_extract(Protein, "^[A-Z0-9]+"),
    is_damaging = (Provean == "Damaging") |
      (toupper(Polyphen.2) %in% c("PROBABLY DAMAGING"))
  ) %>%
  group_by(gene) %>%
  summarise(
    n_AA_changes = n(),
    n_damaging   = sum(is_damaging, na.rm = TRUE),
    AA_raw       = n_AA_changes + (0.5 * n_damaging),
    .groups      = "drop"
  ) %>%
  filter(!is.na(gene), gene != "", n_AA_changes > 0) %>%
  left_join(prot_len, by = "gene") %>%
  mutate(
    AA_score = ifelse(is.na(protein_length) | protein_length == 0,
                      NA_real_,
                      AA_raw / protein_length * 100),
    AA_score_method = ifelse(is.na(protein_length) | protein_length == 0,
                             "missing_length", "rate_per_100aa")
  )

# ---------------------------------------------------------------------------
# 3b. Safety guard — refuse to run with a missing length (or impute).
# ---------------------------------------------------------------------------
strict_lengths <- TRUE   # FALSE -> impute median rate instead of stopping

missing_genes <- aa_clean %>%
  filter(AA_score_method == "missing_length") %>%
  pull(gene)

if (length(missing_genes) > 0) {
  if (strict_lengths) {
    stop("No protein_length for: ", paste(missing_genes, collapse = ", "),
         "\nAdd them to `manual_lengths` in section 2b and re-run.\n",
         "  (Hint: HGNC renames — e.g. DUSP27 is STYXL2 in UniProt.)")
  } else {
    med_rate <- median(aa_clean$AA_score, na.rm = TRUE)
    warning("Imputing median AA rate (", round(med_rate, 3),
            ") for: ", paste(missing_genes, collapse = ", "))
    aa_clean <- aa_clean %>%
      mutate(AA_score = ifelse(is.na(AA_score), med_rate, AA_score),
             AA_score_method = ifelse(AA_score_method == "missing_length",
                                      "median_imputed", AA_score_method))
  }
}

cat(sprintf("AA genes: %d total | %d length-normalised | %d imputed\n",
            nrow(aa_clean),
            sum(aa_clean$AA_score_method == "rate_per_100aa"),
            sum(aa_clean$AA_score_method == "median_imputed")))

cat(sprintf("\nLoaded: %d PSGs | %d REGs | %d BUSTED | %d AA genes\n",
            nrow(psg_clean), nrow(reg_clean),
            nrow(busted_clean), nrow(aa_clean)))

# ============================================================================
# 4. Merge all evidence
# ============================================================================
master <- data.frame(
  gene = unique(c(psg_clean$gene, reg_clean$gene,
                  busted_clean$gene, aa_clean$gene))
)

master <- master %>%
  left_join(psg_clean    %>% select(gene, omega_PSG = omega,
                                    PSG_score, is_PSG),
            by = "gene") %>%
  left_join(reg_clean    %>% select(gene, omega_REG = omega,
                                    REG_score, is_REG),
            by = "gene") %>%
  left_join(busted_clean %>% select(gene, LRT, test_omega,
                                    BUSTED_score, is_BUSTED),
            by = "gene") %>%
  left_join(aa_clean     %>% select(gene, n_AA_changes, n_damaging,
                                    AA_raw, protein_length, AA_score),
            by = "gene") %>%
  mutate(
    PSG_score    = ifelse(is.na(PSG_score), 0, PSG_score),
    is_PSG       = ifelse(is.na(is_PSG), FALSE, is_PSG),
    
    REG_score    = ifelse(is.na(REG_score), 1, REG_score),
    is_REG       = ifelse(is.na(is_REG), FALSE, is_REG),
    
    BUSTED_score = ifelse(is.na(BUSTED_score), 0, BUSTED_score),
    is_BUSTED    = ifelse(is.na(is_BUSTED), FALSE, is_BUSTED),
    
    n_AA_changes = ifelse(is.na(n_AA_changes), 0, n_AA_changes),
    n_damaging   = ifelse(is.na(n_damaging),   0, n_damaging),
    AA_raw       = ifelse(is.na(AA_raw),       0, AA_raw),
    AA_score     = ifelse(is.na(AA_score),     0, AA_score)
  ) %>%
  filter(!is.na(gene), gene != "")

# ============================================================================
# 5. Normalise
# ============================================================================
normalize <- function(x) {
  if (max(x, na.rm = TRUE) - min(x, na.rm = TRUE) == 0)
    return(rep(0, length(x)))
  (x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE))
}

master$PSG_norm    <- normalize(master$PSG_score)
master$REG_norm    <- normalize(master$REG_score)
master$BUSTED_norm <- normalize(master$BUSTED_score)
master$AA_norm     <- normalize(master$AA_score)
master$AA_norm_raw <- normalize(master$AA_raw)            # for comparison only

# ============================================================================
# 6. Weighting scheme
# ============================================================================
the.PSG.weight    <- 0.15
the.BUSTED.weight <- 0.15
the.REG.weight    <- 0.15
the.AA.weight     <- 1 - the.PSG.weight -
  the.BUSTED.weight - the.REG.weight

weights <- c(PSG    = the.PSG.weight,
             REG    = the.REG.weight,
             BUSTED = the.BUSTED.weight,
             AA     = the.AA.weight)

calculate_score <- function(data, weights) {
  weights["PSG"]    * data$PSG_norm +
    weights["REG"]    * data$REG_norm +
    weights["BUSTED"] * data$BUSTED_norm +
    weights["AA"]     * data$AA_norm
}

master$score <- calculate_score(master, weights)
master$rank  <- rank(-master$score, ties.method = "min")

tmp <- master
tmp$AA_norm <- tmp$AA_norm_raw
master$score_raw <- calculate_score(tmp, weights)
master$rank_raw  <- rank(-master$score_raw, ties.method = "min")

# ============================================================================
# 7. Top genes
# ============================================================================
get_top_genes <- function(score_column, n = 10) {
  genes <- master$gene[order(master[[score_column]],
                             decreasing = TRUE, na.last = TRUE)]
  genes <- genes[!is.na(genes) & genes != ""]
  if (length(genes) == 0) return(character(0))
  genes[seq_len(min(n, length(genes)))]
}

top10 <- get_top_genes("score", 10)
top50 <- get_top_genes("score", 50)

no.genes <- 1000
get_top_genes("score", no.genes)

# ============================================================================
# 8. Export
# ============================================================================
setwd("~/Downloads/")
write.csv(master, "SI item with gene rankings.csv", row.names = FALSE)
message("Wrote ", nrow(master), "rows to SI item_weighted_genes_complete.csv")