###############################################################################
# OS malignant-subcluster robustness analysis
#
# Produces:
#   1. Exclusion table (which patients have too few malignant cells)
#   2. Dataset-by-site table (how confounded site and dataset are)
#   3. Recurrence table + threshold sensitivity (are subclusters shared states?)
#   4. Per-patient subcluster fractions, pooled primary-vs-met comparison
#   5. Same comparison restricted to the one dataset that has both sites
#   (optional) per-subcluster LISI summary added to the recurrence table
#
# Usage: load your Seurat object, edit the PARAMETERS block, then source().
# Decide the thresholds BEFORE looking at which subclusters pass them.
###############################################################################

suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(tibble)
  library(purrr); library(ggplot2)
})

# =============================== PARAMETERS ==================================

OBJ <- Integrated                 # your loaded Seurat object

)# --- metadata column names (edit to match your object) ---
PATIENT_COL    <- "sample"       # one value per patient
DATASET_COL    <- "orig.ident"    # one value per dataset/cohort
SITE_COL       <- "Tissue_Type"          # primary vs metastatic (must exist!)
CELLTYPE_COL   <- "cell2loc_labels"      # annotation column
SUBCLUSTER_COL <- NULL            # NULL = use the celltype label itself as subcluster
MAL_PATTERN    <- "^Osteoblast_subcluster_"  # regex: which labels are retained malignant cells

# --- site labels as they appear in SITE_COL ---
SITE_PRIMARY <- "primary"
SITE_MET     <- "lung_metastasis"

# --- dataset that contains both primary and metastatic patients ---
MIXED_DATASET <- "GSE152048"

# --- exclusion rule ---
MIN_PAT_CELLS <- 100     # min retained malignant cells for a patient to be included

# --- recurrence criteria ---
M          <- 20        # min cells from a patient within a subcluster
MIN_FRAC   <- 0.02      # ...and min fraction of that patient's malignant cells
N_PAT      <- 4         # min number of passing patients
N_DS       <- 2         # min number of datasets with a passing patient
MAX_ENRICH <- 3         # max top-patient observed/expected share

# --- sensitivity grid ---
GRID_M       <- c(10, 20, 30, 50)
GRID_MINFRAC <- c(0.01, 0.02, 0.05)
GRID_NPAT    <- c(3, 4, 5)

# --- optional LISI summary per subcluster (needs the harmony package) ---
RUN_LISI       <- FALSE
LISI_REDUCTION <- "scvi"          # name of your corrected reduction

OUT_DIR <- "/Users/alfred/Desktop/Lab/Osteosarcoma/recurrence_output"

# =============================================================================

set.seed(1)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
out <- function(f) file.path(OUT_DIR, f)

# ---------------------------- 0. standardize metadata ------------------------
md <- OBJ@meta.data
need <- c(PATIENT_COL, DATASET_COL, SITE_COL, CELLTYPE_COL, SUBCLUSTER_COL)
missing_cols <- setdiff(need, colnames(md))
if (length(missing_cols)) stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))

std <- data.frame(
  cell    = rownames(md),
  patient = as.character(md[[PATIENT_COL]]),
  dataset = as.character(md[[DATASET_COL]]),
  site    = as.character(md[[SITE_COL]]),
  ctype   = as.character(md[[CELLTYPE_COL]]),
  stringsAsFactors = FALSE
)
std$subcluster <- if (is.null(SUBCLUSTER_COL)) std$ctype else as.character(md[[SUBCLUSTER_COL]])
std$is_mal <- grepl(MAL_PATTERN, std$ctype) & !is.na(std$subcluster)

if (anyNA(std$patient) || anyNA(std$dataset) || anyNA(std$site))
  stop("NA values in patient/dataset/site columns; fix before running.")

chk <- std %>% distinct(patient, dataset, site)
if (anyDuplicated(chk$patient))
  stop("Some patients map to more than one dataset or site: ",
       paste(unique(chk$patient[duplicated(chk$patient)]), collapse = ", "))
if (!all(std$site %in% c(SITE_PRIMARY, SITE_MET)))
  warning("Site values not matching SITE_PRIMARY/SITE_MET: ",
          paste(setdiff(unique(std$site), c(SITE_PRIMARY, SITE_MET)), collapse = ", "))
if (sum(std$is_mal) == 0) stop("MAL_PATTERN matched no cells.")

# ---------------------------- 1. exclusion table -----------------------------
excl <- std %>%
  group_by(patient, dataset, site) %>%
  summarise(total_cells = n(), n_malignant = sum(is_mal), .groups = "drop") %>%
  mutate(excluded = n_malignant < MIN_PAT_CELLS) %>%
  arrange(n_malignant)
write.csv(excl, out("exclusion_table.csv"), row.names = FALSE)
cat("\n== Exclusion table (lowest malignant counts first) ==\n"); print(excl, n = Inf)

keep <- excl$patient[!excl$excluded]
mal  <- std %>% filter(is_mal, patient %in% keep)

# ---------------------------- 2. dataset-by-site -----------------------------
ds_site <- bind_rows(
  excl %>% count(dataset, site, name = "n_patients") %>% mutate(set = "all patients"),
  excl %>% filter(!excluded) %>% count(dataset, site, name = "n_patients") %>% mutate(set = "retained")
) %>% arrange(set, dataset, site)
write.csv(ds_site, out("dataset_by_site.csv"), row.names = FALSE)
cat("\n== Patients per dataset and site ==\n"); print(ds_site, n = Inf)

# ---------------------------- 3. recurrence table ----------------------------
tab     <- unclass(table(mal$patient, mal$subcluster))   # patients x subclusters
pat2ds  <- mal %>% distinct(patient, dataset) %>% deframe()
pat2site <- mal %>% distinct(patient, site) %>% deframe()

recurrence_table <- function(tab, M, min_frac, n_pat, n_ds, max_enrich) {
  pat_total <- rowSums(tab)
  share_all <- pat_total / sum(pat_total)         # share of ALL retained malignant cells
  frac_pat  <- sweep(tab, 1, pat_total, "/")      # per patient: fraction in each subcluster
  frac_clu  <- sweep(tab, 2, colSums(tab), "/")   # per subcluster: fraction from each patient
  passing   <- tab >= M & frac_pat >= min_frac

  map_dfr(colnames(tab), function(cl) {
    p         <- frac_clu[, cl]
    top       <- names(which.max(p))
    pp        <- p[p > 0]
    H         <- -sum(pp * log(pp))
    pass_pats <- rownames(tab)[passing[, cl]]
    tibble(
      subcluster      = cl,
      n_cells         = sum(tab[, cl]),
      n_patients_any  = sum(tab[, cl] > 0),
      n_patients_pass = length(pass_pats),
      n_datasets_pass = length(unique(pat2ds[pass_pats])),
      n_primary_pass  = sum(pat2site[pass_pats] == SITE_PRIMARY),
      n_met_pass      = sum(pat2site[pass_pats] == SITE_MET),
      top_patient     = top,
      top_share       = unname(p[top]),
      top_expected    = unname(share_all[top]),
      top_enrichment  = unname(p[top] / share_all[top]),
      eff_n_patients  = exp(H),
      norm_entropy    = H / log(nrow(tab))
    )
  }) %>%
    mutate(pass_breadth   = n_patients_pass >= n_pat,
           pass_datasets  = n_datasets_pass >= n_ds,
           pass_dominance = top_enrichment <= max_enrich,
           recurrent      = pass_breadth & pass_datasets & pass_dominance)
}

rec <- recurrence_table(tab, M, MIN_FRAC, N_PAT, N_DS, MAX_ENRICH)

# optional LISI per subcluster
if (RUN_LISI) {
  library(harmony)
  emb_full <- Embeddings(OBJ, LISI_REDUCTION)
  stopifnot(all(mal$cell %in% rownames(emb_full)))
  emb <- emb_full[mal$cell, , drop = FALSE]
  lisi_meta <- data.frame(dataset = mal$dataset, patient = mal$patient,
                          row.names = mal$cell)
  lisi <- compute_lisi(emb, lisi_meta, c("dataset", "patient"))
  lisi$subcluster <- mal$subcluster
  lisi_sum <- lisi %>% group_by(subcluster) %>%
    summarise(med_ilisi_dataset = median(dataset),
              med_ilisi_patient = median(patient), .groups = "drop")
  rec <- left_join(rec, lisi_sum, by = "subcluster")
}

write.csv(rec, out("recurrence_table.csv"), row.names = FALSE)
cat("\n== Recurrence table ==\n"); print(rec, width = Inf)

# sensitivity across thresholds
grid <- expand.grid(M = GRID_M, min_frac = GRID_MINFRAC, n_pat = GRID_NPAT)
sens <- pmap_dfr(grid, function(M, min_frac, n_pat) {
  recurrence_table(tab, M, min_frac, n_pat, N_DS, MAX_ENRICH) %>%
    mutate(M = M, min_frac = min_frac, n_pat = n_pat)
})
sens_sum <- sens %>% group_by(subcluster) %>%
  summarise(prop_settings_pass = mean(recurrent), .groups = "drop")
write.csv(sens_sum, out("recurrence_sensitivity.csv"), row.names = FALSE)
cat("\n== Proportion of threshold settings under which each subcluster passes ==\n")
print(sens_sum)

# ---------------------- 4. per-patient fractions + pooled test ---------------
pat_frac <- mal %>%
  count(patient, dataset, site, subcluster, name = "n") %>%
  group_by(patient) %>% mutate(n_tot = sum(n)) %>% ungroup() %>%
  complete(nesting(patient, dataset, site, n_tot), subcluster, fill = list(n = 0)) %>%
  mutate(frac = n / n_tot,
         site = factor(site, levels = c(SITE_PRIMARY, SITE_MET)))
write.csv(pat_frac, out("patient_fractions.csv"), row.names = FALSE)

compare_sites <- function(d) {
  p <- d$frac[d$site == SITE_PRIMARY]
  m <- d$frac[d$site == SITE_MET]
  res <- tibble(n_primary = length(p), n_met = length(m),
                med_primary = median(p), med_met = median(m),
                diff_med = median(m) - median(p),
                hl_shift = NA_real_, ci_low = NA_real_, ci_high = NA_real_,
                p_wilcox = NA_real_)
  if (length(p) >= 2 && length(m) >= 2) {
    w <- tryCatch(suppressWarnings(wilcox.test(m, p, conf.int = TRUE, exact = FALSE)),
                  error = function(e) NULL)
    if (!is.null(w)) {
      res$hl_shift <- unname(w$estimate)
      res$ci_low   <- w$conf.int[1]
      res$ci_high  <- w$conf.int[2]
      res$p_wilcox <- w$p.value
    }
  }
  res
}

# EXPLORATORY: site and dataset are largely confounded; report as effect sizes.
pooled <- pat_frac %>%
  group_by(subcluster) %>% group_modify(~ compare_sites(.x)) %>% ungroup() %>%
  mutate(p_adj_BH = p.adjust(p_wilcox, "BH"))
write.csv(pooled, out("pooled_primary_vs_met.csv"), row.names = FALSE)
cat("\n== Pooled per-patient primary vs met (exploratory) ==\n"); print(pooled, width = Inf)

p_pooled <- ggplot(pat_frac, aes(site, frac)) +
  geom_boxplot(outlier.shape = NA, fill = NA) +
  geom_jitter(aes(colour = dataset), width = 0.12, height = 0, size = 2) +
  facet_wrap(~ subcluster, scales = "free_y", ncol = 3) +
  labs(x = NULL, y = "Fraction of patient's malignant cells",
       title = "Per-patient subcluster fractions, all retained patients") +
  theme_bw()
ggsave(out("pooled_primary_vs_met.png"), p_pooled, width = 12, height = 8, dpi = 300)

# ---------------------- 5. within the mixed dataset --------------------------
if (!MIXED_DATASET %in% mal$dataset)
  stop("MIXED_DATASET '", MIXED_DATASET, "' not found among retained patients. Datasets: ",
       paste(unique(mal$dataset), collapse = ", "))

within_d <- pat_frac %>% filter(dataset == MIXED_DATASET)
n_by_site <- within_d %>% distinct(patient, site) %>% count(site)
cat("\n== Retained patients in mixed dataset ==\n"); print(n_by_site)
if (any(n_by_site$n < 2))
  warning("Fewer than 2 retained patients in one site within ", MIXED_DATASET,
          "; treat the within-dataset result as anecdotal.")

dir_label <- function(x) case_when(is.na(x) ~ NA_character_,
                                   x > 0 ~ "higher in met",
                                   x < 0 ~ "higher in primary",
                                   TRUE ~ "no difference")

within_tab <- within_d %>%
  group_by(subcluster) %>%
  summarise(n_primary = n_distinct(patient[site == SITE_PRIMARY]),
            n_met     = n_distinct(patient[site == SITE_MET]),
            med_primary = median(frac[site == SITE_PRIMARY]),
            med_met     = median(frac[site == SITE_MET]),
            diff_med    = med_met - med_primary, .groups = "drop") %>%
  left_join(pooled %>% select(subcluster, pooled_diff_med = diff_med), by = "subcluster") %>%
  mutate(dir_within = dir_label(diff_med),
         dir_pooled = dir_label(pooled_diff_med),
         agree      = dir_within == dir_pooled)
write.csv(within_tab, out("within_dataset_primary_vs_met.csv"), row.names = FALSE)
cat("\n== Within-dataset direction vs pooled direction (descriptive only) ==\n")
print(within_tab, width = Inf)

p_within <- ggplot(within_d, aes(site, frac)) +
  geom_boxplot(outlier.shape = NA, fill = NA) +
  geom_jitter(width = 0.1, height = 0, size = 2.5) +
  facet_wrap(~ subcluster, scales = "free_y", ncol = 3) +
  labs(x = NULL, y = "Fraction of patient's malignant cells",
       title = paste("Within dataset:", MIXED_DATASET)) +
  theme_bw()
ggsave(out("within_dataset_primary_vs_met.png"), p_within, width = 12, height = 8, dpi = 300)

# ---------------------------- record settings --------------------------------
writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
cat("\nDone. Outputs written to ", normalizePath(OUT_DIR), "\n", sep = "")
