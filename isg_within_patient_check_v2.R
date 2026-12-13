###############################################################################
# Within-patient interferon (ISG) check for one malignant subcluster
#
# Question: is the ISG signal in the target subcluster (e.g. subcluster 3)
#   (a) a property of the cluster across several patients, or a property of one
#       patient (e.g. BC6)?
#   (b) driven by contaminating myeloid RNA / immune cells?
#
# NOTE ON CIRCULARITY: the target subcluster was defined by clustering, which
# probably used ISG genes, so "ISG higher in the subcluster than in the same
# patient's other cells" is expected almost by construction. The informative
# readouts are:
#   - patient baselines: are one patient's NON-target cells already ISG-high?
#   - do target cells from patients other than the dominant one carry ISG?
#   - does the signal survive in cells with no myeloid transcripts?
#
# v2: adds (i) a broader immune "clean" definition (IMM_GENES: T/NK, B, plasma, pDC,
#     myeloid) and (ii) a per-patient depth / clean-fraction comparison between target
#     and other cells (ambient RNA matters more in low-UMI cells, and "clean" status
#     depends on sequencing depth).
#
# Usage: load your Seurat object, edit PARAMETERS, then source().
# Not tested in this environment (R was unavailable); expect to fix small typos.
###############################################################################

suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(tidyr); library(tibble); library(ggplot2)
})
# UCell (rank-based scoring, less sensitive to cohort differences than AddModuleScore):
#   if (!requireNamespace("BiocManager")) install.packages("BiocManager")
#   BiocManager::install("UCell")
suppressPackageStartupMessages(library(UCell))

# =============================== PARAMETERS ==================================

OBJ <- Integrated

PATIENT_COL    <- "sample"       # one value per patient
DATASET_COL    <- "orig.ident"    # one value per dataset/cohort
SITE_COL       <- "Tissue_Type"          # primary vs metastatic (must exist!)
CELLTYPE_COL   <- "cell2loc_labels"      # annotation column
SUBCLUSTER_COL <- NULL            # NULL = use the celltype label itself as subcluster
MAL_PATTERN    <- "^Osteoblast_subcluster_"  # regex: which labels are retained malignant cells

TARGET_SUB    <- "Osteoblast_subcluster_3"   # subcluster to test
MIN_PAT_CELLS <- 100                       # same exclusion rule as the recurrence script
MIN_IN        <- 20                          # min target-subcluster cells for a patient to be tested
MIN_OUT       <- 20                          # min other malignant cells for a patient to be tested

# Core ISGs. IFITM1/2/3 are deliberately left out (constitutively high in
# mesenchymal cells, so they track lineage as much as interferon response).
ISG_GENES <- c("ISG15","IFIT1","IFIT2","IFIT3","MX1","MX2","OAS1","OAS2","OAS3",
               "OASL","RSAD2","IFI6","IFI44","IFI44L","XAF1","STAT1","IRF7",
               "CXCL10","CXCL11","BST2","EPSTI1","HERC5","DDX58","IFIH1","USP18")
# Broader immune panel (T/NK, B, plasma, pDC, myeloid). "clean_imm" = zero counts of ALL of these.
# This is stringent (13 genes): deeper cells are more likely to have a stray count, so
# always read it together with the depth table.
IMM_GENES <- c("PTPRC","CD3E","CD2","NKG7","GNLY","MS4A1","CD79A","JCHAIN","LILRA4",
               "CD68","CD14","LYZ","CD163")

# Myeloid contamination score, and genes whose absence defines "clean" (myeloid-only) cells
MYE_GENES   <- c("PTPRC","CD68","CD14","LYZ","CD163","C1QA","C1QB","C1QC")
CLEAN_GENES <- c("PTPRC","CD68","CD14","LYZ","CD163")   # clean = zero counts of all

OUT_DIR <- "isg_outputs"

# =============================================================================

set.seed(1)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
out <- function(f) file.path(OUT_DIR, f)

# ------------------------- 0. standardize metadata ---------------------------
md <- OBJ@meta.data
need <- c(PATIENT_COL, DATASET_COL, SITE_COL, CELLTYPE_COL, SUBCLUSTER_COL)
missing_cols <- setdiff(need, colnames(md))
if (length(missing_cols)) stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))

std <- data.frame(cell = rownames(md),
                  patient = as.character(md[[PATIENT_COL]]),
                  dataset = as.character(md[[DATASET_COL]]),
                  site    = as.character(md[[SITE_COL]]),
                  ctype   = as.character(md[[CELLTYPE_COL]]),
                  stringsAsFactors = FALSE)
std$subcluster <- if (is.null(SUBCLUSTER_COL)) std$ctype else as.character(md[[SUBCLUSTER_COL]])
std$is_mal <- grepl(MAL_PATTERN, std$ctype) & !is.na(std$subcluster)

n_mal <- std %>% group_by(patient) %>% summarise(n_malignant = sum(is_mal), .groups = "drop")
keep  <- n_mal$patient[n_mal$n_malignant >= MIN_PAT_CELLS]
mal   <- std %>% filter(is_mal, patient %in% keep)
if (!TARGET_SUB %in% mal$subcluster)
  stop("TARGET_SUB not found. Available: ", paste(sort(unique(mal$subcluster)), collapse = ", "))

# ------------------------- 1. score malignant cells --------------------------
mal_obj <- subset(OBJ, cells = mal$cell)
DefaultAssay(mal_obj) <- "RNA"
mal_obj <- tryCatch(JoinLayers(mal_obj), error = function(e) mal_obj)  # Seurat v5 split layers

cts <- tryCatch(GetAssayData(mal_obj, assay = "RNA", layer = "counts"),
                error = function(e) GetAssayData(mal_obj, assay = "RNA", slot = "counts"))

isg <- intersect(ISG_GENES, rownames(cts)); mye <- intersect(MYE_GENES, rownames(cts))
cat("ISG genes found:", length(isg), "of", length(ISG_GENES), "\n")
cat("Myeloid genes found:", length(mye), "of", length(MYE_GENES), "\n")
if (length(isg) < 10) warning("Fewer than 10 ISG genes found; check gene symbols.")

sc <- ScoreSignatures_UCell(cts, features = list(ISG = isg, MYE = mye))
clean_genes <- intersect(CLEAN_GENES, rownames(cts))
clean <- Matrix::colSums(cts[clean_genes, , drop = FALSE]) == 0
imm_genes <- intersect(IMM_GENES, rownames(cts))
cat("Immune panel genes found:", length(imm_genes), "of", length(IMM_GENES), "\n")
clean_imm <- Matrix::colSums(cts[imm_genes, , drop = FALSE]) == 0
umi   <- Matrix::colSums(cts)          # total counts per cell
ngene <- Matrix::colSums(cts > 0)      # detected genes per cell

df <- mal[match(colnames(cts), mal$cell), ] %>%
  mutate(ISG = sc[colnames(cts), "ISG_UCell"],
         MYE = sc[colnames(cts), "MYE_UCell"],
         clean = as.logical(clean[colnames(cts)]),
         clean_imm = as.logical(clean_imm[colnames(cts)]),
         n_umi  = as.numeric(umi[colnames(cts)]),
         n_gene = as.numeric(ngene[colnames(cts)]),
         in_target = subcluster == TARGET_SUB)
write.csv(df %>% select(cell, patient, dataset, site, subcluster, ISG, MYE, clean,
                        clean_imm, n_umi, n_gene),
          out("cell_scores.csv"), row.names = FALSE)

# ------------------------- 2. per-patient contrast ---------------------------
contrast <- function(d) {
  x <- d$ISG[d$in_target]; y <- d$ISG[!d$in_target]
  res <- tibble(n_in = length(x), n_out = length(y),
                med_in = median(x), med_out = median(y),
                diff = median(x) - median(y), auc = NA_real_, p = NA_real_)
  if (length(x) >= MIN_IN && length(y) >= MIN_OUT) {
    w <- wilcox.test(x, y, exact = FALSE)
    res$auc <- unname(w$statistic) / (length(x) * length(y))  # P(target cell > other cell)
    res$p   <- w$p.value
  }
  res
}

per_patient <- df %>% group_by(patient, dataset, site) %>%
  group_modify(~ contrast(.x)) %>% ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, "BH")) %>% arrange(desc(n_in))
write.csv(per_patient, out("per_patient_contrast.csv"), row.names = FALSE)
cat("\n== Target vs other malignant cells, within each patient ==\n")
print(per_patient, n = Inf, width = Inf)

tested <- per_patient %>% filter(!is.na(auc))
if (nrow(tested) > 0) {
  n_up <- sum(tested$diff > 0)
  cat(sprintf("\nPatients tested: %d; target ISG higher in %d (sign test p = %.3g)\n",
              nrow(tested), n_up, binom.test(n_up, nrow(tested), 0.5)$p.value))
}

# ------------------------- 3. patient baselines ------------------------------
baseline <- df %>% filter(!in_target) %>% group_by(patient, dataset, site) %>%
  summarise(n = n(), med_ISG_nontarget = median(ISG), .groups = "drop") %>%
  arrange(desc(med_ISG_nontarget))
write.csv(baseline, out("patient_baselines_nontarget.csv"), row.names = FALSE)
cat("\n== ISG baseline of NON-target malignant cells, by patient ==\n")
print(baseline, n = Inf)

# ------------------------- 4. myeloid / contamination checks -----------------
cor_tab <- df %>% filter(in_target) %>% group_by(patient) %>%
  filter(n() >= MIN_IN) %>%
  summarise(n = n(),
            spearman_ISG_vs_MYE = cor(ISG, MYE, method = "spearman"),
            frac_clean = mean(clean),
            med_ISG_clean = median(ISG[clean]),
            med_ISG_notclean = median(ISG[!clean]),
            frac_clean_imm = mean(clean_imm),
            med_ISG_clean_imm = median(ISG[clean_imm]),
            med_ISG_notclean_imm = median(ISG[!clean_imm]), .groups = "drop") %>%
  arrange(desc(n))
write.csv(cor_tab, out("target_contamination_checks.csv"), row.names = FALSE)
cat("\n== Within target cells: ISG vs myeloid score, and clean fraction ==\n")
print(cor_tab, n = Inf, width = Inf)

per_patient_clean <- df %>% filter(clean) %>% group_by(patient, dataset, site) %>%
  group_modify(~ contrast(.x)) %>% ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, "BH")) %>% arrange(desc(n_in))
write.csv(per_patient_clean, out("per_patient_contrast_clean_cells_only.csv"), row.names = FALSE)
cat("\n== Same contrast, restricted to cells with zero myeloid-marker counts ==\n")
print(per_patient_clean, n = Inf, width = Inf)

# ------------------------- 4b. broader immune panel and depth ----------------
per_patient_clean_imm <- df %>% filter(clean_imm) %>% group_by(patient, dataset, site) %>%
  group_modify(~ contrast(.x)) %>% ungroup() %>%
  mutate(p_adj_BH = p.adjust(p, "BH")) %>% arrange(desc(n_in))
write.csv(per_patient_clean_imm, out("per_patient_contrast_clean_immune_only.csv"),
          row.names = FALSE)
cat("\n== Same contrast, restricted to cells with zero counts of the broader immune panel ==\n")
print(per_patient_clean_imm, n = Inf, width = Inf)

# Does the target subcluster differ in RNA content from the same patient's other cells?
depth_tab <- df %>% group_by(patient) %>%
  filter(sum(in_target) >= MIN_IN) %>%
  summarise(n_in = sum(in_target), n_out = sum(!in_target),
            med_umi_in    = median(n_umi[in_target]),
            med_umi_out   = median(n_umi[!in_target]),
            umi_ratio     = med_umi_in / med_umi_out,
            med_genes_in  = median(n_gene[in_target]),
            med_genes_out = median(n_gene[!in_target]),
            frac_clean_in      = mean(clean[in_target]),
            frac_clean_out     = mean(clean[!in_target]),
            frac_clean_imm_in  = mean(clean_imm[in_target]),
            frac_clean_imm_out = mean(clean_imm[!in_target]),
            .groups = "drop") %>% arrange(desc(n_in))
write.csv(depth_tab, out("depth_and_clean_fraction_by_group.csv"), row.names = FALSE)
cat("\n== RNA content and clean fractions, target vs other malignant cells ==\n")
print(depth_tab, n = Inf, width = Inf)

# ------------------------- 5. plots ------------------------------------------
df$patient_ord <- reorder(df$patient, df$ISG, FUN = median)
p1 <- ggplot(df, aes(patient_ord, ISG, fill = in_target)) +
  geom_boxplot(outlier.size = 0.2, linewidth = 0.3) +
  scale_fill_manual(values = c(`FALSE` = "grey80", `TRUE` = "firebrick"),
                    labels = c("other malignant", TARGET_SUB), name = NULL) +
  coord_flip() + labs(x = NULL, y = "ISG UCell score",
                      title = "ISG score by patient: target vs other malignant cells") +
  theme_bw()
ggsave(out("isg_by_patient.png"), p1, width = 8, height = 7, dpi = 300)

keep_p <- tested$patient
if (length(keep_p)) {
  p2 <- ggplot(df %>% filter(patient %in% keep_p), aes(in_target, ISG)) +
    geom_boxplot(outlier.size = 0.2) +
    facet_wrap(~ patient, ncol = 4) +
    scale_x_discrete(labels = c("other", "target")) +
    labs(x = NULL, y = "ISG UCell score", title = paste("Within-patient:", TARGET_SUB)) +
    theme_bw()
  ggsave(out("isg_within_patient_tested.png"), p2, width = 10, height = 8, dpi = 300)
}

p3 <- ggplot(df %>% filter(in_target), aes(MYE, ISG, colour = clean)) +
  geom_point(size = 0.4, alpha = 0.5) + facet_wrap(~ patient, scales = "free") +
  labs(x = "Myeloid UCell score", y = "ISG UCell score",
       title = paste("ISG vs myeloid score within", TARGET_SUB)) + theme_bw()
ggsave(out("isg_vs_myeloid_target_cells.png"), p3, width = 11, height = 8, dpi = 300)

p4 <- ggplot(df %>% filter(patient %in% depth_tab$patient), aes(in_target, log10(n_umi))) +
  geom_boxplot(outlier.size = 0.2) +
  facet_wrap(~ patient, ncol = 4) +
  scale_x_discrete(labels = c("other", "target")) +
  labs(x = NULL, y = "log10 total UMI per cell",
       title = paste("RNA content:", TARGET_SUB, "vs other malignant cells")) +
  theme_bw()
ggsave(out("umi_by_group_tested_patients.png"), p4, width = 10, height = 8, dpi = 300)

cat("\nDone. Outputs in ", normalizePath(OUT_DIR), "\n", sep = "")

###############################################################################
# HOW TO READ THE RESULTS
#  - patient_baselines_nontarget.csv: if the dominant patient (BC6) already has a
#    much higher ISG baseline than other patients, the signal is partly a
#    sample/patient effect, not a subcluster-specific state.
#  - per_patient_contrast.csv: if target cells from several OTHER patients are
#    clearly above their own patient's other cells (auc well above 0.5), the
#    state is shared. Remember this is partly circular (see header).
#  - target_contamination_checks.csv / clean-cells table: a strong ISG-vs-myeloid
#    correlation, or an ISG signal that disappears in cells with zero myeloid
#    transcripts, points to contamination or doublets.
#  - per_patient_contrast_clean_immune_only.csv: same contrast after removing cells with any
#    counts of the broader immune panel. If AUCs stay high, immune carryover (not only
#    myeloid) is unlikely to explain the excess. Cells with zero counts of 13 genes tend
#    to be lower-depth cells, so read this together with the depth table.
#  - depth_and_clean_fraction_by_group.csv: if target cells have much lower UMI counts than the
#    patient's other cells, ambient RNA is a larger share of their signal.
#  - Still run ambient-RNA correction (SoupX/DecontX/CellBender) and doublet
#    detection per sample; this script does not do either.
###############################################################################
