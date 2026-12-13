# =============================================================================
# 0. SETUP, GLOBAL PARAMETERS & PUBLICATION THEME
# =============================================================================
suppressPackageStartupMessages({
  library(phyloseq)
  library(readxl)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(vegan)
  library(ggrepel)
  library(RColorBrewer)
  library(patchwork)
  library(decontam)
  library(Biostrings)
})

# ---- TOP-LEVEL CONTROLS ----
# Optional CLI argument 1: working directory (defaults to current working directory)
args <- commandArgs(trailingOnly = TRUE)
work_dir <- if (length(args) >= 1 && nzchar(args[1])) args[1] else getwd()
setwd(work_dir)

TAX_LEVEL          <- "Order" # Change to "Supergroup", "Division", "Subdivision", "Class", "Order", "Family", "Genus", or "Species"
TOP_N_TAXA         <- 15        # Top N biological taxa shown in composition barplot and heatmap (controls excluded)
USE_DECONTAM       <- TRUE      # TRUE = run sequential decontam; FALSE = use non-decontam cleaned object
DECONTAM_THRESHOLD <- 0.10      # Single cutoff for BOTH sequential steps
RAREFY_SEED        <- 999

# Exact Komagataella ASVs to remove right after organelle removal
KOMAGATAELLA_ASVS <- c(
  "d23d6de8386337f49b75a5feee3d2a7f",
  "b9c02013fd81a6bfa785052455642bb3"
)

# Rarefaction / read-count cutoff:
# 2624 is D0_25_A_S431_L001's exact post-removal read count.
# Drops biological samples strictly < TARGET_RAREFY_DEPTH (2624);
# D0_25_A_S431_L001 (>= 2624) is included.
TARGET_RAREFY_DEPTH <- 2624
DROP_BELOW_TARGET   <- TRUE

# Input files in working directory (or adjust paths at top if needed)
asv_path   <- "results_sf_ctrl_38_revcomp_t0/dada2/ASV_table.tsv"
tax_path   <- "results_sf_ctrl_38_revcomp_t0/dada2/ASV_tax_species.pr2.tsv"
fasta_path <- "results_sf_ctrl_38_revcomp_t0/dada2/ASV_seqs.fasta"
stats_path <- "results_sf_ctrl_38_revcomp_t0/dada2/DADA2_stats.tsv"
meta_path  <- "data/quelccaya_metadata.xlsx"

norm_id <- function(x) gsub("\\.", "_", trimws(as.character(x)))

extract_depth_group <- function(x) {
  x_chr <- as.character(x)
  has_d <- grepl("^D[0-9]+(?:_[0-9]+)?", x_chr)
  out <- rep(NA_character_, length(x_chr))
  out[has_d] <- regmatches(x_chr[has_d], regexpr("^D[0-9]+(?:_[0-9]+)?", x_chr[has_d]))
  out
}

parse_depth_num <- function(depth_col, sample_vec) {
  d_num <- suppressWarnings(as.numeric(depth_col))
  missing <- is.na(d_num)
  if (any(missing)) {
    s_sub <- as.character(sample_vec[missing])
    has_d <- grepl("^D[0-9]+(?:_[0-9]+)?", s_sub)
    grp_clean <- rep(NA_character_, length(s_sub))
    grp_clean[has_d] <- sub("_", ".", sub("^D", "", regmatches(s_sub[has_d], regexpr("^D[0-9]+(?:_[0-9]+)?", s_sub[has_d]))))
    d_num[missing] <- suppressWarnings(as.numeric(grp_clean))
  }
  d_num[is.na(d_num)] <- Inf
  d_num
}

# Helper: rarefy to a specified depth (keeps samples >= depth)
rarefy_to_depth <- function(physeq, depth = NULL, rngseed = 123) {
  phy_nz <- prune_samples(sample_sums(physeq) > 0, physeq)
  if (is.null(depth)) {
    depth <- min(sample_sums(phy_nz))
  }
  below_samps <- sample_names(phy_nz)[sample_sums(phy_nz) < depth]
  if (length(below_samps) > 0) {
    message("Excluded from rarefaction (< ", depth, " reads): ", paste(below_samps, collapse = ", "))
  }
  kept_samps <- sample_names(phy_nz)[sample_sums(phy_nz) >= depth]
  phy_sub <- prune_samples(kept_samps, phy_nz)
  phy_sub <- prune_taxa(taxa_sums(phy_sub) > 0, phy_sub)
  min_samp <- names(which.min(sample_sums(phy_sub)))
  message("Rarefaction depth: ", depth, " across ", nsamples(phy_sub),
          " samples [lowest sample in rarefied set: ", min_samp, "]")
  phy_r <- rarefy_even_depth(
    phy_sub,
    sample.size = depth,
    rngseed = rngseed,
    replace = FALSE,
    verbose = FALSE
  )
  list(phy = phy_r, depth = depth, min_sample = min_samp)
}

# 11 negative controls in the 38-sample set (6 field blanks + 5 lab controls)
field_blanks <- norm_id(c(
  "ConT_firn_r1_S433_L001", "ConT_firn_r2_S442_L001", "ConT_firn_r3_S451_L001",
  "ConT_snow_r1_S389_L001", "ConT_snow_r2_S398_L001", "ConT_snow_r3_S407_L001"
))
lab_controls <- norm_id(c(
  "ConT_buffer_r1_S416_L001", "ConT_buffer_r2_S425_L001", "ConT_buffer_r3_S434_L001",
  "ConT_labAir_r1_S443_L001", "ConT_labAir_r2_S452_L001"
))
control_11 <- c(field_blanks, lab_controls)

bio_types  <- c("Snow Pit", "Shallow Core")
type_order <- c("Snow Pit", "Shallow Core", "Control")
type_abbr  <- c("Snow Pit" = "SNP", "Shallow Core" = "SHC", "Control" = "CTL")
col_pal_2  <- c("Snow Pit" = "#377EB8", "Shallow Core" = "#FF7F00")

type_map <- c(
  "snow" = "Snow Pit", "Snow pit" = "Snow Pit", "Snow Pit" = "Snow Pit",
  "firn" = "Shallow Core", "Firn" = "Shallow Core", "Shallow Core" = "Shallow Core",
  "control" = "Control", "Control" = "Control"
)

theme_pub <- function(base_size = 10, base_family = "sans") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(color = "black", linewidth = 0.4),
      axis.ticks = element_line(color = "black", linewidth = 0.4),
      axis.text = element_text(color = "black", size = rel(0.9)),
      axis.title = element_text(color = "black", size = rel(1)),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      legend.key = element_blank(),
      legend.background = element_blank(),
      legend.title = element_text(size = rel(0.9), face = "bold"),
      legend.text = element_text(size = rel(0.8)),
      strip.background = element_blank(),
      strip.text = element_text(size = rel(0.9), face = "bold"),
      plot.title = element_text(size = rel(1.15), face = "bold", hjust = 0)
    )
}

# =============================================================================
# 1. LOAD DADA2 OUTPUTS & ALIGN METADATA
# =============================================================================
stopifnot(file.exists(asv_path), file.exists(tax_path), file.exists(meta_path))

if (file.exists(stats_path)) {
  st_df <- read.delim(stats_path, check.names = FALSE, stringsAsFactors = FALSE)
  cat("\n--- DADA2_stats.tsv retention summary ---\n")
  print(summary(st_df[, intersect(c("DADA2_input", "filtered", "merged", "nonchim"), colnames(st_df))]))
}

asv_df <- read.delim(asv_path, check.names = FALSE, stringsAsFactors = FALSE)
tax_df <- read.delim(tax_path, check.names = FALSE, stringsAsFactors = FALSE)

asv_id_col <- colnames(asv_df)[1]
tax_id_col <- colnames(tax_df)[1]
rownames(asv_df) <- trimws(as.character(asv_df[[asv_id_col]]))
asv_df[[asv_id_col]] <- NULL
rownames(tax_df) <- trimws(as.character(tax_df[[tax_id_col]]))
tax_df[[tax_id_col]] <- NULL

drop_cols <- grep("bootstrap|confidence|sequence|amplicon|evalue|bitscore|identity|coverage",
                  colnames(tax_df), ignore.case = TRUE, value = TRUE)
if (length(drop_cols) > 0) {
  tax_df <- tax_df[, setdiff(colnames(tax_df), drop_cols), drop = FALSE]
}

common_asvs <- intersect(rownames(asv_df), rownames(tax_df))
stopifnot(length(common_asvs) > 0)

otu_mat <- as.matrix(asv_df[common_asvs, , drop = FALSE])
storage.mode(otu_mat) <- "integer"
colnames(otu_mat) <- norm_id(colnames(otu_mat))

tax_mat <- as.matrix(tax_df[common_asvs, , drop = FALSE])
tax_mat[is.na(tax_mat) | trimws(tax_mat) == ""] <- NA_character_

q_meta <- as.data.frame(read_excel(meta_path), stringsAsFactors = FALSE)
id_candidates <- intersect(c("18_sample_id", "ID", "id_16s", "SampleID", "sample_id"), colnames(q_meta))
stopifnot(length(id_candidates) > 0)

matched_idx <- rep(NA_integer_, ncol(otu_mat))
for (col_nm in id_candidates) {
  idx_try <- match(colnames(otu_mat), norm_id(q_meta[[col_nm]]))
  fill_pos <- is.na(matched_idx) & !is.na(idx_try)
  matched_idx[fill_pos] <- idx_try[fill_pos]
}
if (any(is.na(matched_idx))) {
  stop("Could not match these samples to quelccaya_metadata.xlsx: ",
       paste(colnames(otu_mat)[is.na(matched_idx)], collapse = ", "))
}

meta_al <- q_meta[matched_idx, , drop = FALSE]
rownames(meta_al) <- colnames(otu_mat)
meta_al$Sample <- colnames(otu_mat)

if (!"ID_short" %in% colnames(meta_al) || all(is.na(meta_al$ID_short))) {
  meta_al$ID_short <- sub("_S[0-9]+_L[0-9]+$", "", meta_al$Sample)
}
if (!"ID" %in% colnames(meta_al) || all(is.na(meta_al$ID))) {
  meta_al$ID <- meta_al$ID_short
}

raw_type <- if ("Type" %in% colnames(meta_al)) as.character(meta_al$Type) else rep(NA_character_, nrow(meta_al))
if ("type_original" %in% colnames(meta_al)) {
  empty_t <- is.na(raw_type) | trimws(raw_type) == ""
  raw_type[empty_t] <- as.character(meta_al$type_original)[empty_t]
}
mapped_t <- unname(type_map[trimws(raw_type)])
mapped_t[is.na(mapped_t) & grepl("^ConT_", meta_al$Sample, ignore.case = TRUE)] <- "Control"
if (any(is.na(mapped_t))) {
  stop("Unmapped Type values for: ", paste(meta_al$Sample[is.na(mapped_t)], collapse = ", "))
}
meta_al$Type <- factor(mapped_t, levels = type_order)

for (col_nm in colnames(meta_al)) {
  if (col_nm %in% c("Depth_m", "depth_m", "Dust_per_ml_", "BCDust_per_ml_",
                    "SO42.", "NO3.", "NH4.", "Cl.", "Na.", "K.", "Mg2.", "Ca2.", "BC", "MSA",
                    "geochem_f_ueqL", "geochem_msa_ueqL", "geochem_cl_ueqL", "geochem_no3_ueqL",
                    "geochem_so4_ueqL", "geochem_na_ueqL", "geochem_nh4_ueqL", "geochem_k_ueqL",
                    "geochem_mg_ueqL", "geochem_ca_ueqL")) {
    meta_al[[col_nm]] <- suppressWarnings(as.numeric(meta_al[[col_nm]]))
  }
}

depth_col_name <- intersect(c("Depth_m", "depth_m"), colnames(meta_al))
depth_raw_vec  <- if (length(depth_col_name) > 0) meta_al[[depth_col_name[1]]] else rep(NA_real_, nrow(meta_al))
meta_al$depth_num   <- parse_depth_num(depth_raw_vec, meta_al$Sample)
meta_al$depth_group <- extract_depth_group(meta_al$Sample)

ref_seq <- NULL
if (file.exists(fasta_path)) {
  seqs <- readDNAStringSet(fasta_path)
  names(seqs) <- trimws(as.character(names(seqs)))
  if (all(common_asvs %in% names(seqs))) {
    ref_seq <- refseq(seqs[common_asvs])
  }
}

phy_raw <- if (!is.null(ref_seq)) {
  phyloseq(otu_table(otu_mat, taxa_are_rows = TRUE), tax_table(tax_mat), sample_data(meta_al), ref_seq)
} else {
  phyloseq(otu_table(otu_mat, taxa_are_rows = TRUE), tax_table(tax_mat), sample_data(meta_al))
}

# =============================================================================
# 2. REMOVE ORGANELLES + KOMAGATAELLA ASVS & DROP BIOLOGICAL SAMPLES < TARGET
# =============================================================================
tax_df_org <- as.data.frame(tax_table(phy_raw), stringsAsFactors = FALSE)
valid_rank_cols <- !is.na(colnames(tax_df_org)) & nzchar(trimws(colnames(tax_df_org)))
tax_df_org <- tax_df_org[, valid_rank_cols, drop = FALSE]

has_organelle <- rowSums(sapply(tax_df_org, function(col) {
  grepl(":mito|:plas|mitochondria|chloroplast", as.character(col), ignore.case = TRUE)
})) > 0

phy_filtered <- prune_taxa(!has_organelle, phy_raw)
phy_filtered <- prune_taxa(!(taxa_names(phy_filtered) %in% KOMAGATAELLA_ASVS), phy_filtered)
phy_filtered <- prune_taxa(taxa_sums(phy_filtered) > 0, phy_filtered)

# Strictly '<' TARGET_RAREFY_DEPTH so samples '==' TARGET_RAREFY_DEPTH (e.g., D0_25_A at 2624) are kept
if (isTRUE(DROP_BELOW_TARGET) && !is.null(TARGET_RAREFY_DEPTH)) {
  s_sums  <- sample_sums(phy_filtered)
  s_types <- as.character(sample_data(phy_filtered)$Type)
  low_bio <- names(s_sums)[s_types %in% bio_types & s_sums < TARGET_RAREFY_DEPTH]
  if (length(low_bio) > 0) {
    dropped_df <- data.frame(
      Sample = low_bio,
      Reads  = s_sums[low_bio],
      stringsAsFactors = FALSE
    )
    phy_filtered <- prune_samples(!(sample_names(phy_filtered) %in% low_bio), phy_filtered)
    phy_filtered <- prune_taxa(taxa_sums(phy_filtered) > 0, phy_filtered)
    cat("\nDropped biological samples strictly below", TARGET_RAREFY_DEPTH, "reads:\n")
    print(dropped_df, row.names = FALSE)
  }
}

cat("\n=== Dataset after organelle, Komagataella & low-read sample removal ===\n")
cat("Total samples:", nsamples(phy_filtered), "| ASVs remaining:", ntaxa(phy_filtered),
    "| Organelles removed:", sum(has_organelle), "\n")
print(table(sample_data(phy_filtered)$Type))

saveRDS(phy_filtered, "phy_cleaned_only.rds")

# =============================================================================
# 3. SELF-CONTAINED SEQUENTIAL DECONTAM (cutoff = DECONTAM_THRESHOLD)
# =============================================================================
if (USE_DECONTAM) {
  cat("\n=== Sequential Decontamination (threshold =", DECONTAM_THRESHOLD, ") ===\n")

  phy_step1 <- phy_filtered
  sample_data(phy_step1)$is_field <- sample_names(phy_step1) %in% field_blanks
  contam_field <- isContaminant(
    phy_step1,
    method = "prevalence",
    neg = "is_field",
    threshold = DECONTAM_THRESHOLD
  )
  field_contam <- rownames(contam_field)[which(contam_field$contaminant)]
  cat("Step 1 (field blanks):", length(field_contam), "ASVs flagged\n")

  phy_after_field <- prune_taxa(!(taxa_names(phy_step1) %in% field_contam), phy_step1)

  sample_data(phy_after_field)$is_lab <- sample_names(phy_after_field) %in% lab_controls
  contam_lab <- isContaminant(
    phy_after_field,
    method = "prevalence",
    neg = "is_lab",
    threshold = DECONTAM_THRESHOLD
  )
  lab_contam <- rownames(contam_lab)[which(contam_lab$contaminant)]
  cat("Step 2 (lab blanks):", length(lab_contam), "additional ASVs flagged\n")

  all_contam <- unique(c(field_contam, lab_contam))
  cat("Total contaminants removed:", length(all_contam), "\n")

  phy_decontam <- prune_taxa(!(taxa_names(phy_filtered) %in% all_contam), phy_filtered)
  cat("ASVs remaining after sequential decontam:", ntaxa(phy_decontam), "\n")

  if (length(all_contam) > 0) {
    ctrl_present_names <- intersect(control_11, sample_names(phy_filtered))
    ctrl_otu <- as.matrix(otu_table(prune_samples(ctrl_present_names, phy_filtered)))
    if (!taxa_are_rows(phy_filtered)) ctrl_otu <- t(ctrl_otu)

    contam_export <- cbind(
      ASV_ID = all_contam,
      Total_Reads_Filtered = taxa_sums(phy_filtered)[all_contam],
      Control_Samples_Present = rowSums(ctrl_otu[all_contam, , drop = FALSE] > 0),
      Flagged_In = ifelse(all_contam %in% field_contam & all_contam %in% lab_contam, "Field+Lab",
                          ifelse(all_contam %in% field_contam, "Field", "Lab")),
      as.data.frame(tax_table(phy_filtered))[all_contam, , drop = FALSE]
    )
    rownames(contam_export) <- NULL
    write.csv(contam_export, paste0("contaminants_sequential_thr_", DECONTAM_THRESHOLD, ".csv"), row.names = FALSE)
  }

  saveRDS(phy_decontam, paste0("phy_decontaminated_thr_", DECONTAM_THRESHOLD, ".rds"))

  build_hist_df <- function(score_vec, physeq) {
    if (is.null(names(score_vec))) names(score_vec) <- rownames(otu_table(physeq))
    score_vec <- score_vec[is.finite(score_vec)]
    otu_tmp <- as.matrix(otu_table(physeq))
    if (!taxa_are_rows(physeq)) otu_tmp <- t(otu_tmp)
    asv_prev <- rowSums(otu_tmp > 0)
    common <- intersect(names(score_vec), names(asv_prev))
    prev_cat <- cut(
      asv_prev[common],
      breaks = c(0, 2, 5, 10, Inf),
      labels = c("2", "3-5", "6-10", "11+"),
      right = FALSE, include.lowest = TRUE
    )
    df <- data.frame(Score = score_vec[common], Prevalence = prev_cat, stringsAsFactors = FALSE)
    df[!is.na(df$Prevalence), ]
  }

  df_h1 <- build_hist_df(contam_field$p, phy_step1)
  df_h1$Step <- paste0("Step 1: Field blanks (thr = ", DECONTAM_THRESHOLD, ")")
  df_h2 <- build_hist_df(contam_lab$p, phy_after_field)
  df_h2$Step <- paste0("Step 2: Lab blanks (thr = ", DECONTAM_THRESHOLD, ")")
  df_hist <- rbind(df_h1, df_h2)

  prev_pal <- c("2" = "#edf8e9", "3-5" = "#bae4b3", "6-10" = "#74c476", "11+" = "#238b45")
  p_hist <- ggplot(df_hist, aes(x = Score, fill = Prevalence)) +
    geom_histogram(binwidth = 0.05, boundary = 0, colour = "grey30", linewidth = 0.2) +
    geom_vline(xintercept = DECONTAM_THRESHOLD, linetype = "dashed", color = "red", linewidth = 0.6) +
    scale_fill_manual(values = prev_pal, drop = FALSE) +
    facet_wrap(~ Step, ncol = 1, scales = "free_y") +
    labs(
      title = paste0("Sequential decontam score distributions (threshold = ", DECONTAM_THRESHOLD, ")"),
      x = "decontam p-score",
      y = "Number of ASVs"
    ) +
    theme_pub() +
    theme(legend.position = "bottom")
  print(p_hist)

  phy_final <- phy_decontam
} else {
  phy_final <- phy_filtered
}

# =============================================================================
# 4. SACCHAROMYCOTINA / SACCHAROMYCETALES DIAGNOSTIC CHECK
# =============================================================================
tax_final_mat <- as.matrix(tax_table(phy_final))
sac_rows <- apply(tax_final_mat, 1, function(r) {
  any(grepl("Saccharomycotina|Saccharomycetales", r, ignore.case = TRUE))
})
cat("\n=== Saccharomycotina / Saccharomycetales in phy_final ===\n")
cat("ASVs matched:", sum(sac_rows), "\n")
if (sum(sac_rows) > 0) {
  otu_f <- as.matrix(otu_table(phy_final))
  if (!taxa_are_rows(phy_final)) otu_f <- t(otu_f)
  t_vec <- sample_data(phy_final)$Type
  sac_tbl <- data.frame(
    ASV = rownames(otu_f)[sac_rows],
    Total_Reads = rowSums(otu_f[sac_rows, , drop = FALSE]),
    Snow_Reads = rowSums(otu_f[sac_rows, t_vec == "Snow Pit", drop = FALSE]),
    Firn_Reads = rowSums(otu_f[sac_rows, t_vec == "Shallow Core", drop = FALSE]),
    Ctrl_Reads = rowSums(otu_f[sac_rows, t_vec == "Control", drop = FALSE]),
    stringsAsFactors = FALSE
  )
  print(sac_tbl)
}

# =============================================================================
# 5. BIOLOGICAL SUBSET (CONTROLS EXCLUDED) + RAREFACTION TO 2,624 READS
# =============================================================================
phy_bio <- subset_samples(phy_final, Type %in% bio_types)
sample_data(phy_bio)$Type <- factor(as.character(sample_data(phy_bio)$Type), levels = bio_types)
phy_bio <- prune_taxa(taxa_sums(phy_bio) > 0, phy_bio)

rare_res      <- rarefy_to_depth(phy_bio, depth = TARGET_RAREFY_DEPTH, rngseed = RAREFY_SEED)
phy_bio_rare  <- rare_res$phy
MIN_BIO_DEPTH <- rare_res$depth
MIN_BIO_SAMP  <- rare_res$min_sample

# =============================================================================
# 6. CORE FIGURES (RAREFIED BIOLOGICAL DATA; ORDERED SHALLOWEST TO DEEPEST)
# =============================================================================

# ---- FIGURE 1: Rarefaction curves (biological samples up to MIN_BIO_DEPTH) ----
otu_r_t_x_s <- as.matrix(otu_table(phy_bio_rare))
if (!taxa_are_rows(phy_bio_rare)) otu_r_t_x_s <- t(otu_r_t_x_s)

step_r <- max(25, floor(MIN_BIO_DEPTH / 25))
depths_r <- unique(c(seq(min(25, MIN_BIO_DEPTH), MIN_BIO_DEPTH, by = step_r), MIN_BIO_DEPTH))
meta_r <- data.frame(sample_data(phy_bio_rare), stringsAsFactors = FALSE)

rare_df <- bind_rows(lapply(colnames(otu_r_t_x_s), function(s) {
  data.frame(
    Sample  = s,
    Reads   = depths_r,
    Species = as.numeric(vegan::rarefy(matrix(otu_r_t_x_s[, s], nrow = 1), sample = depths_r)),
    stringsAsFactors = FALSE
  )
})) %>%
  left_join(meta_r[, c("Sample", "Type", "ID_short", "depth_num")], by = "Sample") %>%
  mutate(Type = factor(Type, levels = bio_types))

p_rare <- ggplot(rare_df, aes(x = Reads, y = Species, group = Sample, colour = Type)) +
  geom_line(alpha = 0.75, linewidth = 0.55) +
  geom_vline(xintercept = MIN_BIO_DEPTH, linetype = "dotted", color = "grey30", linewidth = 0.45) +
  scale_colour_manual(values = col_pal_2, drop = FALSE) +
  scale_x_continuous(labels = scales::comma) +
  labs(
    title = "Rarefaction curves (Snow Pit & Shallow Core)",
    subtitle = paste0("Rarefied to ", format(MIN_BIO_DEPTH, big.mark = ","),
                      " reads (", MIN_BIO_SAMP, ") | Controls excluded"),
    x = "Number of reads",
    y = "Number of ASVs",
    colour = "Type"
  ) +
  theme_pub() +
  theme(legend.position = "bottom")

# ---- FIGURE 2: Alpha diversity at MIN_BIO_DEPTH (rarefied biological samples) ----
otu_r_s_x_t <- t(otu_r_t_x_s)
obs_rich_r  <- rowSums(otu_r_s_x_t > 0)
shannon_r   <- vegan::diversity(otu_r_s_x_t, index = "shannon")
simpson_r   <- vegan::diversity(otu_r_s_x_t, index = "simpson")
pielou_r    <- ifelse(obs_rich_r > 1, shannon_r / log(obs_rich_r), 0)

alpha_wide <- data.frame(
  Sample            = rownames(otu_r_s_x_t),
  Type              = factor(as.character(meta_r[rownames(otu_r_s_x_t), "Type"]), levels = bio_types),
  Observed_Richness = as.numeric(obs_rich_r),
  Pielou_Evenness   = as.numeric(pielou_r),
  Shannon_Index     = as.numeric(shannon_r),
  Simpson_Index     = as.numeric(simpson_r),
  stringsAsFactors  = FALSE
)

alpha_left <- alpha_wide %>%
  pivot_longer(cols = c(Observed_Richness, Pielou_Evenness), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = c("Observed_Richness", "Pielou_Evenness")))

alpha_right <- alpha_wide %>%
  pivot_longer(cols = c(Shannon_Index, Simpson_Index), names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = c("Shannon_Index", "Simpson_Index")))

p_alpha_left <- ggplot(alpha_left, aes(x = Type, y = Value, fill = Type)) +
  geom_boxplot(alpha = 0.82, outlier.size = 1.0, outlier.alpha = 0.6, width = 0.6) +
  geom_jitter(width = 0.15, size = 1.4, alpha = 0.65, color = "black") +
  scale_fill_manual(values = col_pal_2, drop = FALSE) +
  facet_wrap(
    ~ Metric,
    scales = "free_y",
    ncol = 2,
    labeller = labeller(Metric = c(
      "Observed_Richness" = "ASV Richness (Observed)",
      "Pielou_Evenness"   = "Pielou's Evenness (J')"
    ))
  ) +
  labs(title = "Richness & Evenness", x = "", y = "Value") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "none")

p_alpha_right <- ggplot(alpha_right, aes(x = Type, y = Value, fill = Type)) +
  geom_boxplot(alpha = 0.82, outlier.size = 1.0, outlier.alpha = 0.6, width = 0.6) +
  geom_jitter(width = 0.15, size = 1.4, alpha = 0.65, color = "black") +
  scale_fill_manual(values = col_pal_2, drop = FALSE) +
  facet_wrap(
    ~ Metric,
    scales = "free_y",
    ncol = 2,
    labeller = labeller(Metric = c(
      "Shannon_Index" = "Shannon (H')",
      "Simpson_Index" = "Simpson (1 - D)"
    ))
  ) +
  labs(title = "Shannon & Simpson", x = "", y = "Value") +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "none")

p_alpha <- (p_alpha_left | p_alpha_right) +
  plot_annotation(
    title = "Alpha diversity (Snow Pit vs. Shallow Core)",
    subtitle = paste0("Rarefied to ", format(MIN_BIO_DEPTH, big.mark = ","),
                      " reads/sample | Controls excluded"),
    theme = theme(
      plot.title = element_text(size = 11.5, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = 9, hjust = 0)
    )
  )

# ---- FIGURE 3: Bray-Curtis PCoA + PERMANOVA (rarefied biological samples) ----
rel_rare_s_x_t <- decostand(otu_r_s_x_t, method = "total")
dist_sf <- vegdist(rel_rare_s_x_t, method = "bray")
pcoa_sf <- cmdscale(dist_sf, k = 2, eig = TRUE)
pos_eig <- pcoa_sf$eig[pcoa_sf$eig > 0]
var1_sf <- round(100 * pos_eig[1] / sum(pos_eig), 1)
var2_sf <- round(100 * pos_eig[2] / sum(pos_eig), 1)

meta_sf <- data.frame(sample_data(phy_bio_rare), stringsAsFactors = FALSE)[rownames(otu_r_s_x_t), , drop = FALSE]
perma_sf <- adonis2(dist_sf ~ Type, data = meta_sf)
r2_sf <- round(perma_sf$R2[1], 3)
p_sf  <- perma_sf$`Pr(>F)`[1]
p_sf_txt <- ifelse(p_sf < 0.001, "p < 0.001", paste0("p = ", round(p_sf, 3)))

coords_sf <- data.frame(
  Axis.1 = pcoa_sf$points[, 1],
  Axis.2 = pcoa_sf$points[, 2],
  Type   = factor(as.character(meta_sf$Type), levels = bio_types),
  Label  = meta_sf$ID_short,
  stringsAsFactors = FALSE
)

p_pcoa_sf <- ggplot(coords_sf, aes(x = Axis.1, y = Axis.2, color = Type, shape = Type)) +
  geom_point(size = 3, alpha = 0.88) +
  scale_shape_manual(values = c("Snow Pit" = 16, "Shallow Core" = 17)) +
  scale_color_manual(values = col_pal_2) +
  geom_text_repel(aes(label = Label), size = 2.7, max.overlaps = 25, show.legend = FALSE) +
  stat_ellipse(aes(group = Type), type = "norm", level = 0.95, linetype = "dashed", linewidth = 0.6) +
  labs(
    title = "Bray-Curtis PCoA (Snow Pit vs. Shallow Core)",
    subtitle = paste0("Rarefied (", format(MIN_BIO_DEPTH, big.mark = ","),
                      " reads) | PERMANOVA: R² = ", r2_sf, ", ", p_sf_txt),
    x = paste0("PCoA 1 (", var1_sf, "%)"),
    y = paste0("PCoA 2 (", var2_sf, "%)"),
    color = "Type",
    shape = "Type"
  ) +
  theme_pub() +
  theme(legend.position = "right")

# ---- FIGURE 4: RELATIVE ABUNDANCE BARPLOT FROM RAREFIED DATA (SHALLOWEST TO DEEPEST) ----
if (!TAX_LEVEL %in% rank_names(phy_bio_rare)) {
  stop("TAX_LEVEL '", TAX_LEVEL, "' not in rank_names(phy_bio_rare): ",
       paste(rank_names(phy_bio_rare), collapse = ", "))
}

col_tot <- colSums(otu_r_t_x_s)
rel_asv <- sweep(otu_r_t_x_s, 2, ifelse(col_tot > 0, col_tot, 1), "/")

tax_b <- as.data.frame(tax_table(phy_bio_rare), stringsAsFactors = FALSE)[rownames(rel_asv), , drop = FALSE]
taxon_vec <- trimws(as.character(tax_b[[TAX_LEVEL]]))
taxon_vec[is.na(taxon_vec) | taxon_vec == ""] <- "Unassigned"

df_sample_taxon <- as.data.frame(rel_asv) %>%
  tibble::rownames_to_column("ASV") %>%
  mutate(Taxon_raw = taxon_vec) %>%
  pivot_longer(cols = -c(ASV, Taxon_raw), names_to = "Sample", values_to = "asv_rel") %>%
  group_by(Sample, Taxon_raw) %>%
  summarise(RelAbund = sum(asv_rel, na.rm = TRUE), .groups = "drop")

top_taxa_vec <- df_sample_taxon %>%
  filter(Taxon_raw != "Unassigned") %>%
  group_by(Taxon_raw) %>%
  summarise(mean_rel = mean(RelAbund, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_rel)) %>%
  slice_head(n = TOP_N_TAXA) %>%
  pull(Taxon_raw)

meta_b_df <- data.frame(sample_data(phy_bio_rare), stringsAsFactors = FALSE)
meta_b_df$Sample <- rownames(meta_b_df)

df_bar <- df_sample_taxon %>%
  mutate(Taxon_clean = case_when(
    Taxon_raw == "Unassigned" ~ "Unassigned",
    Taxon_raw %in% top_taxa_vec ~ Taxon_raw,
    TRUE ~ "Other"
  )) %>%
  group_by(Sample, Taxon_clean) %>%
  summarise(RelAbund = sum(RelAbund, na.rm = TRUE), .groups = "drop") %>%
  left_join(meta_b_df[, c("Sample", "Type", "ID_short", "depth_num")], by = "Sample")

rank_order_df <- df_bar %>%
  group_by(Taxon_clean) %>%
  summarise(m = mean(RelAbund, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(m))

named_taxa <- setdiff(rank_order_df$Taxon_clean, c("Other", "Unassigned"))
bar_levels <- intersect(c(named_taxa, "Other", "Unassigned"), unique(df_bar$Taxon_clean))
df_bar$Taxon_clean <- factor(df_bar$Taxon_clean, levels = bar_levels)

df_bar$Type_short <- factor(type_abbr[as.character(df_bar$Type)], levels = c("SNP", "SHC"))
sample_ord <- df_bar %>%
  distinct(Sample, Type_short, depth_num, ID_short) %>%
  arrange(Type_short, depth_num, ID_short, Sample) %>%
  pull(Sample)
df_bar$Sample <- factor(df_bar$Sample, levels = sample_ord)

label_lookup <- setNames(meta_b_df$ID_short, meta_b_df$Sample)

n_named <- length(named_taxa)
pal_named <- if (n_named > 0) colorRampPalette(brewer.pal(12, "Paired"))(n_named) else character(0)
names(pal_named) <- named_taxa
pal_bar <- c(pal_named, "Other" = "#404040", "Unassigned" = "#CCCCCC")
pal_bar <- pal_bar[names(pal_bar) %in% levels(df_bar$Taxon_clean)]

p_bar_bio <- ggplot(df_bar, aes(x = Sample, y = RelAbund, fill = Taxon_clean)) +
  geom_col(width = 0.9) +
  scale_x_discrete(labels = function(x) unname(label_lookup[x])) +
  scale_y_continuous(labels = scales::percent_format(), expand = c(0, 0)) +
  scale_fill_manual(values = pal_bar) +
  labs(
    title = paste0(TAX_LEVEL, "-level composition (Top ", TOP_N_TAXA, ", Snow Pit & Shallow Core)"),
    subtitle = paste0("Rarefied (", format(MIN_BIO_DEPTH, big.mark = ","),
                      " reads) | Shallowest to deepest | decontam thr = ", DECONTAM_THRESHOLD),
    x = "",
    y = "Relative abundance (%)",
    fill = TAX_LEVEL
  ) +
  theme_pub() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
    legend.position = "bottom",
    legend.text = element_text(size = 6.5, face = "italic"),
    legend.title = element_text(size = 7.5, face = "bold"),
    legend.key.size = unit(0.35, "cm")
  ) +
  guides(fill = guide_legend(ncol = 4, byrow = TRUE)) +
  facet_grid(~ Type_short, scales = "free_x", space = "free")

# ---- FIGURE 5: TAXA VS ENVIRONMENTAL VARIABLES CORRELATION HEATMAP ----
hm_env_candidates <- c(
  "Depth_m", "Dust_per_ml_", "SO42.", "NO3.", "NH4.",
  "Cl.", "Na.", "K.", "Mg2.", "Ca2.", "BC", "MSA",
  "geochem_f_ueqL", "geochem_msa_ueqL", "geochem_cl_ueqL",
  "geochem_no3_ueqL", "geochem_so4_ueqL", "geochem_na_ueqL",
  "geochem_nh4_ueqL", "geochem_k_ueqL", "geochem_mg_ueqL",
  "geochem_ca_ueqL", "geochem_h_ueqL", "geochem_log_na_mg",
  "Age_years", "DNA_concentation__ngul_"
)
hm_env_cols <- intersect(hm_env_candidates, colnames(meta_b_df))
hm_env_cols <- hm_env_cols[vapply(meta_b_df[, hm_env_cols, drop = FALSE], function(col) {
  is.numeric(col) && sum(!is.na(col)) >= 3 && sd(col, na.rm = TRUE) > 0
}, logical(1))]

stopifnot(length(hm_env_cols) > 0)

hm_taxa_levels <- top_taxa_vec[seq_len(min(TOP_N_TAXA, length(top_taxa_vec)))]
otu_hm_wide <- df_sample_taxon %>%
  filter(Taxon_raw %in% hm_taxa_levels) %>%
  select(Sample, Taxon_raw, RelAbund) %>%
  tidyr::pivot_wider(names_from = Taxon_raw, values_from = RelAbund, values_fill = 0)

common_hm_samples <- intersect(meta_b_df$Sample, otu_hm_wide$Sample)
otu_hm_mat <- as.matrix(otu_hm_wide[match(common_hm_samples, otu_hm_wide$Sample), hm_taxa_levels, drop = FALSE])
rownames(otu_hm_mat) <- common_hm_samples

env_hm_mat <- as.matrix(meta_b_df[match(common_hm_samples, meta_b_df$Sample), hm_env_cols, drop = FALSE])
rownames(env_hm_mat) <- common_hm_samples
mode(env_hm_mat) <- "numeric"

cor_rows <- list()
for (tx in colnames(otu_hm_mat)) {
  for (ev in colnames(env_hm_mat)) {
    ok <- complete.cases(otu_hm_mat[, tx], env_hm_mat[, ev])
    if (sum(ok) >= 3 && sd(otu_hm_mat[ok, tx]) > 0 && sd(env_hm_mat[ok, ev]) > 0) {
      ct <- suppressWarnings(cor.test(otu_hm_mat[ok, tx], env_hm_mat[ok, ev],
                                      method = "spearman", exact = FALSE))
      rho_val <- unname(ct$estimate)
      p_val <- ct$p.value
    } else {
      rho_val <- NA_real_
      p_val <- NA_real_
    }
    cor_rows[[length(cor_rows) + 1]] <- data.frame(
      Taxon = tx,
      Variable = ev,
      Correlation = rho_val,
      Pvalue = p_val,
      stringsAsFactors = FALSE
    )
  }
}

cor_df_hm <- dplyr::bind_rows(cor_rows)
cor_df_hm$P_adj <- ifelse(is.na(cor_df_hm$Pvalue), NA_real_,
                          p.adjust(cor_df_hm$Pvalue, method = "fdr"))
cor_df_hm$Sig <- dplyr::case_when(
  is.na(cor_df_hm$P_adj) ~ "",
  cor_df_hm$P_adj < 0.001 ~ "***",
  cor_df_hm$P_adj < 0.01  ~ "**",
  cor_df_hm$P_adj < 0.05  ~ "*",
  TRUE ~ ""
)
cor_df_hm$Taxon <- factor(cor_df_hm$Taxon, levels = rev(hm_taxa_levels))
cor_df_hm$Variable <- factor(cor_df_hm$Variable, levels = hm_env_cols)

p_heatmap_bio <- ggplot(cor_df_hm, aes(x = Variable, y = Taxon, fill = Correlation)) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
    midpoint = 0, limits = c(-1, 1), na.value = "grey85",
    name = "rho"
  ) +
  geom_text(aes(label = Sig), size = 3.5, color = "black", vjust = 0.5, na.rm = TRUE) +
  labs(
    title = paste("Correlation with", TAX_LEVEL, "-level taxa"),
    x = "Environmental variable",
    y = paste("Top", length(hm_taxa_levels), TAX_LEVEL)
  ) +
  theme_pub() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 8, face = "italic"),
    legend.position = "bottom",
    legend.key.width = unit(1.2, "cm"),
    plot.title = element_text(hjust = 0.5)
  )

print(p_rare)
print(p_alpha)
print(p_pcoa_sf)
print(p_bar_bio)
print(p_heatmap_bio)
