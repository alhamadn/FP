# =============================================================================
# 01_phyloseq_explore.R
# Phyloseq/ggplot2 exploration of nf-core/ampliseq output (real3 dataset).
# Sections: load packages, theme, load & align, 4 figures
# (rarefaction, alpha diversity, PCoA, Order-rank barplot).
# =============================================================================

library(phyloseq)
library(readxl)
library(ggplot2)
library(dplyr)
library(tidyr)
library(vegan)
library(ggrepel)
library(RColorBrewer)
library(patchwork)

# Single switch for the taxonomic rank used in the barplot
TAX_LEVEL <- "Order"

# Uncomment when running on Mac (local real3 run):
# setwd("/Users/FreshAir/Desktop/real3")

# ---- Shared publication theme ----
theme_pub <- function(base_size = 10, base_family = "sans") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      axis.line      = element_line(color = "black", linewidth = 0.4),
      axis.ticks     = element_line(color = "black", linewidth = 0.4),
      axis.text      = element_text(color = "black", size = rel(0.9)),
      axis.title     = element_text(color = "black", size = rel(1)),
      panel.grid     = element_blank(),
      panel.border   = element_blank(),
      legend.key     = element_blank(),
      legend.background = element_blank(),
      legend.title   = element_text(size = rel(0.9), face = "bold"),
      legend.text    = element_text(size = rel(0.8)),
      strip.background = element_blank(),
      strip.text     = element_text(size = rel(0.9), face = "bold"),
      plot.title     = element_text(size = rel(1.2), face = "bold", hjust = 0)
    )
}

# ---- Sample-type palette and order ----
type_order <- c("Control", "Margin Material", "Cryoconite", "Snow Pit",
                "Shallow Core", "Elevation Transect", "Soil", "Summit Core 2003")
col_pal_8 <- c("#E41A1C","#2E8B57","#6A3D9A","#377EB8",
               "#FF7F00","#FDBF6F","#A65628","#999999")
names(col_pal_8) <- type_order

# Controls to exclude (field/lab blanks)
exclude_samples <- gsub("\\.", "_", c(
  "Air.Clean_S446_L001", "Air.Cold_S437_L001", "ArtificalIce_S428_L001",
  "Blank_S419_L001", "D0.25.control_S440_L001", "D1.0.control_S414_L001",
  "D1.5.control_S388_L001", "D10.5.control_S430_L001",
  "D4.5.control_S420_L001", "D6.4.control_S447_L001"))

# =============================================================================
# Load & align
# =============================================================================
phy_raw <- readRDS("dada2_phyloseq.rds")

q_meta <- as.data.frame(read_excel("quelccaya_metadata.xlsx"),
                        stringsAsFactors = FALSE)

idx   <- match(gsub("\\.", "_", sample_names(phy_raw)),
               gsub("\\.", "_", q_meta[["18_sample_id"]]))
keep  <- which(!is.na(idx))

phy_aligned <- prune_samples(sample_names(phy_raw)[keep], phy_raw)
meta_al <- q_meta[idx[keep], , drop = FALSE]
rownames(meta_al) <- sample_names(phy_aligned)
sample_data(phy_aligned) <- sample_data(meta_al)

# Drop controls
phy_final <- subset_samples(phy_aligned,
  !(gsub("\\.", "_", sample_names(phy_aligned)) %in% exclude_samples))

# Remove mitochondria/plastids
tax_df <- as.data.frame(tax_table(phy_final), stringsAsFactors = FALSE)
has_org <- rowSums(sapply(tax_df, function(col)
  grepl(":mito|:plas", as.character(col), ignore.case = TRUE))) > 0
phy_final <- prune_taxa(!has_org, phy_final)

# =============================================================================
# Rarefy to minimum sample depth
# =============================================================================
RAREFY_DEPTH <- min(sample_sums(phy_final))
phy_rare <- rarefy_even_depth(phy_final,
  sample.size = RAREFY_DEPTH, rngseed = 123, replace = FALSE, verbose = FALSE)

# =============================================================================
# Figure 1: rarefaction curves
# =============================================================================
otu_r <- as.matrix(otu_table(phy_rare))
if (!taxa_are_rows(phy_rare)) otu_r <- t(otu_r)

depths <- unique(c(seq(500, RAREFY_DEPTH, length.out = 25), RAREFY_DEPTH))
rare_df <- bind_rows(lapply(colnames(otu_r), function(s) {
  data.frame(Reads = depths,
             Species = as.numeric(vegan::rarefy(matrix(otu_r[, s], nrow = 1),
                                                sample = depths)),
             Sample = s)
}))
rare_df$Type <- sample_data(phy_rare)[rare_df$Sample, "Type"]

p_rare <- ggplot(rare_df, aes(Reads, Species, group = Sample, colour = Type)) +
  geom_line(alpha = 0.65) +
  scale_colour_manual(values = col_pal_8) +
  labs(title = "Rarefaction curves", x = "Reads", y = "ASVs") +
  theme_pub() + theme(legend.position = "bottom")
print(p_rare)

# =============================================================================
# Figure 2: alpha diversity (Observed richness, Pielou evenness)
# =============================================================================
rich <- estimate_richness(phy_rare, measures = "Observed")
shan <- vegan::diversity(t(otu_r), index = "shannon")
piel <- ifelse(rich$Observed > 1, shan / log(rich$Observed), 0)

alpha_long <- data.frame(
  Sample = sample_names(phy_rare),
  Type   = sample_data(phy_rare)$Type,
  Richness = rich$Observed,
  Pielou   = piel
) %>%
  pivot_longer(c(Richness, Pielou), names_to = "Metric", values_to = "Value")

p_alpha <- ggplot(alpha_long, aes(Type, Value, fill = Type)) +
  geom_boxplot(alpha = 0.8) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.5) +
  facet_wrap(~ Metric, scales = "free_y") +
  scale_fill_manual(values = col_pal_8) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
print(p_alpha)

# =============================================================================
# Figure 3: Bray-Curtis PCoA (Snow Pit vs Shallow Core)
# =============================================================================
phy_sf <- subset_samples(phy_final, Type %in% c("Snow Pit", "Shallow Core"))
ord <- ordinate(phy_sf, method = "PCoA", distance = "bray")

coords <- data.frame(
  Axis.1 = ord$vectors[, 1],
  Axis.2 = ord$vectors[, 2],
  Type   = sample_data(phy_sf)$Type
)

p_pcoa <- ggplot(coords, aes(Axis.1, Axis.2, color = Type, shape = Type)) +
  geom_point(size = 3, alpha = 0.85) +
  stat_ellipse(level = 0.95, linetype = "dashed") +
  scale_color_manual(values = col_pal_8[c("Snow Pit", "Shallow Core")]) +
  labs(title = "Bray-Curtis PCoA (Snow Pit vs Shallow Core)",
       x = "PCoA 1", y = "PCoA 2") +
  theme_pub()
print(p_pcoa)

# =============================================================================
# Figure 4: Order-rank taxonomic barplot (top-15 + Other + Unassigned)
# =============================================================================
df_tax <- psmelt(tax_glom(phy_final, taxrank = TAX_LEVEL, NArm = FALSE))

df_tax <- df_tax %>%
  group_by(Sample) %>%
  mutate(RelAbund = Abundance / sum(Abundance, na.rm = TRUE)) %>%
  ungroup()

df_tax$Taxon <- as.character(df_tax[[TAX_LEVEL]])
df_tax$Taxon[is.na(df_tax$Taxon) | df_tax$Taxon == ""] <- "Unassigned"

top15 <- df_tax %>%
  filter(Taxon != "Unassigned") %>%
  group_by(Taxon) %>%
  summarise(m = mean(RelAbund), .groups = "drop") %>%
  arrange(desc(m)) %>%
  slice_head(n = 15) %>%
  pull(Taxon)

df_tax$Taxon <- ifelse(df_tax$Taxon %in% top15 | df_tax$Taxon == "Unassigned",
                       df_tax$Taxon, "Other")

pal_tax <- c(colorRampPalette(brewer.pal(12, "Paired"))(length(top15)),
             Other = "#404040", Unassigned = "#CCCCCC")

p_tax <- ggplot(df_tax, aes(Sample, RelAbund, fill = Taxon)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_fill_manual(values = pal_tax) +
  labs(title = paste0(TAX_LEVEL, "-level composition (top-15)"),
       x = NULL, y = "Relative abundance", fill = TAX_LEVEL) +
  theme_pub() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
        legend.position = "bottom")
print(p_tax)