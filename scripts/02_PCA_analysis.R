# MAKE PCA PLOT

# Loading libraries
library(vcfR)
library(adegenet)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tibble)

setwd("/work/lmicheli/projects/barringeri/")

# Plotting barringeri project results:
taxon_colors <- c(
  "P. nigromaculata"     = "#245F7D",
  "P. e. erythroptera"   = "#E6D58A",
  "P. e. ustulata"       = "#F39C12",
  "P. barringeri"        = "#D73027"
)

ancestry_colors_k2 <- c(
  "P. nigromaculata ancestry" = "#245F7D",
  "P. erythroptera ancestry"   = "#E6D58A"
)

ancestry_colors_k3 <- c(
  "P. nigromaculata ancestry"   = "#245F7D",
  "P. e. erythroptera ancestry" = "#E6D58A",
  "P. e. ustulata ancestry"     = "#F39C12"
)

## Update these paths
vcf_file <- "/work/lmicheli/projects/barringeri/no_miss_thinned_all_samples.vcf.gz" # Load thinned vcf with no missing data
metadata_file <- "/work/lmicheli/projects/barringeri/barringeri_samples.csv" # Load our metadata containing a csv that matches the order of the rows of the vcf.

## Output prefix
output_prefix <- "/work/lmicheli/projects/barringeri/figures"

## Metadata column containing VCF sample names
sample_column <- "Voucher"

## Metadata column containing taxon assignments
taxon_column <- "Taxon"

## Exact sample name of the holotype in the VCF
hybrid_sample <- "Pbarringeri"

## Read VCF and metadata
vcf_barringeri <- read.vcfR(vcf_file, verbose = TRUE)

sample_info <- read.csv(metadata_file, stringsAsFactors = FALSE, check.names = FALSE)

## Convert VCF to a genlight object
barringeri_genlight <- vcfR2genlight(vcf_barringeri)

## Run PCA
PCA_barringeri <- glPca(barringeri_genlight, nf = 3, center = TRUE, scale = FALSE)

## Calculate variance
eigenvalues <- PCA_barringeri$eig

variance_percent <- 100 * eigenvalues / sum(eigenvalues)
variance_percent <- round(variance_percent, 2)

# Construct plotting dataframe
PCA_scores <- as_tibble(PCA_barringeri$scores, rownames = "individuals")

PCA_with_info <- PCA_scores %>%
  left_join(sample_info, by = "individuals") %>%
  mutate(Taxon = factor(Taxon, levels = c(
        "P. nigromaculata", "P. e. erythroptera", "P. e. ustulata", "P. barringeri"
      )
    ),
    point_size = if_else(individuals == hybrid_sample, 5.5, 4.2),
    hybrid_label = if_else(individuals == hybrid_sample, "P. barringeri", NA_character_))

# Produce the PCA plot
PCA_plot <- ggplot(PCA_with_info, aes(
    x = PC1, y = PC2, fill = Taxon, shape = Taxon)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey85") +
  geom_vline(xintercept = 0, linewidth = 0.3, color = "grey85") +
  geom_point(aes(size = point_size), color = "black", stroke = 0.65) +
  geom_text_repel(aes(label = hybrid_label),
    size = 4.2,
    fontface = "italic",
    box.padding = 0.5,
    point.padding = 0.5,
    min.segment.length = 0,
    segment.color = "grey40",
    seed = 123,
    na.rm = TRUE,
    show.legend = FALSE) +
  scale_fill_manual(name = NULL, values = taxon_colors, drop = FALSE) +
  scale_shape_manual(name = NULL, values = taxon_shapes, drop = FALSE) +
  scale_size_identity() +
  labs(x = paste0("PC1 (", variance_percent[1], "%)"),
    y = paste0("PC2 (", variance_percent[2], "%)")) +
  theme_classic(base_size = 15) +
  theme(axis.title = element_text(size = 15, color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.line = element_line(linewidth = 0.6, color = "black"),
    legend.position = "right",
    legend.text = element_text(size = 12, face = "italic"),
    plot.margin = margin(10, 20, 10, 10))

print(PCA_plot)

## Export plot
ggsave(filename = paste0(output_prefix, ".pdf"), plot = PCA_plot, width = 8, height = 6, units = "in", device = cairo_pdf)
