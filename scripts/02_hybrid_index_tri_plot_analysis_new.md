# Identify fixed differences between parental species

# 1. Establish some variables

project_dir="/work/lmicheli/projects/barringeri"
input_vcf="pbarringeri_filtered_no_miss.vcf.gz"
output_dir="${project_dir}/triangle_plot"

## Hold separate .txt files that contain the names of every parental sample
nigro_samples="${output_dir}/nigromaculata_samples.txt"
ery_samples="${output_dir}/erythroptera_samples.txt"

mkdir -p "$output_dir"

# 2. Create parental VCFs
nigro_vcf="${output_dir}/nigromaculata_parentals.vcf.gz"
ery_vcf="${output_dir}/erythroptera_parentals.vcf.gz"

## VCF containing only nigromaculata individuals
bcftools view \
    --samples-file "$nigro_samples" \
    --min-alleles 2 \
    --max-alleles 2 \
    --types snps \
    --output-type z \
    --output-file "$nigro_vcf" \
    "$input_vcf"

bcftools index --force --tbi "$nigro_vcf"

## VCF containing only erythroptera individuals
bcftools view \
    --samples-file "$ery_samples" \
    --min-alleles 2 \
    --max-alleles 2 \
    --types snps \
    --output-type z \
    --output-file "$ery_vcf" \
    "$input_vcf"

bcftools index --force --tbi "$ery_vcf"

# 3. Now we create REF-fixed and ALT-fixed sites for both parentals.
nigro_ref="${output_dir}/nigromaculata_fixed_REF.vcf.gz"
nigro_alt="${output_dir}/nigromaculata_fixed_ALT.vcf.gz"

ery_ref="${output_dir}/erythroptera_fixed_REF.vcf.gz"
ery_alt="${output_dir}/erythroptera_fixed_ALT.vcf.gz"

## Every nigromaculata individual is 0/0
bcftools view \
    --include "COUNT(GT='RR')=${n_nigro}" \
    --output-type z \
    --output-file "$nigro_ref" \
    "$nigro_vcf"

bcftools index --force --tbi "$nigro_ref"

## Every nigromaculata individual is 1/1
bcftools view \
    --include "COUNT(GT='AA')=${n_nigro}" \
    --output-type z \
    --output-file "$nigro_alt" \
    "$nigro_vcf"

bcftools index --force --tbi "$nigro_alt"

## Every erythroptera individual is 0/0
bcftools view \
    --include "COUNT(GT='RR')=${n_ery}" \
    --output-type z \
    --output-file "$ery_ref" \
    "$ery_vcf"

bcftools index --force --tbi "$ery_ref"

## Every erythroptera individual is 1/1
bcftools view \
    --include "COUNT(GT='AA')=${n_ery}" \
    --output-type z \
    --output-file "$ery_alt" \
    "$ery_vcf"

bcftools index --force --tbi "$ery_alt"

# 4. Identify the two kinds of fixed differences
nigro_ref_ery_alt="${output_dir}/nigro_REF_ery_ALT.vcf.gz"
nigro_alt_ery_ref="${output_dir}/nigro_ALT_ery_REF.vcf.gz"

## nigromaculata = REF; erythroptera = ALT
bcftools isec \
    --nfiles 2 \
    --write 1 \
    --output-type z \
    --output "$nigro_ref_ery_alt" \
    "$nigro_ref" \
    "$ery_alt"

bcftools index --force --tbi "$nigro_ref_ery_alt"

## nigromaculata = ALT; erythroptera = REF
bcftools isec \
    --nfiles 2 \
    --write 1 \
    --output-type z \
    --output "$nigro_alt_ery_ref" \
    "$nigro_alt" \
    "$ery_ref"

bcftools index --force --tbi "$nigro_alt_ery_ref"

# 5. Combine both diagnostic-site categories

diagnostic_sites="${output_dir}/fixed_differences_parentals.vcf.gz"

bcftools concat \
    --allow-overlaps \
    "$nigro_ref_ery_alt" \
    "$nigro_alt_ery_ref" \
    --output-type u |
    bcftools sort \
        --output-type z \
        --output-file "$diagnostic_sites"

bcftools index --force --tbi "$diagnostic_sites"

# 6. Extract diagnostic sites for all 17 samples
all_samples_diagnostic="${output_dir}/fixed_differences_all_samples.vcf.gz"

bcftools view \
    --regions-file "$diagnostic_sites" \
    --output-type z \
    --output-file "$all_samples_diagnostic" \
    "$input_vcf"

bcftools index --force --tbi "$all_samples_diagnostic"

# Now, we load the data into R to obtain the triangle plot
module load r

## Kick start r into cluster.
r

## Load in libaries
library(vcfR)
library(triangulaR)
library(ggplot2)
library(ggrepel)

## Set working directory
setwd("/work/lmicheli/projects/barringeri")

## Read our vcf
vcf <- read.vcfR("/work/lmicheli/projects/barringeri/triangle_plot/fixed_differences_all_samples.vcf.gz, verbose = FALSE")

## Create matrix with our samples names
vcf_samples <- colnames(vcf@gt)[-1]

# Create vector with only nigromaculata
nigromaculata_samples <- c(
  "PnigromaculataA2347",
  "PnigromaculataA31909",
  "PnigromaculataA7928",
  "PnigromaculataB27414",
  "PnigromaculataB27920",
  "PnigromaculataB78857",
  "PnigromaculataB97705",
  "PnigromaculataB99048"
)

## Create vector with only erythroptera
erythroptera_samples <- c(
  "PerythropteraA12594",
  "PerythropteraA13426",
  "PerythropteraA27728",
  "PerythropteraA31272",
  "PerythropteraA32302",
  "PerythropteraB42719",
  "PerythropteraB4800",
  "PerythropteraB98254"
)
## Create the barringeri vector
barringeri_sample <- "Phlegopsis_barringeri_ANSP162675_ACTTGTGACG-GGAGCTTGTG_L006001"

## Create our dataframe that selects our samples based on the vectors we just did.
popmap <- data.frame(
  id = vcf_samples,
  pop = ifelse(
    vcf_samples %in% erythroptera_samples,
    "erythroptera",
    ifelse(
      vcf_samples %in% nigromaculata_samples,
      "nigromaculata",
      ifelse(
        vcf_samples == barringeri_sample,
        "barringeri",
        NA_character_
      )
    )
  ),
  stringsAsFactors = FALSE
)

## Validate it
print(popmap)

## Run hybrid index analysis
hi_het <- hybridIndex(vcfR = vcf, pm = popmap, p1 = "erythroptera", p2= "nigromaculata")

## Look at results
print(hi_het)

# Let's create our triangle plot

## Establish the colors we are using in the ms.
plot_colors <- c(
  erythroptera = "#E6D58A",
  nigromaculata = "#245F7D",
  barringeri = "#D73027"
)

## run ggplot2
tri_plot <- ggplot(hi_het, aes(hybrid.index, heterozygosity)) +
  annotate("path", x = c(0, 0.5, 1, 0), y = c(0, 1, 0, 0),
           linewidth = 0.9) +
  stat_function(fun = function(x) 2 * x * (1 - x), xlim = c(0, 1),
                colour = "grey50", linetype = "dashed") +
  geom_point(data = subset(hi_het, pop == "erythroptera"),
             shape = 22, size = 5, fill = "#E6D58A", colour = "black") +
  geom_point(data = subset(hi_het, pop == "nigromaculata"),
             shape = 21, size = 5, fill = "#245F7D", colour = "black") +
  geom_text(data = subset(hi_het, pop == "barringeri"),
            label = "\u2605", size = 9, colour = "#D73027") +
  scale_x_continuous(breaks = seq(0, 1, 0.25), labels = function(x) sprintf("%.2f", x)) +
  scale_y_continuous(breaks = seq(0, 1, 0.25), labels = function(y) sprintf("%.2f", y)) +
  coord_cartesian(xlim = c(-0.03, 1.03), ylim = c(-0.03, 1.08),
                  expand = FALSE) +
  labs(x = "Hybrid index", y = "Interclass heterozygosity") +
  theme_classic(base_size = 18) +
  theme(aspect.ratio = 0.95)

## Save it and export it:
ggsave(
  file.path("/work/lmicheli/projects/barringeri/triangle_plt", "triangle_plot_final.pdf"),
  tri_plot,
  width = 24,
  height = 11
)

# Finally, check for number of SNPs and depth. in the final hybrid-index input
AIM_VCF="/work/lmicheli/projects/barringeri/triangle_plot/fixed_differences_all_samples.vcf.gz"

vcftools --gzvcf "$AIM_VCF" --depth --out hybrid_index_final

# End of pipeline