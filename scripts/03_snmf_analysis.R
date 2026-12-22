# Load the libraries
library("tidyverse")
library("LEA")
library("adegenet")
library("vcfR")
library("ggplot2")
library("M3C")
library("genepop")

# Set working directory
setwd("/work/lmicheli/projects/barringeri/")

# Load in .csv file containing specimens information.
specimens <- read.csv("barringeri_samples.csv")

# Read vcf
vcf_barringeri <- read.vcfR(file = "processes_vcfs/no_miss_thinned_all_samples.vcf.gz")

# get geno file
geno_file <- vcf2geno(input.file = "processes_vcfs/no_miss_thinned_all_samples.vcf.gz", output.file = "processes_vcfs/no_miss_thinned_all_samples.geno")

# run snmf
snmf_run_2_a1000 <- snmf(input.file = "processes_vcfs/no_miss_thinned_all_samples.geno", K = 1:10, alpha = 1000, entropy = TRUE, CPU = 25, repetitions = 100)
#plot to see what was the best K
plot(snmf_run_2_a1000, lwd =5, col ="red", pch=1, type="b") # best K equals 2.

# Get cross entropy values
ce1 = cross.entropy(snmf_run_2_a1000, K=1)
ce2 = cross.entropy(snmf_run_2_a1000, K=2)
ce3 = cross.entropy(snmf_run_2_a1000, K=3)
ce4 = cross.entropy(snmf_run_2_a1000, K=4)
ce5 = cross.entropy(snmf_run_2_a1000, K=5)
ce6 = cross.entropy(snmf_run_2_a1000, K=6)
ce7 = cross.entropy(snmf_run_2_a1000, K=7)
ce8 = cross.entropy(snmf_run_2_a1000, K=8)
ce9 = cross.entropy(snmf_run_2_a1000, K=9)
ce10 = cross.entropy(snmf_run_2_a1000, K=10)

# Calculate best run
best1 = which.min(ce1)
best2 = which.min(ce2) # Best K was 2, let's get the second run out of this one.
best3 = which.min(ce3)
best4 = which.min(ce4)
best5 = which.min(ce5)
best6 = which.min(ce6)
best7 = which.min(ce7)
best8 = which.min(ce8)
best9 = which.min(ce9)
best10 = which.min(ce10)

#Used further down to order barplots.
number <- c(1,2,3,4,5,6,7,8,9,11,12,13,14,15,16,17,18)

# Colors
my.colors2 = c("#245F7D", "#E6D58A") # For K = 2
my.colors3 = c("#245F7D","#E6D58A", "#F39C12") # For K = 3

# Read Q matrix outputted. Make the necessary formatting changes so R can read it.
alpha_1000_k2_run <- read.csv("processes_vcfs/alpha1000_k2_run_output.csv")
alpha_1000_k3_run <- read.csv("processes_vcfs/best_Q_matrix_a_1000_k3.csv")

# From now on, the script below outlines the code to plot the snmf results based on K = 3.
# To plot to K = 2, simply change the number next to the K, and adjust the color object used.

# Format to tibble
a_1000_q_matrix_k3_with_info <- alpha_1000_k3_run %>%
  as_tibble()%>%
  mutate(
    voucher=specimens$Voucher,
    AOE=specimens$AOE,
    LAT=specimens$lat,
    LON=specimens$long,
    N=number)
a_1000_q_matrix_k3_with_info

# Pivot it to long format
alpha_1000_k3_long <- a_1000_q_matrix_k3_with_info %>% 
  pivot_longer(cols=starts_with("K"), names_to="pop", values_to="q")
alpha_1000_k3_long

#Sorting of individuals based on ancestrality coefficients.
alpha_1000_k3_sorted <- alpha_1000_k3_long %>%
  group_by(N) %>%
  mutate(likely_assignment=pop[which.max(q)],
         assignment_prob=max(q)) %>%
  arrange(likely_assignment, assignment_prob)%>%
  ungroup()%>%
  mutate(N=forcats::fct_inorder(factor(N)))
alpha_1000_k3_sorted

# Plotting bar plots. For plotting K = 2. Change the color object and remove the K3 on the labels function on line 99.
alpha_1000_k3_sorted_plot <- alpha_1000_k3_sorted %>% 
  ggplot()+
  ggtitle("K=3, alpha=1000")+
  geom_col(aes(x=voucher,y=q,fill=pop))+
  scale_fill_manual(values=my.colors3, labels=c("K1","K2", "K3"))+
  labs(fill="K")+
  xlab("")+
  ylab("Ancestry coefficients")+
  theme_minimal()+
  theme(panel.spacing.x = unit(.7, "lines"),
        strip.background=element_rect(fill="transparent",color="black"),
        panel.background = element_blank(),
        panel.grid=element_blank(),
        axis.text.x = element_text(angle = 45, hjust=1, size=12)
  )
alpha_1000_k3_sorted_plot

ggsave(filename = paste0(output_prefix, ".pdf"), plot = alpha_1000_k3_sorted_plot, width = 8, height = 6, units = "in", device = cairo_pdf)

# End of the pipeline.