# Raw and filtered handling pipeline. This pipeline's goal was to reach a single VCF file containing all of the samples so it can be used for population structure analyses. Further downstream, the filtered VCF (unthinned)

# State our raw vcf as a variable
RAW_VCF="../pbarringeri_dec_2025_raw.vcf.gz"

## Activate my conda env
conda activate genomic_utils

## Index the raw VCF
bcftools index $RAW_VCF

## Calculate number of SNPs | total was 52,090,376
bcftools view -v snps $RAW_VCF | grep -v -c '^#'

## Inspect mean depth and missingness of the raw snparcher output
vcftools --gzvcf $RAW_VCF --depth
vcftools --gzvcf $RAW_VCF --missing-indv

## Filtering step. Removing missing data.
vcftools --gzvcf $RAW_VCF \
    --remove-filtered FS_SOR_filter \
    --remove-filtered MQ_filter \
    --remove-filtered RPRS_filter \
    --remove-indels \
    --minQ 30 \
    -- minDP 5 \
    --maxDP 50 \
    --minGQ 20 \
    --mac 1 \
    --min-alleles 2 \
    --max-alleles 2 \
    --max-missing 1.0 \
    --recode \
    -Oz \
    -o ../filtered_datasets/pbarringeri_filtered_no_miss

## Get the variable right
FIL_VCF=pbarringeri_filtered_no_miss.recode.vcf.gz

bcftools index --force --tbi "$FIL_VCF"

## Then we calculate the number of SNPs for the filtered VCF, assess depth, and confirm missing data was removed. | total was 15,924,835 biallelic snps
bcftools view -v snps $FIL_VCF | grep -v -c '^#'
vcftools --gzvcf $FIL_VCF --depth
vcftools --gzvcf $FIL_VCF --missing-indv

## Thinning vcf so we can use this dataset for population structure analyses.
THIN="no_miss_thinned_all_samples.recode.vcf.gz"

vcftools --gzvcf $FIL_VCF --thin 10000 --recode --mac 1 --out $THIN

## Count SNPs and inspect depth
bcftools view -v snps $THIN | grep -v -c '^#'
vcftools --gzvcf $THIN --depth

## End of the pipeline. Matrices are ready to be processed.