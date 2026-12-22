# In the ../snparcher-1.0/workflow folder, there is a Snakemake file that states many .smk files inside the rules directories that outlies the basic analysis in the workflow. Below, you may found an explanation of the basic files included in the script, and does the code do.

## Read the Snakefile. Let's see what each part of the script does.
nano Snakefile

### Load the shared rules
configfile:"config/config.yaml" ### Explanation of our settings further down below.
include: "rules/common.smk" ### This rule reads the sample sheet and defines helpers for finding inputs and selecting workflow outputs
include: "rules/sumstats.smk" ### Combines read-filtering and alignment statistics into a per-sample summary table.
include: "rules/fastq.smk" ### Obtains paired-end reads as needed and trims and filters them with fastp.
include: "rules/reference.smk" ### Prepares the reference FASTA, indexes, and sequence dictionary for alignment and variant calling.
include: "rules/mappability.smk" ### Uses GenMap to identify uniquely mappable reference regions and writes them to a BED file.

### Set up and clean curl redirect behavior
setup_curlrc()
onerror: cleanup_curlrc()
onsuccess: cleanup_curlrc()

### Choose a caller and decide whether to scatter GATK jobs
if config['sentieon']:
    include: "rules/sentieon.smk"
else:
    include: "rules/fastq2bam.smk"
    if config['intervals']:
        include: "rules/bam2vcf_gatk_intervals.smk"
        include: "rules/intervals.smk"
    else:
        include: "rules/bam2vcf_gatk.smk"

### Decide how to construct the callable-sites BED files
if config['cov_filter']:
    include: "rules/cov_filter.smk"

### Import optional modules
module qc:
    snakefile:
        "modules/qc/Snakefile"
    config:
        config

use rule * from qc as qc_*

### Choose the default targets
rule all:
    input:
        get_output()
    default_target: True

## Now let's go through the explanation of the config file:
### Variables that needed to be changed and were used throughout the study.
samples:"../snparcher/snparcher-1.0/barringeri_samples.csv"
final_prefix:"pbarringeri_dec_2025_raw"
intervals: True
sentieon: False
sentieon_lic:""
remote_reads:False
bigtmp:"../snparcher/snparcher-1.0/tmp_barringeri_snparcher"
cov_filter: True
generate_trackhub: False
trackhub_email: ""
mark_duplicates: True
sort_reads: False

### Set reference genome here if you would like to use the same reference for all samples in the sample sheet. See docs for more info.
refGenome: PhlNig_v1_renamed_nomtDNA.fasta.masked
refPath:/ddnA/work/lmicheli/projects/phlegopsis_chapter/phlegopsis_raw_data/ref_genome_masked/

### Interval approach options, only applicable if interval setting is True.
minNmer: 100 # the minimum Nmer used to split up the genome; e.g. a value of 200 means only Nmers 200 or greater are used to define the boundaries of intervals. The minimum is 50.
num_gvcf_intervals: 50 # The maximum number of intervals to create for GVCF generation. Note: the actual number of intervals may be less than the specified value if the reference ge$
db_scatter_factor: 0.15 # Scatter factor for calculating number of intervals to create for genomics db generation. (scatter_factor * num_samples * num_gvcf_intervals) gives us numbe$
ploidy: 2 # Ploidy for HaplotypeCaller and Sentieon Haplotyper

### Coverage options
### default pipeline is optimized for low coverage data - if using high coverage data (> 10x) uncomment high coverage options and comment out low coverage options

### low coverage options (< 10x). Since we are using high-coverage sequencing, we commented out these options.
#### minP: 1
#### minD: 1

### high coverage options (> 10x)
minP: 2
minD: 4

het_prior: 0.005 #prior probabilty of heterozygous site; changes likelihood of a site being called non-ref, but not genotype likelihoods

### callable sites bed file options ##
mappability_min: 1 #regions of the genome with mappability less than this will be removed from callable sites bed file
mappability_k: 150 #the kmer used to compute mappability with genmap; you should not need to change this except in special cases

### this ignores small regions of abberatant coverage/mappability as often these are just below the threshold
### to do strict filtering, set to 0
mappability_merge: 100 #merge passing mappability regions separated by this or fewer bp into a single region
cov_merge: 100 #merge passing coverage regions separate by this or fewer bp into a single region

### QC options
nClusters: 3
GoogleAPIKey:
min_depth: 2

### Filtering options, these settings were set up this way so as to keep filtering options more flexible before more downstream analyses.
contig_size: 10000 # snps on contigs this size or smaller will be filtered from the final clean vcfs. Set to 0 to disable.
maf: 0 #snps with MAF below this value will be filtered from the final clean vcfs. Set to 0 to disable.
missingness: 1 #snps with missingness greater than this value will be filtered from the final clean vcfs. Set to 1 to disable.
scaffolds_to_exclude: "" #comma separated, no spaces list of scaffolds to exclude from final clean vcfs. Set to blank to disable.

### Coverage thresholds: Overall, we opted to go for this default setting, and permissive initial call given that we had overall high coverage across all our samples.
cov_threshold_lower: 1 # lower bound of 1 x mean depth (which was around 20x).
cov_threshold_upper: 10000 # upper bound of 10,000 x mean depth.

### Finally, use the conda option to give snparcher a prefix from where the miniforge was saved.
conda:
  conda_prefix: "/work/lmicheli/miniforge3"

## SLURM config file:
### This goes into slurm folder.
executor: slurm
use-conda: True
jobs: 100 # Have up to N jobs submitted at any given time
latency-wait: 100 # Wait N seconds for output files due to latency
retries: 0 # Retry jobs N times.

### These resources will be applied to all rules. Can be overriden on a per-rule basis below.
default-resources:
  mem_mb: attempt * 4000
  mem_mb_reduced: (attempt * 4000) * 0.9 # Mem allocated to java for GATK rules (tries to prevent OOM errors)
  slurm_partition: "single"
  slurm_account: "hpc_thomlab03" # Same as sbatch -A. Not all clusters use this.
  runtime: 2160 # In minutes

set-resources:
  bam2gvcf: # HaplotypeCaller
    mem_mb: attempt * 8000
    mem_mb_reduced: (attempt * 8000) * 0.9 # Mem allocated to java (tries to prevent OOM errors)
    slurm_partition: "single"
    slurm_account: "hpc_thomlab03" # Same as sbatch -A. Not all clusters use this.
    runtime: 2160
    cpus_per_task:2

  bwa_map:
    mem_mb: attempt * 64000
    mem_mb_reduced: (attempt * 64000) * 0.9 # Mem allocated to java (tries to prevent OOM errors)
    slurm_partition: "single"
    slurm_account: "hpc_thomlab03" # Same as sbatch -A. Not all clusters use this.
    runtime: 2160
    cpus_per_task: 16
genmap:
    mem_mb: attempt * 64000
    mem_mb_reduced: (attempt * 64000) * 0.9 # Mem allocated to java (tries to prevent OOM errors)
    slurm_partition: "single"
    slurm_account: "hpc_thomlab03" # Same as sbatch -A. Not all clusters use this.
    runtime: 2160
    cpus_per_task: 16
  get_fastq_pe:
    mem_mb: attempt * 64000
    mem_mb_reduced: (attempt * 64000) * 0.9 # Mem allocated to java (tries to prevent OOM errors)
    slurm_partition: "single"
    slurm_account: "hpc_thomlab03" # Same as sbatch -A. Not all clusters use this.
    runtime: 2160
    cpus_per_task: 16
  fastp:
    mem_mb: attempt * 64000
    mem_mb_reduced: (attempt * 64000) * 0.9 # Mem allocated to java (tries to prevent OOM errors)
    slurm_partition: "single"
    slurm_account: "hpc_thomlab03" # Same as sbatch -A. Not all clusters use this.
    runtime: 2160
    cpus_per_task: 16
 dedup:
    mem_mb: attempt * 64000
    mem_mb_reduced: (attempt * 64000) * 0.9 # Mem allocated to java (tries to prevent OOM errors)
    slurm_partition: "single"
    slurm_account: "hpc_thomlab03" # Same as sbatch -A. Not all clusters use this.
    runtime: 2160
    cpus_per_task: 16
  gvcf2DB:
    mem_mb: attempt * 128000
    mem_mb_reduced: (attempt * 128000) * 0.9 # Mem allocated to java (tries to prevent OOM errors)
    slurm_partition: "single"
    slurm_account: "hpc_thomlab03" # Same as sbatch -A. Not all clusters use this.
    runtime: 2160
    cpus_per_task: 2
  DB2vcf_allsites:
    mem_mb: attempt * 128000
    mem_mb_reduced: (attempt * 256000) * 0.9 # Mem allocated to java (tries to prevent OOM errors)
    slurm_partition: "single"
    slurm_account: "hpc_thomlab03" # Same as sbatch -A. Not all clusters use this.
    runtime: 2160
    cpus_per_task: 2
  filterVcfs:
    mem_mb: attempt * 8000
    mem_mb_reduced: (attempt * 8000) * 0.9 # Mem allocated to java (tries to prevent OOM errors)
    slurm_partition: "single"
    slurm_account: "hpc_thomlab03" # Same as sbatch -A. Not all clusters use this.
    runtime: 2160
    cpus_per_task: 2
  sort_gatherVcfs:
    mem_mb: attempt * 8000
    mem_mb_reduced: (attempt * 8000) * 0.9 # Mem allocated to java (tries to prevent OOM errors)
    slurm_partition: "single"
    slurm_account: "hpc_thomlab03" # Same as sbatch -A. Not all clusters use this.
    runtime: 2160
    cpus_per_task: 2
  compute_d4:
    mem_mb: attempt * 64000
    mem_mb_reduced: (attempt * 64000) * 0.9 # Mem allocated to java (tries to prevent OOM errors)
    slurm_partition: "single"
    slurm_account: "hpc_thomlab03" # Same as sbatch -A. Not all clusters use this.
    runtime: 2160
    cpus_per_task: 16

### Control number of threads each rule will use.
set-threads:
  #### Reference Genome Processing. Does NOT use more than 1 thread.
  download_reference: 1
  index_reference: 1
  #### Interval Generation. Does NOT use more than 1 thread.
  format_interval_list: 1
  create_gvcf_intervals: 1
  create_db_intervals: 1
  picard_intervals: 1
  #### Mappability
  genmap: 16 # Can use more than 1 thread
  mappability_bed: 1 # Does NOT use more than 1 thread
  #### Fastq Processing. Can use more than 1 thread.
  get_fastq_pe: 16
    fastp: 16
  #### Alignment. Can use more than 1 thread, except merge_bams.
  bwa_map: 16
  dedup: 16
  merge_bams: 1 # Does NOT use more than 1 thread.
  #### GVCF 
  bam2gvcf: 2 # Should be run with no more than 2 threads.
  concat_gvcfs: 1 # Does NOT use more than 1 thread.
  bcftools_norm: 1 # Does NOT use more than 1 thread.
  create_db_mapfile: 1 # Does NOT use more than 1 thread.
  gvcf2DB: 2 # Should be run with no more than 2 threads.
  #### VCF
  DB2vcf_allsites: 2 # Should be run with no more than 2 threads.
  filterVcfs: 2 # Should be run with no more than 2 threads.
  sort_gatherVcfs: 2 # Should be run with no more than 2 threads.
  #### Callable Bed
  compute_d4: 16 # Can use more than 1 thread
  create_cov_bed: 1 # Does NOT use more than 1 thread.
  merge_d4: 1 # Does NOT use more than 1 thread.
  #### Summary Stats Does NOT use more than 1 thread.
  bam_sumstats: 1
  collect_covstats: 1
  collect_fastp_stats: 1
  collect_sumstats: 1
  #### QC Module Does NOT use more than 1 thread.
  qc_admixture: 1
  qc_check_fai: 1
  qc_generate_coords_file: 1
  qc_plink: 1
  qc_qc_plots: 1
  qc_setup_admixture: 1
  qc_subsample_snps: 1
  qc_vcftools_individuals: 1
  #### MK Module Does NOT use more than 1 thread.
  mk_degenotate: 1
  mk_prep_genome: 1
  mk_split_samples: 1
  #### Postprocess Module Does NOT use more than 1 thread.
  postprocess_strict_filter: 1
  postprocess_basic_filter: 1
  postprocess_filter_individuals: 1
  postprocess_subset_indels: 1
  postprocess_subset_snps: 1
  postprocess_update_bed: 1
  #### Trackhub Module Does NOT use more than 1 thread.
  trackhub_bcftools_depth: 1
  trackhub_bedgraph_to_bigwig: 1
  trackhub_calc_pi: 1
  trackhub_calc_snpden: 1
  trackhub_calc_tajima: 1
  trackhub_chrom_sizes: 1
  trackhub_convert_to_bedgraph: 1
  trackhub_strip_vcf: 1
  trackhub_vcftools_freq: 1
  trackhub_write_hub_files: 1
