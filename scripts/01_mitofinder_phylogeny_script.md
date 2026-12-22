# Below, you can find instructions on how we downloaded and ran MitoFinder v1.4.2 on our reads.
# It is important to establish that mitofinder is run best on an array script. 
# The configuration has to follow a few steps before all the results can be recovered. And the coding might change depending on the name pattern of the reads.

# Download the singularity container from the official repository outside of the slurm script.
singularity pull --arch amd64 library://remiallio/default/mitofinder:v1.4.2

# Because we ran this via a SLURM batch job. Simply copy and paste the scripts below in a .slurm file.
nano run_mitofinder.slurm

# Paste the code below in the newly created slurm file.
#!/bin/bash

#SBATCH --job-name=mitofinder
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=25
#SBATCH --mem=72G
#SBATCH --time=5-00:00:00
#SBATCH --output=mitofinder_%A_%a.out
#SBATCH --error=mitofinder_%A_%a.err

# State some variables to feed into the command.
SIF="../mitofinder_v1.4.2.sif"
FASTQ_DIR="/work/projects/data/reads"
R1_FILES=("$FASTQ_DIR"/*R1.fastq.gz)
REFERENCE="../PhlNig_v1_final_mitogenome.gb"
OUTROOT="../work/projects/barringeri/mitofinder"
THREADS=25
MEMORY_GB=64
GENETIC_CODE=2
N=${#R1_FILES[@]}

# Assign forward reads to the current SLURM array task
r1="${R1_FILES[$((SLURM_ARRAY_TASK_ID - 1))]}"
# Identify the corresponding reverse reads
r2="${r1%_R1.fastq.gz}_R2.fastq.gz"
# Extract the sample name
sample=$(basename "$r1" _R1.fastq.gz)

# In our case, we had to load a module to run it
module load singularity

# Create a directory for each sample
mkdir -p "$OUTROOT/$sample"
cd "$OUTROOT/$sample"

# Execution command of mitofinder.
singularity run --bind "$FASTQ_DIR" --bind "$(dirname $REFERENCE")" "$SIF" --metaspades -j "$sample" -1 "$r1" -2 -r"$r2" "$REFERENCE" -o "$GENETIC_CODE" -p "$THREADS" -m "$MEMORY_GB"

# Run mitofinder as a batch job.
sbatch --array=1-16 run_mitofinder.slurm

# After the job finishes. Run this script below to test if the run recovered all 15 genes.
grep -E '15 genes' *.log | perl -pe 's/.*WARNING.*//g; s/^\n//g'

# Create a new directory to retain the results:
mkdir -p final_alignment

# Run find through a pipe to fetch the final alignments.
find . -maxdepth 2 -type f -name "*.input" \
    -printf '%f\n' | sed 's/\.input$//' | \
    parallel 'find {} -type f -name "*_final_genes_NT.fasta" -exec cp -t final_alignment/ \+'

# Makes a match (hiding the files it belongs to) of every fasta file | replaces >.* with nothing | sorts | retains uniques | runs a big parallel line. essentially, it makes fasta files for each gene containing all the samples.
grep -h \> *.fasta | perl -pe 's/>.*@//g' | sort | uniq | parallel "grep -h -A1 {} *.fasta | perl -pe 's/--\n//g; s/@.*//g' > final_alignment/{}.fasta"

# Run blast across every fasta file to make sure the mtDNA data recovered by mitofinder is consistent with our species.
mkdir -p blast_results

# Because previous studies have ND2 sequences more abundantly, let's run blast at only this gene.
blastn -remote \
    -query ND2.fasta \
    -db nt \
    -evalue 1e-10 \
    -max_target_seqs 5 \
    -max_hsps 1 \
    -outfmt '6 qseqid saccver sscinames staxids pident length qlen qcovs evalue bitscore stitle' \
    > blast_by_gene/ND2_remote_blast.tsv &&
head -n 5 blast_by_gene/ND2_remote_blast_2.tsv

# Confirms that every samples has matched with it's respective species.

# Run mafft aligning every gene.
ls *.fasta | parallel mafft "{} > {}_aligned.fas"

# Run AMAS to concatenate every gene alignment into a single mitogenome
python3 AMAS.py concat -i *_.aligned.fasta -f fasta -d dna -c 8 -t concat_out.fas
# Load in the IQtree3 module
module load IQtree3

# Run IQtree3
iqtree3 -s concat_out.fas -m MFP -T 20 -b 100 -o 

# End of the script.