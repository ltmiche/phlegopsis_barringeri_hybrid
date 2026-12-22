# Running snparcher in the smike HPC cluster

### First, download miniforge3
wget https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh

### Then run the .sh file with bash top install miniforge3
bash ../Miniforge3-Linux-x86_64.sh

### Then, download snparcher with conda-forge and bioconda repositories, creating the snparcher environment
conda create -c conda-forge -c bioconda -n snparcher "snakemake>=8" "python==3.11.4"

### Activate the environment
conda activate snparcher

### Set up config files.
cd ../snparcher-1.0/config

# Below, set the variables you need to change. Make sure to fill the entries correctly as per the instructions.
nano config.yaml

# Then, set the config for running snparcher on SLURM.
cd ../snparcher-1.0/workflow-profiles/default

# Set up processing, runtime and memory requirements
nano config.yaml

# Run snparcher. For this, we ran on tmux to keep track of the run
tmux new -s snparcher_barringeri # give whatever name you want
conda activate snparcher
snakemake -s ../snparcher-1.0/workflow/Snakefile -d ../snparcher-1.0 --workflow-profile ../snparcher-1.0/workflow-profiles/default

# In case the run is incomplete, which can be common due to memory issues, run it again with --rerun-incomplete
snakemake -s ../snparcher-1.0/workflow/Snakefile -d ../snparcher-1.0 --workflow-profile ../snparcher-1.0/workflow-profiles/default --rerun-incomplete

# Keep running until the run is done. Since we don't have many samples. It only took a few days.