#!/bin/bash
#SBATCH --job-name=assembly
#SBATCH --output=assembly_%j.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=28
#SBATCH --time=04:00:00
#SBATCH --mem=100G

# Stage 0: de novo transcriptome assembly with Trinity.
# Submit with: sbatch assembly.sh   (run it from the folder that holds the FASTQ files and cond.txt)

# Use the number of CPUs given to the job by SLURM (or 4 if the script is run outside SLURM).
THREADS=${SLURM_CPUS_PER_TASK:-4}

# Load modules for Trinity.
module purge
module load all
module load gencore/2
module load trinity/2.15.1
module load salmon/0.14.2
module load numpy/1.26.4
module load bowtie2/2.4.5
module load samtools/1.10

# Remove any blank lines from the samples file (Trinity fails on empty lines).
sed -i '/^[[:space:]]*$/d' cond.txt

# Perform de novo transcriptome assembly using Trinity, and supplying all the reads as input.
Trinity \
--seqType fq \
--samples_file cond.txt \
--CPU $THREADS \
--output trinity_assembly \
--max_memory 100G
