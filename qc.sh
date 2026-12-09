#!/bin/bash
#SBATCH --job-name=qc
#SBATCH --output=qc_%j.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=02:00:00
#SBATCH --mem=32G

# Stage 1 and 2: read representation and assembly quality assessment (HISAT2/SAMtools, TrinityStats, BUSCO, QUAST).
# Submit with: sbatch qc.sh   (run it from the folder that holds the FASTQ files and the Trinity assembly)

# Use the number of CPUs given to the job by SLURM (or 4 if the script is run outside SLURM).
THREADS=${SLURM_CPUS_PER_TASK:-4}

# Load modules for Trinity, HISAT2 and SAMtools.
module purge
module load all
module load gencore/2
module load trinity/2.15.1
module load samtools/1.10
module load hisat2/2.2.1

# Index the assembly using hisat2.
hisat2-build -p $THREADS trinity_assembly.Trinity.fasta trinity_assembly

# Align the reads and pipe them straight into samtools sort (no intermediate SAM or unsorted BAM files).
# The alignment summary is written to hisat2_summary.txt.
set -o pipefail
hisat2 \
-x trinity_assembly \
-p $THREADS \
-1 fru_1_1.fastq,fru_2_1.fastq,glu_1_1.fastq,glu_2_1.fastq,pyr_1_1.fastq,pyr_2_1.fastq \
-2 fru_1_2.fastq,fru_2_2.fastq,glu_1_2.fastq,glu_2_2.fastq,pyr_1_2.fastq,pyr_2_2.fastq \
2> hisat2_summary.txt | \
samtools sort -@ 8 -m 1G -o aln.sorted.bam -

# Index the sorted BAM, and gather the overall alignment stats.
samtools index aln.sorted.bam
samtools flagstat aln.sorted.bam > stats.txt

# Calculate N50 stats
TrinityStats.pl trinity_assembly.Trinity.fasta > assembly_stats.txt

# Run BUSCO
module purge
module load all
module load gencore/2
export PATH="/scratch/gencore/.eb/2.0/software/augustus/3.4.0/bin:$PATH"
export AUGUSTUS_CONFIG_PATH="/scratch/gencore/.eb/2.0/software/augustus/3.4.0/config/"
module load busco/5.2.0

busco \
-i trinity_assembly.Trinity.fasta \
--out BUSCO \
-m tran \
--auto-lineage-prok \
-c $THREADS

# Run QUAST on the assembly alone (contiguity statistics and an HTML report).
module purge
module load gencore
module load Miniconda3/4.7.10
source activate /scratch/gencore/conda3/envs/quast_env

quast.py \
-t $THREADS \
-o QUAST \
trinity_assembly.Trinity.fasta

conda deactivate
