#!/bin/bash
#SBATCH --job-name=quantify
#SBATCH --output=quantify_%j.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=01:00:00
#SBATCH --mem=16G

# Stage 5: expression quantification with Salmon and differential expression with DESeq2.
# Submit with: sbatch quantify.sh   (run it from the folder that holds the FASTQ files, the assembly, cond.txt, dge.txt and comp.txt)

# Use the number of CPUs given to the job by SLURM (or 4 if the script is run outside SLURM).
THREADS=${SLURM_CPUS_PER_TASK:-4}

# Remove any blank lines from the samples file (empty lines are read as an extra, empty sample).
sed -i '/^[[:space:]]*$/d' cond.txt

# Load the software environment (Trinity 2.15.2 with Salmon).
module purge
module load all
module load gencore/3
module load trinity/2.15.2

# Estimate transcript abundances using Salmon, the output will be in a folder for each sample.
align_and_estimate_abundance.pl \
--transcripts trinity_assembly.Trinity.fasta \
--seqType fq \
--samples_file cond.txt \
--est_method salmon \
--thread_count $THREADS \
--gene_trans_map trinity_assembly.Trinity.fasta.gene_trans_map \
--prep_reference

# Create an expression matrix at the gene and isoform level from the Salmon estimations in the earlier step.
abundance_estimates_to_matrix.pl \
--est_method salmon \
--gene_trans_map trinity_assembly.Trinity.fasta.gene_trans_map \
--name_sample_by_basedir \
--out_prefix salmon \
fructose_rep1/quant.sf \
fructose_rep2/quant.sf \
glucose_rep1/quant.sf \
glucose_rep2/quant.sf \
pyruvate_rep1/quant.sf \
pyruvate_rep2/quant.sf

# Load Trinity and the DESeq2 package.
module purge
module load all
module load gencore/2
module load trinity/2.15.1
module load bioconductor-deseq2/1.32.0

# Run the Differential Gene Expression analysis with DESeq2 at the Gene level.
run_DE_analysis.pl \
--matrix salmon.gene.counts.matrix \
--method DESeq2 \
--samples_file dge.txt \
--output deseq2 \
--contrasts comp.txt
