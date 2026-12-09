#!/bin/bash
#SBATCH --job-name=orfs
#SBATCH --output=orfs_%j.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=02:00:00
#SBATCH --mem=16G

# Stage 3: ORF prediction and homology searches (TransDecoder, BLASTP vs SwissProt, hmmsearch vs Pfam).
# Submit with: sbatch orfs.sh   (run it from the folder that holds the Trinity assembly)

# Use the number of CPUs given to the job by SLURM (or 4 if the script is run outside SLURM).
THREADS=${SLURM_CPUS_PER_TASK:-4}

# Load the software environment
module purge
module load gencore
module load Miniconda3/4.7.10
source activate /scratch/gencore/conda3/envs/Trinotate/
export PATH="/scratch/gencore/software/Trinotate-Trinotate-v4.0.2:$PATH"
export TRINOTATE_DATA_DIR=/scratch/gencore/trinotate_addons/databases/4.0.2

# Make a copy of the assembly FASTA to prevent accidental overwrite.
cp trinity_assembly.Trinity.fasta transcripts.fasta

# Find the longest ORFs in the assembly.
TransDecoder.LongOrfs -t transcripts.fasta

# Blast the longest ORFs vs the uniprot/swissprot DB.
blastp \
-query transcripts.fasta.transdecoder_dir/longest_orfs.pep \
-db $TRINOTATE_DATA_DIR/uniprot_sprot.pep \
-max_target_seqs 1 \
-outfmt 6 \
-evalue 1e-5 \
-num_threads $THREADS > blastp.outfmt6

# Search the longest ORFs vs the PFAM domain DB with hmmsearch (faster than hmmscan, and both TransDecoder and Trinotate read its output directly).
hmmsearch \
--cpu 4 \
--noali \
--domtblout pfam.domtblout \
$TRINOTATE_DATA_DIR/Pfam-A.hmm \
transcripts.fasta.transdecoder_dir/longest_orfs.pep > hmmsearch.log

# Incorporate the results of the BLASTP and hmmsearch results into the best ORF predictions.
TransDecoder.Predict \
-t transcripts.fasta \
--retain_pfam_hits pfam.domtblout \
--retain_blastp_hits blastp.outfmt6

conda deactivate
