#!/bin/bash
#SBATCH --job-name=trinotate
#SBATCH --output=trinotate_%j.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=01:00:00
#SBATCH --mem=16G

# Stage 4: build the Trinotate annotation database and report.
# Submit with: sbatch trinotate.sh   (after orfs.sh has finished, from the same folder)
# By default the pre-computed EggNOG-mapper results are loaded. To load your own results instead, run:
#   sbatch trinotate.sh eggnog_mapper.emapper.annotations
EGGNOG=${1:-precomputed_eggnog_mapper.emapper.annotations}

# Use the number of CPUs given to the job by SLURM (or 4 if the script is run outside SLURM).
THREADS=${SLURM_CPUS_PER_TASK:-4}

# Load the software environment
module purge
module load gencore
module load Miniconda3/4.7.10
source activate /scratch/gencore/conda3/envs/Trinotate/
export PATH="/scratch/gencore/software/Trinotate-Trinotate-v4.0.2:$PATH"
export TRINOTATE_DATA_DIR=/scratch/gencore/trinotate_addons/databases/4.0.2

# Initialize the Trinotate SQLite DB to include the Genes/Transcript ID mappings, the assembly FASTA and the homology supported longest ORFs.
Trinotate \
--db myTrinotate.sqlite \
--init \
--gene_trans_map trinity_assembly.Trinity.fasta.gene_trans_map \
--transcript_fasta transcripts.fasta \
--transdecoder_pep transcripts.fasta.transdecoder.pep

# Load the BLASTP and hmmsearch (Pfam) results that we already generated in orfs.sh.
Trinotate --db myTrinotate.sqlite --LOAD_swissprot_blastp blastp.outfmt6
Trinotate --db myTrinotate.sqlite --LOAD_pfam pfam.domtblout

# Run BLASTX (transcripts vs SwissProt, using diamond) and TMHMM, this will also load the results into the Trinotate SQLite DB.
Trinotate --db myTrinotate.sqlite --CPU $THREADS \
--transcript_fasta transcripts.fasta \
--transdecoder_pep transcripts.fasta.transdecoder.pep \
--trinotate_data_dir $TRINOTATE_DATA_DIR \
--run "swissprot_blastx tmhmmv2" \
--use_diamond

# Run SignalP separately (to override the default eukaryotic mode) and select gram positive.
/scratch/gencore/trinotate_addons/signalp-4.1/signalp \
-f short \
-t gram+ \
-n signalp.out \
transcripts.fasta.transdecoder.pep

# Load the SignalP results into the Trinotate SQLite DB.
Trinotate --db myTrinotate.sqlite --LOAD_signalp signalp.out

# Load the EggNOG-mapper results into the Trinotate SQLite DB.
Trinotate --db myTrinotate.sqlite --LOAD_EggnogMapper $EGGNOG

# Generate the Trinotate tab-delimited report (with an excel extension) from the Trinotate SQLite DB.
Trinotate --db myTrinotate.sqlite --report > trinotate_annotation_report.xls

conda deactivate
