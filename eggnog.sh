#!/bin/bash
#SBATCH --job-name=eggnog
#SBATCH --output=eggnog_%j.log
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=02:00:00
#SBATCH --mem=16G

# Stage 3 (continued): functional annotation of the predicted proteins with EggNOG-mapper.
# Submit with: sbatch eggnog.sh   (after orfs.sh has finished, from the same folder)

# Use the number of CPUs given to the job by SLURM (or 4 if the script is run outside SLURM).
THREADS=${SLURM_CPUS_PER_TASK:-4}

# Load the software environment
module purge
module load gencore
module load Miniconda3/4.7.10
source activate /scratch/gencore/conda3/envs/Trinotate/
export TRINOTATE_DATA_DIR=/scratch/gencore/trinotate_addons/databases/4.0.2

# Run EggNOG-mapper on the TransDecoder proteins. The results are written to eggnog_mapper.emapper.annotations.
emapper.py \
-i transcripts.fasta.transdecoder.pep \
--cpu $THREADS \
--data_dir $TRINOTATE_DATA_DIR/EGGNOG_DATA_DIR \
-o eggnog_mapper \
--override

conda deactivate
