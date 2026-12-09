#!/bin/bash
# Submits every stage of the workshop as its own SLURM job, each one waiting for the jobs it needs.
# Run it (do not sbatch it) from the folder that holds the FASTQ files, cond.txt, dge.txt, comp.txt and myTrinotate.sqlite:
#   bash de_novo.sh
# If trinity_assembly.Trinity.fasta already exists in the folder, the assembly is skipped and that assembly is used.
# In this full run, Trinotate loads the EggNOG-mapper results produced by eggnog.sh rather than the pre-computed ones.

set -e

# Stage 0: assembly (skipped if the assembly is already there).
if [ -s trinity_assembly.Trinity.fasta ]; then
    echo "trinity_assembly.Trinity.fasta found, skipping the assembly"
    AFTER_ASSEMBLY=""
else
    ASSEMBLY=$(sbatch --parsable assembly.sh)
    echo "assembly:  $ASSEMBLY"
    AFTER_ASSEMBLY="--dependency=afterok:$ASSEMBLY"
fi

# Stages 1 and 2: read representation and assembly QC.
QC=$(sbatch --parsable $AFTER_ASSEMBLY qc.sh)
echo "qc:        $QC"

# Stage 3: ORFs and homology searches, then EggNOG-mapper.
ORFS=$(sbatch --parsable $AFTER_ASSEMBLY orfs.sh)
echo "orfs:      $ORFS"
EGGNOG=$(sbatch --parsable --dependency=afterok:$ORFS eggnog.sh)
echo "eggnog:    $EGGNOG"

# Stage 4: Trinotate, loading the EggNOG-mapper results from this run.
TRINOTATE=$(sbatch --parsable --dependency=afterok:$EGGNOG trinotate.sh eggnog_mapper.emapper.annotations)
echo "trinotate: $TRINOTATE"

# Stage 5: quantification and differential expression.
QUANT=$(sbatch --parsable $AFTER_ASSEMBLY quantify.sh)
echo "quantify:  $QUANT"

echo "Check progress with: squeue -u \$USER"
