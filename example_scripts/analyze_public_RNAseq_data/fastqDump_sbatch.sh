#!/bin/bash
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --time=0-04:00:00
#SBATCH --array=[0-2]%3 # how many jobs and batch size
#SBATCH --output=slurm.%J.out
#SBATCH --job-name="fastqDump"

### to test:
# cd ~/FH_fast_storage/git_more_repos/MalikLab_bioinformaticsResources/example_scripts/analyze_public_RNAseq_data/
# mkdir fastqDump_sbatch_test
# cd fastqDump_sbatch_test
# sbatch ../fastqDump_sbatch.sh

source /app/lmod/lmod/init/profile
module load SRA-Toolkit/3.1.1-gompi-2023b 

ACCESSIONS=(SRR000001 SRR000002 SRR000003)

# CACHE="/fh/fast/malik_h/grp/public_databases/NCBI/SRA/cache/sra"
# SRAFILE="${CACHE}/${ACCESSIONS[$SLURM_ARRAY_TASK_ID]}.sra"

SINGLE_ACCESSION="${ACCESSIONS[$SLURM_ARRAY_TASK_ID]}"
SRAFILE="${SINGLE_ACCESSION}/${ACCESSIONS[$SLURM_ARRAY_TASK_ID]}.sra"

echo "My accession: ${SINGLE_ACCESSION}"
if test -f "${SRAFILE}"; then
    echo "$SRAFILE already exists"
else
    echo ""
    echo "running prefetch"
    prefetch ${SINGLE_ACCESSION}
fi

echo ""
echo "running fastq-dump"
fastq-dump --split-spot --split-3 --gzip ${SRAFILE}
