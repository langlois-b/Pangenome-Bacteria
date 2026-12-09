#!/bin/bash  z
#SBATCH -J P07_COGPan                             # Job name
#SBATCH -o P07_COGPan.%a.%A.out                   # File to which stdout will be written
#SBATCH -e P07_COGPan.%a.%A.err                   # File to which stderr will be written
#SBATCH -p court                                  # Partition
#SBATCH -N 1                                      # Number of node - 1 GENOA node has 96-core and 750 Go RAM
#SBATCH -n 1                                      # Number of cores/cpus, 1 core has 2 threads (96 cores = 192 threads)
#SBATCH --cpus-per-task=96                        # Number of cores/cpus, 1 core has 2 threads (96 cores = 192 threads)
#SBATCH -t 01-00:00                               # Runtime in DD-HH:MM
#SBATCH --mem 50G                                 # Memory for all cores in Gbytes (or --mem 752000 in Mbytes)
#SBATCH --mail-type=ALL                           # BEGIN,END,ALL
#SBATCH --mail-user=MyMail                        # Email address


# ---------------------------------
# Version v1
# ---------------------------------
# author: Benedicte Langlois
# University Caen Normandy, INSERM UMR 1311 DYNAMICURE
# Date: 14/08/2025
# ---------------------------------

# ---------------------------------
# Variables and Paths
# ---------------------------------
# Positional parameters
GROUP="${1}"
PROJECT="${2}"
RUN="${3}"
ALIGNMENT1="${4}"
ALIGNMENT2="${5}"
CODE="${6}"
BOOTSTRAP="${7}"

# Paths
FOLDER="/MyFolder/$GROUP/$PROJECT"
PATH1="${FOLDER}/Alignments/${RUN}/Mafft"
PATH2="${FOLDER}/Roary/${RUN}/COG_persistant_gene"
SCRIPTS="$FOLDER/Scripts"
SOFT="/PathToDatabase/Logiciels"
UTILS="/PathToDatabase/Various_Scripts_for_various_purposes"

dos2unix List_${RUN}_genes_Pers.txt

# Array job
GENE=$(sed -n -e "${SLURM_ARRAY_TASK_ID}p" ${FOLDER}/Scripts/List_${RUN}_genes_Pers.txt)
RUNDATE="$(date '+%Y-%m-%d')"

# Threads
export THREADS="${SLURM_CPUS_PER_TASK}"
echo "number of threads used ${THREADS}"
# ---------------------------------

# ---------------------------------
# Create output folders
# ---------------------------------
mkdir -p ${FOLDER}/Roary/${RUN}/COG_persistant_gene
cd ${FOLDER}/Roary/${RUN}/COG_persistant_gene
# ---------------------------------

# ---------------------------------
# Environments
# ---------------------------------
module purge
module load py_env/anaconda3
eval "$(conda shell.bash hook)"
conda activate selection_env
# include:
# cogclassifier=2.0.0
# ---------------------------------

# ---------------------------------
# Proteic sequences extraction
# ---------------------------------
echo "move proteic sequences"
mkdir -p "${PATH2}"/fasta_unique
cp "${PATH1}"/"${GENE}"_Mafft_prot_align.fasta ${PATH2}/fasta_unique/"${GENE}"_Mafft_prot_align.fasta

echo "Extract first proteic sequences"
awk '/^>/ {n++; if(n>1) exit} {print}' ${PATH2}/fasta_unique/"${GENE}"_Mafft_prot_align.fasta > ${PATH2}/fasta_unique/"${GENE}"_Mafft_prot_unique.fasta
# ---------------------------------

# ---------------------------------
# COG classification with COGclassifier
# ---------------------------------
echo "COG classification "

COGclassifier \
--infile ${PATH2}/fasta_unique/"${GENE}"_Mafft_prot_unique.fasta \
--outdir ${PATH2}/"${GENE}" \
# ---------------------------------

# ---------------------------------
mv "${FOLDER}"/Scripts/P07_COGTest."${SLURM_ARRAY_TASK_ID}".* "${FOLDER}/Scripts/Sbatch_log"
# ---------------------------------
