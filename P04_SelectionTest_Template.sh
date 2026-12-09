#!/bin/bash
#SBATCH -J P04_PositiveSelectionTest               # Job name
#SBATCH -o P04_PositiveSelectionTest.%a.%A.out     # File to which stdout will be written
#SBATCH -e P04_PositiveSelectionTest.%a.%A.err     # File to which stderr will be written
#SBATCH -p court                                   # Partition
#SBATCH -N 1                                       # Number of node - 1 GENOA node has 96-core and 750 Go RAM
#SBATCH -n 1                                       # Number of cores/cpus, 1 core has 2 threads (96 cores = 192 threads)
#SBATCH --cpus-per-task=96                         # Number of cores/cpus, 1 core has 2 threads (96 cores = 192 threads)
#SBATCH -t 01-00:00                                # Runtime in DD-HH:MM
#SBATCH --mem 50G                                  # Memory for all cores in Gbytes (or --mem 752000 in Mbytes)
#SBATCH --mail-type=ALL                            # BEGIN,END,ALL
#SBATCH --mail-user=MyMail                         # Email address


# ---------------------------------
# Version v2.1
# ---------------------------------
# author: Nicolas Nesi et Benedicte Langlois
# University Caen Normandy, INSERM UMR 1311 DYNAMICURE
# Date: 07/08/2025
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
PATH1="${FOLDER}/Alignments/${RUN}/${ALIGNMENT2}/pal2nal_checks/StopOK_correct"
PATH2="${FOLDER}/Alignments/${RUN}/${ALIGNMENT2}/GeneTree"
SCRIPTS="$FOLDER/Scripts"
SOFT="/PathToDatabase/Logiciels"
UTILS="/PathToDatabase/Various_Scripts_for_various_purposes"

# Array job
GENE=$(sed -n -e "${SLURM_ARRAY_TASK_ID}p" ${FOLDER}/Scripts/List_${RUN}_rattrapage.txt)
RUNDATE="$(date '+%Y-%m-%d')"

# Threads
export THREADS="${SLURM_CPUS_PER_TASK}"
echo "number of threads used ${THREADS}"
# ---------------------------------

# ---------------------------------
# Create output folders
# ---------------------------------
mkdir -p "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY"
cd "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY"
#cp "${PATH1}"/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK.fasta" "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY"
#cp "${PATH2}"/"${GENE}"_nobs_nobl.tree "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY"
#cd "${LOCAL_WORK_DIR}"/
# ---------------------------------

# ---------------------------------
# Environments
# ---------------------------------
module purge
module load py_env/anaconda3
eval "$(conda shell.bash hook)"
conda activate phylo_env
# include:
# newick_utils=1.6
# iqtree=2.3.6
# ---------------------------------

# ---------------------------------
# Make ML Gene tree
# ---------------------------------
mkdir -p GeneTree
cd "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/GeneTree"

echo "Infereing maximum Likelihood gene tree for gene: $GENE"

iqtree \
-s ./edited/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK_cleaned_edited_Noterminal.fasta" \
-m MFP \
-bnni \
--prefix "${GENE}" \
-T AUTO

echo "Edit gene tree discard inner node labels but keep branch length"
nw_topology -bI "${GENE}".treefile > "${GENE}"_nobs_bl.tree

# ---------------------------------

# ---------------------------------
# remove Terminal STOP codon for HYPHY
# ---------------------------------
#echo "Removing terminal STOP codon"

#python "${UTILS}"/remove_terminal_stop_codon.py \
#--input ./edited/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK_cleaned_edited.fasta" \
#--output ./edited/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK_cleaned_edited_Noterminal.fasta"
# ---------------------------------

# ---------------------------------
# Environments
# ---------------------------------
module purge
module load py_env/anaconda3
eval "$(conda shell.bash hook)"
conda activate selection_env
# include:
# hyphy=2.5.65
# ---------------------------------

# ---------------------------------
# Run HYPHY analyses
# ---------------------------------
###FUBAR
echo "Test for pervasive selection with FUBAR"

mkdir -p "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/fubar"
cd "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/fubar"

hyphy fubar \
--alignment "${PATH1}"/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK_Noterminal.fasta" \
--tree "${PATH2}"/"${GENE}"_nobs_bl.tree \
--code "Universal" \
--output "${GENE}"_FUBAR.json > "${GENE}"_FUBAR.log 2>&1


###MEME
echo "Test for episodic positive selection at individual site with MEME"

mkdir -p "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/meme"
cd "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/meme"

hyphy meme \
--alignment ../edited/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK_cleaned_edited_Noterminal.fasta" \
--tree "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"/HYPHY/GeneTree/"${GENE}"_nobs_bl.tree \
--branches All \
--pvalue 0.05 \
--resample 500 \
--code "Universal" \
--kill-zero-lengths No \
--output "${GENE}"_MEME.json > "${GENE}"_MEME.log 2>&1


###FEL
echo "Test for episodic positive selection at individual site with FEL"

mkdir -p "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/fel"
cd "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/fel"

hyphy fel \
--alignment "${PATH1}"/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK_Noterminal.fasta" \
--tree "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"/HYPHY/GeneTree/"${GENE}"_nobs_bl.tree \
--branches All \
--syn-rate \
--pvalue 0.1 \
--code "Universal" \
--output "${GENE}"_FEL.json > "${GENE}"_FEL.log 2>&1


###aSBREL
echo "Test for episodic positive or purifying selection on particular branches, exploratory analysis with aSBREL"

mkdir -p "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/absrel"
cd "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/absrel"

hyphy absrel \
--alignment ../edited/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK_cleaned_edited_Noterminal.fasta" \
--tree "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"/HYPHY/GeneTree/"${GENE}"_nobs_bl.tree \
--branches All \
--code "Universal" \
--output "${GENE}"_aBSREL.json > "${GENE}"_aBSREL.log 2>&1


###BUSTED
echo "Test for episodic postive selection on specific branches with BUSTED"

mkdir -p "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/busted"
cd "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/busted"

hyphy busted \
--alignment ../edited/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK_cleaned_edited_Noterminal.fasta" \
--tree "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"/HYPHY/GeneTree/"${GENE}"_nobs_bl.tree \
--code "Universal" \
--output "${GENE}"_BUSTED.json > "${GENE}"_BUSTED.log 2>&1


###RELAX
echo "Test for relaxation or intensification of selection pressure with RELAX"

mkdir -p "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/relax"
cd "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}/HYPHY/relax"

hyphy relax \
--alignment "${PATH1}"/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK_Noterminal.fasta" \
--tree "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"/HYPHY/GeneTree/"${GENE}"_nobs_bl.tree\
--code "Universal" \
--output "${GENE}_RELAX.json" > "${GENE}"_RELAX.log 2>&1
# ---------------------------------

# ---------------------------------
# Summary of HYPHY aSBREL and MEME Output
# ---------------------------------
cd "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"/HYPHY/

echo -e "fichier\tp_value_threshold\tpositive_results\ttested" > resume_aBSREL_${RUN}.tsv

for f in absrel/*aBSREL.json; do
  vals=$(jq -r '[."test results"."P-value threshold",
                 ."test results"."positive test results",
                 ."test results".tested] | @tsv' "$f")
  echo -e "$(basename "$f")\t$vals" >> resume_aBSREL_${RUN}.tsv
done


echo -e "fichier\tLRT\tp_value" > resume_BUSTED_${RUN}.tsv

for f in busted/*BUSTED.json; do
  vals=$(jq -r '[."test results".LRT,
                 ."test results"."p-value"] | @tsv' "$f")
  echo -e "$(basename "$f")\t$vals" >> resume_BUSTED_${RUN}.tsv
done
# ---------------------------------
