#!/bin/bash
#SBATCH -J P03_MSA-QC-GeneTree                     # Job name
#SBATCH -o P03_MSA-QC-GeneTree.%a.%A.out           # File to which stdout will be written
#SBATCH -e P03_MSA-QC-GeneTree.%a.%A.err           # File to which stderr will be written
#SBATCH -p tcourt                                  # Partition
#SBATCH -N 1                                       # Number of node - 1 GENOA node has 96-core and 750 Go RAM
#SBATCH -n 1                                       # Number of cores/cpus, 1 core has 2 threads (96 cores = 192 threads)
#SBATCH --cpus-per-task=96                         # Number of cores/cpus, 1 core has 2 threads (96 cores = 192 threads)
#SBATCH -t 00-12:00                                # Runtime in DD-HH:MM
#SBATCH --mem 50G                                  # Memory for all cores in Gbytes (or --mem 752000 in Mbytes)
#SBATCH --mail-type=ALL                            # BEGIN,END,ALL
#SBATCH --mail-user=MyMail                         # Email address


# ---------------------------------
# Version v1.2
# ---------------------------------
# author: Nicolas Nesi, Benedicte Langlois
# University Caen Normandy, INSERM UMR 1311 DYNAMICURE
# Date: 03/06/2025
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
PATH1="$FOLDER/Panaroo/$RUN/outputs_Panaroo/aligned_gene_sequences" # or aligned sequenced so desalign!
SCRIPTS="$FOLDER/Scripts"
SOFT="/PathToDatabase/Logiciels"
UTILS="/PathToDatabase/Various_Scripts_for_various_purposes"

# Array job
GENE=$(sed -n -e "${SLURM_ARRAY_TASK_ID}p" ${FOLDER}/Scripts/List_OrthologsPanaroo_$RUN.txt)
RUNDATE="$(date '+%Y-%m-%d')"

# Threads
export THREADS="${SLURM_CPUS_PER_TASK}"
echo "number of threads used ${THREADS}"
# ---------------------------------

# ---------------------------------
# Environments
# ---------------------------------
module purge
module load py_env/anaconda3
eval "$(conda shell.bash hook)"
conda activate phylo_env
# include:
# mafft=7.520
# newick_utils=1.6
# phipack=1.1
# seqkit=2.8.2
# iqtree=2.3.6
# ---------------------------------

# ---------------------------------
# Dealign Panaroo MSA
# ---------------------------------
echo "Edit sequence header and remove gap"

sed -i '/^>/ s/-/_/g' "${PATH1}"/"${GENE}".aln.fas
sed 's/-//g' "${PATH1}"/"${GENE}".aln.fas > "${PATH1}"/"${GENE}".multifasta.fas
# ---------------------------------

# ---------------------------------
# Alignment of Protein Coding gene
# ---------------------------------
echo "Alignment of protein coding gene: $GENE"

"${UTILS}"/translatorX.pl \
-i "${PATH1}"/"${GENE}".multifasta.fas \
-o "${PATH1}"/"${GENE}_${ALIGNMENT2}" \
-c "${CODE}" \
-p "${ALIGNMENT1}"

mkdir -p "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"

mv "${PATH1}"/"${GENE}_${ALIGNMENT2}".nt_ali.fasta "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"/"${GENE}_${ALIGNMENT2}_nt_align.fasta"
mv "${PATH1}"/"${GENE}_${ALIGNMENT2}".aa_ali.fasta "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"/"${GENE}_${ALIGNMENT2}_prot_align.fasta"
mv "${PATH1}"/"${GENE}_${ALIGNMENT2}".html "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"/"${GENE}_${ALIGNMENT2}_translatorX.html"
mv "${PATH1}"/"${GENE}_${ALIGNMENT2}".nt*_ali.fasta "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"/
mv "${PATH1}"/"${GENE}_${ALIGNMENT2}"*.log "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"/
rm "${PATH1}"/"${GENE}_${ALIGNMENT2}".aa_based_codon_coloured.html
rm "${PATH1}"/"${GENE}_${ALIGNMENT2}".aaseqs*
# ---------------------------------

# ---------------------------------
# Convert alignment in codon data
# ---------------------------------
echo "Running PAL2NAL for gene: $GENE"

cd "${FOLDER}"/Alignments/"$RUN"/"${ALIGNMENT2}"

mkdir -p pal2nal_checks

"${UTILS}"/pal2nal.pl "${GENE}_${ALIGNMENT2}_prot_align.fasta" "${GENE}_${ALIGNMENT2}_nt_align.fasta" -output fasta > pal2nal_checks/"${GENE}_${ALIGNMENT2}_pal2nal.fasta.tmp"

seqkit seq -w0 pal2nal_checks/"${GENE}_${ALIGNMENT2}_pal2nal.fasta.tmp" > pal2nal_checks/"${GENE}_${ALIGNMENT2}_pal2nal.fasta"

rm pal2nal_checks/"${GENE}_${ALIGNMENT2}_pal2nal.fasta.tmp"
# ---------------------------------

# ---------------------------------
# Check for premature STOP
# ---------------------------------
echo "Check for the presence of premature STOP in alignment for gene: $GENE"

perl "${UTILS}"/premature_stops.pl -i pal2nal_checks/"${GENE}_${ALIGNMENT2}_pal2nal.fasta" -o pal2nal_checks/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK.fasta"
# ---------------------------------

# ---------------------------------
# Calculate Nonsynonymous position
# ---------------------------------
echo "Calculate Nonsynonymous position in alignment of gene: $GENE"

mkdir -p KaKs

AMAS.py convert -d dna -f fasta -u phylip -i pal2nal_checks/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK.fasta" -c 48 --check-align

mv ./"${GENE}_${ALIGNMENT2}_pal2nal_StopOK.fasta-out.phy" ./pal2nal_checks/

"${SOFT}"/Kaks_Calculator-main/KaKs_Calculator2-1.0/bin/Linux/KaKs_Calculator \
-i pal2nal_checks/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK.fasta-out.phy" \
-o KaKs/"${GENE}_${ALIGNMENT2}_pal2nal.fasta.kaks" \
-m YN

echo "To get Nonsynonymous Ka value run the following command: \n
#while read -r l; do sed -n '2p' "$l"_Mafft_pal2nal.fasta.kaks | awk -F '\t' -v fname="$l" '{ print fname " Ka: " $3}' ; done < Scripts/List_multifasta_Klebsiella.txt > NonSynonymous_perGeneAlignment.txt"
# ---------------------------------

# ---------------------------------
# Calculate Recombination of gene alignment
# ---------------------------------
echo "Estimate recombinant for the aligment gene: $GENE"

mkdir -p Recombination

Phi \
-r pal2nal_checks/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK.fasta-out.phy" \
-p 1000 \
-o \
-v > Recombination/"${GENE}_${ALIGNMENT2}_phipack_RecombinationTest.txt"

# gene has recombinant sites if pvalues of the three test P < 0.05
# ---------------------------------

# ---------------------------------
# Calculate nucleotide diversity (π) and Tajima's D statistic
# ---------------------------------
echo "Calculate nucleotide diversity (π) and Tajima's D statistic for gene : $GENE"

mkdir -p Dendropy

python "${UTILS}"/dendropy_popgenstat.py -i pal2nal_checks/"${GENE}_${ALIGNMENT2}_pal2nal_StopOK.fasta" -o Dendropy/"${GENE}_${ALIGNMENT2}_NucleoDivTajima.txt"
# ---------------------------------

# ---------------------------------
mv "${FOLDER}"/Scripts/P03_MSA-QC-GeneTree."${SLURM_ARRAY_TASK_ID}".* "${FOLDER}/Scripts/Sbatch_log"
rm -f "${FOLDER}"/Scripts/P03_MSA-QC-GeneTree.*.*.out
# ---------------------------------
