#!/bin/bash
#SBATCH -J P2_Orthologs                                # Job name
#SBATCH -o P2_Orthologs.%a.%A.out                      # File to which stdout will be written
#SBATCH -e P2_Orthologs.%a.%A.err                      # File to which stderr will be written
#SBATCH -p smplong                                     # Partition
#SBATCH -N 1                                           # Number of node - 1 GENOA node has 96-core and 750 Go RAM
#SBATCH -n 1                                           # Number of cores/cpus, 1 core has 2 threads (96 cores = 192 threads)
#SBATCH --cpus-per-task=96                             # Number of cpu per task
#SBATCH -t 03-00:00                                    # Runtime in DD-HH:MM
#SBATCH --mem 1T                                       # Memory for all cores in Gbytes (or --mem 752000 in Mbytes)
#SBATCH --mail-type=ALL                                # BEGIN,END,ALL
#SBATCH --mail-user=MyMail                             # Email address

# ---------------------------------
# Version v2
# ---------------------------------
# author: Benedicte Langlois, Nicolas Nesi
# University Caen Normandy, INSERM UMR 1311 DYNAMICURE
# Date: 09/12/2026
# ---------------------------------

# ---------------------------------
# Variables and Paths
# ---------------------------------
# Positional parameters
GROUP="${1}"
PROJECT="${2}"
RUN="${3}"
MODE="${4}"
ALIGN="${5}"
ALIGNER="${6}"
CORETHRES="${7}"
OUTGROUP="${8}"

# Paths
FOLDER="/MyFolder/$GROUP/$PROJECT"
PATH1="${FOLDER}/Bakta"
SOFT="/PathToDatabase/Logiciels"
SCRIPTS="/PathToDatabase/Various_Scripts_for_various_purposes"

RUNDATE="$(date '+%Y-%m-%d')"
# Threads
export THREADS="${SLURM_CPUS_PER_TASK}"
echo "number of threads used ${THREADS}"
# ---------------------------------

# ---------------------------------
# Create directories and copy input data
# ---------------------------------
mkdir -p "${FOLDER}"/Panaroo/"${RUN}"/Input_gff
mkdir -p "${FOLDER}"/Roary/"${RUN}"/Input_gff
mkdir -p "${FOLDER}"/Piggy/"${RUN}"
mkdir -p "${FOLDER}"/pyani/"${RUN}"/ani_input
mkdir -p "${FOLDER}"/IQtree/"${RUN}"/CoreGenome

cp "${PATH1}"/"${RUN}"/*_chrom_bakta/*.gff3 "${FOLDER}"/Panaroo/"${RUN}"/Input_gff/
cp "${PATH1}"/"${RUN}"/*_chrom_bakta/*.gff3 "${FOLDER}"/Roary/"${RUN}"/Input_gff/
cp "${PATH1}"/"${RUN}"/*_chrom_bakta/*.fna "${FOLDER}"/pyani/"${RUN}"/ani_input/

# Genereate setting file of the analysis:
printf "Analysis run the: $RUNDATE\n
Working directory: $PWD\n
Paths variables are: group $GROUP project $PROJECT and analyses of the run $RUN\n
Average Nucleotide Identity performed with pyani\n
Pangenome orthologs CDSs obtained using Panaroo with the mode: $MODE and alignment for $ALIG\n"
# ---------------------------------

# ---------------------------------
# Environments
# ---------------------------------
module purge
module load py_env/anaconda3
eval "$(conda shell.bash hook)"
conda activate pyani_env
# include:
# pyani=0.2.13.1
# csvtk=0.30.0
# ---------------------------------

# ---------------------------------
# Bandage Statistics
# ---------------------------------
echo "Create Bandage tsv table of all samples"

cd "${FOLDER}"/Assembly_Unicycler

for f in *.temp2; do awk 'NR==1 {split(FILENAME,a,"_"); print a[1] "\n" $0; next} { print $0}' "${f}" > "${f%.temp2}".tsv; done

paste -d "\t" "${FOLDER}"/Scripts/Bandage_Template.tsv *_statistics.tsv | csvtk transpose -tT > Bandage_Assembly_Statistics_AllSamples.tsv

rm *.tmp2 *_statistics.tsv

cd "${FOLDER}"/
# ---------------------------------

# ---------------------------------
# Average Nucleotide Identity
# ---------------------------------
echo "Calculate Average Nucleotide identity"

average_nucleotide_identity.py \
--indir "${FOLDER}"/pyani/"${RUN}"/ani_input/ \
--outdir "${FOLDER}"/pyani/"${RUN}"/ANIm_output/ \
--method ANIm \
--verbose \
--graphics \
--gformat pdf,svg \
--write_excel \
--jobprefix "${RUN}" \
--logfile "${FOLDER}"/pyani/"${RUN}"/ANIm.log
# ---------------------------------

# ---------------------------------
# Pangenome with Panaroo
# ---------------------------------

conda deactivate
conda activate orthoproka_env
# include:
# panaroo=1.5.2

echo "Get Pangenome using Panaroo"

mkdir -p "${FOLDER}"/Panaroo/"${RUN}"/results_qc
mkdir -p "${FOLDER}"/Panaroo/"${RUN}"/outputs_Panaroo

echo "Running Panaroo QC"

panaroo-qc \
--input "${FOLDER}"/Panaroo/"${RUN}"/Input_gff/*.gff3 \
--graph_type all \
--ref_db /PathToDatabase/Databases/Mash/refseq.genomes+plasmid.k21s1000.msh \
--out_dir "${FOLDER}"/Panaroo/"${RUN}"/results_qc \
--threads "${THREADS}"

echo "Running initial estimate of pangenome using $MODE mode, alignment of $ALIGN and a core threshold of $CORETHRES"

panaroo \
--input "${FOLDER}"/Panaroo/"${RUN}"/Input_gff/*.gff3 \
--out_dir "${FOLDER}"/Panaroo/"${RUN}"/outputs_Panaroo \
--clean-mode "${MODE}" \
--threshold 0.98 \
--len_dif_percent 0.98 \
--family_threshold 0.7 \
--family_len_dif_percent 0.0 \
--alignment "${ALIGN}" \
--aligner "${ALIGNER}" \
--codons \
--core_threshold "${CORETHRES}" \
--no_clean_edges \
--remove-invalid-genes \
--refind-mode default \
--search_radius 5000 \
--refind_prop_match 0.5 \
--merge_paralogs \
--threads "${THREADS}"

echo "Update GFF files"

panaroo-generate-gffs \
--input Input_gff/*.gff3 \
--out_dir outputs_Panaroo/ \
--f prokka \
--threads "${THREADS}"

echo "Filtering of presence/absence gene matrices"

cd "${FOLDER}"/Panaroo/"${RUN}"/outputs_Panaroo/

panaroo-filter-pa \
--input gene_presence_absence.csv \
--out_dir ./ \
--type pseudo,length,frag

cd "${FOLDER}"/Panaroo/"${RUN}"/outputs_Panaroo/aligned_gene_sequences

ls *.fas | sed 's/.aln.fas//g' > "${FOLDER}/Scripts/List_OrthologsPanaroo_$RUN.txt"

seqkit stats --all --tabular *.fas > "${FOLDER}/Scripts/Statistics_OrthologsMatrix_Panaroo_$RUN.tsv"

conda deactivate
conda activate NN_env

python "${SCRIPTS}"/embl-to-raxmlPartition.py \
-i "${FOLDER}"/Panaroo/"${RUN}"/outputs_Panaroo/core_alignment_filtered_header.embl \
-o "${FOLDER}"/Panaroo/"${RUN}"/outputs_Panaroo/core_alignment_filtered_partition.txt
# ---------------------------------

# ---------------------------------
# Core Genome Maximum Likelihood Tree
# ---------------------------------

conda deactivate
conda activate phylo_env
# include:
# iqtree=2.4.0

echo "Inference of Maximum Likelihood phylogeny based on core genome"

cd "${FOLDER}"/IQtree/"${RUN}"/CoreGenome

iqtree2 \
-s "${FOLDER}"/Panaroo/"${RUN}"/outputs_Panaroo/core_gene_alignment_filtered.aln \
-p "${FOLDER}"/Panaroo/"${RUN}"/outputs_Panaroo/core_alignment_filtered_partition.txt \
--prefix Kp-CoreGenome \
-m MFP \
--ufboot 1000 \
--bnni \
--alrt 1000 \
--abayes \
--nt AUTO
# ---------------------------------

# ---------------------------------
mv "${FOLDER}"/Scripts/P2_Orthologs.* "${FOLDER}/Scripts/Sbatch_log"
# ---------------------------------
