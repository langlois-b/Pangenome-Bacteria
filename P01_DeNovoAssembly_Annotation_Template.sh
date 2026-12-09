#!/bin/bash
#SBATCH -J P01_DeNovoAssembly_Annotation              # Job name
#SBATCH -o P01_DeNovoAssembly_Annotation.%a.%A.out    # File to which stdout will be written
#SBATCH -e P01_DeNovoAssembly_Annotation.%a.%A.err    # File to which stderr will be written
#SBATCH -p tcourt                                      # Partition
#SBATCH -N 1                                          # Number of node - 1 GENOA node has 96-core and 750 Go RAM
#SBATCH -n 1                                          # Number of cores/cpus, 1 core has 2 threads (96 cores = 192 threads)
#SBATCH --cpus-per-task=96                            # Number of cores/cpus, 1 core has 2 threads (96 cores = 192 threads)
#SBATCH -t 01-00:00                                   # Runtime in DD-HH:MM
#SBATCH --mem 100G                                    # Memory for all cores in Gbytes (or --mem 752000 in Mbytes)
#SBATCH --mail-type=ALL                               # BEGIN,END,ALL
#SBATCH --mail-user=MyMail                            # Email address

# ---------------------------------
# Version v3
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
QSCORE="${4}"
GENUS="${5}"

# Paths
FOLDER="/MyFolder/$GROUP/$PROJECT"
PATH1="${FOLDER}/Output_Illumina/${RUN}"
SCRIPT="/PathToDatabase/Various_Scripts_for_various_purposes"

# Databases
KRAKENDB="/PathToDatabase/Databases/Kraken2_PlusPFP-2024"
BAKTADB="/PathToDatabase/Databases/Bakta/db"

# Array job
SAMPLE="$(sed -n -e "${SLURM_ARRAY_TASK_ID}p" ${FOLDER}/Scripts/List_samples_$RUN.txt)"
RUNDATE="$(date '+%Y-%m-%d')"

# Threads
export THREADS="${SLURM_CPUS_PER_TASK}"
echo "number of threads used ${THREADS}"
# ---------------------------------

# ---------------------------------
# Copy input data to LOCAL_WORK_DIR
# ---------------------------------
cp "${PATH1}"/Fastq/"${SAMPLE}"_R*.fastq.gz "${LOCAL_WORK_DIR}"
cd "${LOCAL_WORK_DIR}"/
gunzip *.fastq.gz

# Generate setting file of the analysis:
printf "Analysis run the: $RUNDATE \n
Working directory: $PWD \n
Paths variables are: group $GROUP project $PROJECT and analyses of the run $RUN \n
Filtering using fastq with a minimum qscore of $QSCORE \n
De novo assembly using Unicycler \n
genomes completeness and contamination with CheckM and BUSCO \n
Annotation using Bakta for genus $GENUS \n"
# ---------------------------------

# ---------------------------------
# Environments
# ---------------------------------
module purge
module load py_env/anaconda3
eval "$(conda shell.bash hook)"
conda activate orthoproka_env
# Include:
# bowtie2=2.5.4
# checkm-genome=1.2.3
# fastp=0.23.4
# unicycler=0.5.1
# SPAdes=4.0.0
# samtools=1.20
# ---------------------------------

# ---------------------------------
# Short read QC
# ---------------------------------
echo "QC and filtering of short reads for sample: $SAMPLE"

fastp \
--in1 "${SAMPLE}_R1.fastq" \
--in2 "${SAMPLE}_R2.fastq" \
--detect_adapter_for_pe \
--length_required 50 \
--qualified_quality_phred "${QSCORE}" \
--low_complexity_filter \
--thread 16 \
--json "${SAMPLE}"_ReportFastp.json \
--html "${SAMPLE}"_ReportFastp.html \
--report_title "$SAMPLE fastq report" \
--out1 "${SAMPLE}_CleanedReads_R1.fastq" \
--out2 "${SAMPLE}_CleanedReads_R2.fastq" \
--unpaired1 "${SAMPLE}_CleanedReads_unpaired.fastq" \
--unpaired2 "${SAMPLE}_CleanedReads_unpaired.fastq" 2>&1 | tee -a "${SAMPLE}_fastp_run${RUNDATE}.log"
# ---------------------------------

# ---------------------------------
# De novo assembly from Illumina reads
# ---------------------------------
echo "De novo assembly with Unicycler for sample: $SAMPLE"

unicycler \
--short1 "${SAMPLE}_CleanedReads_R1.fastq" \
--short2 "${SAMPLE}_CleanedReads_R2.fastq" \
--unpaired "${SAMPLE}_CleanedReads_unpaired.fastq" \
--out "${SAMPLE}"_unicycler_assembly/ \
--min_fasta_length 500 \
--depth_filter 0.25 \
--keep 0 \
--threads "${THREADS}" 2>&1 | tee -a "${SAMPLE}_Unicycler_run${RUNDATE}.log"

mv "${SAMPLE}"_unicycler_assembly/assembly.fasta "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_assembly.fasta"
mv "${SAMPLE}"_unicycler_assembly/assembly.gfa "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_assembly.gfa"
mv "${SAMPLE}"_unicycler_assembly/unicycler.log "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_unicycler.log"
# ---------------------------------

# ---------------------------------
# Quality average coverage
# ---------------------------------
echo "Mapping back reads against assembly for sample: $SAMPLE"

bowtie2-build "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_assembly.fasta" ./"${SAMPLE}"_assembly

bowtie2 \
-1 "${SAMPLE}_CleanedReads_R1.fastq" \
-2 "${SAMPLE}_CleanedReads_R2.fastq" \
-U "${SAMPLE}_CleanedReads_unpaired.fastq" \
-x ./"${SAMPLE}"_assembly \
--very-sensitive \
--dovetail \
--time \
--threads "${THREADS}" \
-S "${SAMPLE}_assembly.sam" 2>&1 | tee -a "${SAMPLE}_Bowtie2Assembly_run${RUNDATE}.log"

echo "Generate coverage statistics"

samtools view --threads 96 -S --bam "${SAMPLE}_assembly.sam" -o "${SAMPLE}_assembly.bam"
samtools sort --threads 96 "${SAMPLE}_assembly.bam" -o "${SAMPLE}_assembly.sorted.bam"
samtools index "${SAMPLE}_assembly.sorted.bam"
samtools depth "${SAMPLE}_assembly.sorted.bam" | \
awk '{sum+=$3; count++} END {if (count>0) print sum/count; else print "No data"}' > "${SAMPLE}"_MeanDepthCoverage.txt

# Klebsiella genome OK: - contigs <300
#                       - dead ends <200
#                       - N50 >50,000
#                       - average coverage >30x
#                       - genome size 4,969,898 to 6,132,846 bp
#                       - completeness >95%
#                       - contamination <1.5%
# ---------------------------------

# ---------------------------------
# Taxonomic Profile
# ---------------------------------
echo "Starting taxonomic profile for sample $SAMPLE"

conda deactivate
conda activate MTX_env
# include:
# Kraken2=2.1.3
# KrakenTools=1.2
# Krona=2.8.1

kraken2 \
--db "${KRAKENDB}" \
--memory-mapping \
--threads "${THREADS}" \
--minimum-hit-groups 3 \
--output "${SAMPLE}_Kraken2.tsv" \
--report "${SAMPLE}.k2report" \
"${SAMPLE}"_unicycler_assembly/"${SAMPLE}_assembly.fasta" 2>&1 | tee -a "${SAMPLE}_Kraken2.log"

# Kraken2 Krona
kreport2krona.py \
-r "${SAMPLE}.k2report" \
-o "${SAMPLE}_Kraken2_Krona.txt"

ktImportText "${SAMPLE}_Kraken2_Krona.txt" \
-o "${SAMPLE}_Kraken2_Krona.html"
# ---------------------------------

# ---------------------------------
# Plasmid contigs detection et suppression
# ---------------------------------
# include:
# PLASMe.py=1.1

echo "Plasmid contig detection: $SAMPLE"

conda deactivate
conda activate plasme_env
# include:
# PLASMe=1.1
# seqkit=2.9.0

sed -i.bak "s/>/>contig_/" "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_assembly.fasta"

python /PathToDatabase/Logiciels/PLASMe/PLASMe.py \
"${SAMPLE}"_unicycler_assembly/"${SAMPLE}_assembly.fasta" \
"${SAMPLE}"_predicted_plasmids.fasta \
--mode balance \
--thread "${THREADS}" \
--database /PathToDatabase/Logiciels/PLASMe/DB/ \
--temp "${SAMPLE}"_temp

awk -F '\t' '{print $1}' "${SAMPLE}"_predicted_plasmids.fasta_report.csv | sed '1d' > "${SAMPLE}"_list_contig_plasme.txt

seqkit grep -c -v -f "${SAMPLE}"_list_contig_plasme.txt "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_assembly.fasta" > "${SAMPLE}"_unicycler_assembly/"${SAMPLE}"_assembly_chrom.fasta
# ---------------------------------

# ---------------------------------
# Genome annotation
# ---------------------------------
conda deactivate
conda activate bakta_env
# Include:
# bakta=1.11.0

echo "Annotation of chromosome sample: $SAMPLE"

bakta \
--db "${BAKTADB}" \
"${SAMPLE}"_unicycler_assembly/"${SAMPLE}"_assembly_chrom.fasta \
--prefix "${SAMPLE}"_chrom \
--genus "${GENUS}" \
--output "${SAMPLE}"_chrom_bakta/ 2>&1 | tee -a "${SAMPLE}_chrom_bakta_run${RUNDATE}.log"

python "${SCRIPT}"/convert_gbff_to_gbk.py -input "${SAMPLE}"_chrom_bakta/"${SAMPLE}"_chrom.gbff -output "${SAMPLE}"_chrom_bakta/"${SAMPLE}"_chrom.gbk

echo "Add pseudogene tag in sequences header"

awk -F'\t|;' '$0 ~ /pseudo=True/ {for (i=1; i<=NF; i++) if ($i ~ /^ID=/) print substr($i, 4)}' "${SAMPLE}"_chrom_bakta/"${SAMPLE}"_chrom.gff3 > "${SAMPLE}"_chrom_bakta/"${SAMPLE}"_pseudogene_ids.txt

if [[ ! -s "${SAMPLE}_chrom_bakta/${SAMPLE}_pseudogene_ids.txt" ]]; then
    echo "No chromosomic pseudogenes found by Bakta"
else
  awk 'BEGIN {while ((getline < "'"${SAMPLE}_chrom_bakta/${SAMPLE}_pseudogene_ids.txt"'") > 0) ids[$1] = 1; close("'"${SAMPLE}_chrom_bakta/${SAMPLE}_pseudogene_ids.txt"'")}{if ($0 ~ /^>/) {match($0, /^>([^ ]+)/, arr);if (arr[1] in ids) print $0 " [pseudogene]"; else print $0;} else { print $0;}}' "${SAMPLE}"_chrom_bakta/"${SAMPLE}"_chrom.ffn > "${SAMPLE}"_chrom_bakta/"${SAMPLE}"_chrom_edited.ffn
fi

echo "Annotation of plasmid sample: $SAMPLE"

bakta \
--db "${BAKTADB}" \
"${SAMPLE}"_predicted_plasmids.fasta \
--prefix "${SAMPLE}"_plasmid \
--genus "${GENUS}" \
--output "${SAMPLE}"_plasmid_bakta/ 2>&1 | tee -a "${SAMPLE}_plasmid_bakta_run${RUNDATE}.log"

python "${SCRIPT}"/convert_gbff_to_gbk.py -input "${SAMPLE}"_plasmid_bakta/"${SAMPLE}"_plasmid.gbff -output "${SAMPLE}"_plasmid_bakta/"${SAMPLE}"_plasmid.gbk

echo "Add pseudogene tag in sequences header"

awk -F'\t|;' '$0 ~ /pseudo=True/ {for (i=1; i<=NF; i++) if ($i ~ /^ID=/) print substr($i, 4)}' "${SAMPLE}"_plasmid_bakta/"${SAMPLE}"_plasmid.gff3 > "${SAMPLE}"_plasmid_bakta/"${SAMPLE}"_pseudogene_ids.txt

if [[ ! -s "${SAMPLE}_chrom_bakta/${SAMPLE}_pseudogene_ids.txt" ]]; then
    echo "No plasmid pseuodgenes found by Bakta"
else
  awk 'BEGIN {while ((getline < "'"${SAMPLE}_plasmid_bakta/${SAMPLE}_pseudogene_ids.txt"'") > 0) ids[$1] = 1; close("'"${SAMPLE}_plasmid_bakta/${SAMPLE}_pseudogene_ids.txt"'")}{if ($0 ~ /^>/) {match($0, /^>([^ ]+)/, arr);if (arr[1] in ids) print $0 " [pseudogene]"; else print $0;} else { print $0;}}' "${SAMPLE}"_plasmid_bakta/"${SAMPLE}"_plasmid.ffn > "${SAMPLE}"_plasmid_bakta/"${SAMPLE}"_plasmid_edited.ffn
fi
# ---------------------------------

# ---------------------------------
# Genome completeness contamination
# ---------------------------------
echo "Genome completeness and contamination of sample: $SAMPLE"

conda deactivate
conda activate orthoproka_env

checkm lineage_wf \
--extension fasta \
"${SAMPLE}"_unicycler_assembly/ \
--tab_table \
--threads "${THREADS}" \
"${SAMPLE}"_checkm/

conda deactivate
conda activate BUSCO_env
# Include:
# busco=5.8.2

busco \
--in "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_assembly.fasta" \
--mode genome \
--lineage_dataset /PathToDatabase/Databases/BUSCO/lineages/enterobacterales_odb12/ \
--out "${SAMPLE}"_BUSCO/ \
--cpu "${THREADS}"

python3 /PathToDatabase/Conda_env/BUSCO_env/bin/generate_plot.py --working_directory "${SAMPLE}"_BUSCO/
mv "${SAMPLE}"_BUSCO/busco_figure.png "${SAMPLE}"_BUSCO/"${SAMPLE}"_busco_figure.png
# ---------------------------------

# ---------------------------------
# Output directories and Move data
# ---------------------------------
if [[ ! -d "${FOLDER}/CleanedReads_Illumina" ]]; then
   mkdir -p "${FOLDER}/CleanedReads_Illumina"
fi

mv "${SAMPLE}"_CleanedReads_*.fastq "${FOLDER}/CleanedReads_Illumina/"
mv "${SAMPLE}"_ReportFastp.html "${FOLDER}/CleanedReads_Illumina/"

if [[ ! -d "${FOLDER}/Kraken2" ]]; then
   mkdir -p "${FOLDER}/Kraken2"
fi

mv "${SAMPLE}_Kraken2.tsv" "${FOLDER}/Kraken2"
mv "${SAMPLE}.k2report" "${FOLDER}/Kraken2"
mv "${SAMPLE}_Kraken2_Krona.html" "${FOLDER}/Kraken2"
mv "${SAMPLE}_Kraken2.log" "${FOLDER}/Kraken2"

if [[ ! -d "${FOLDER}/Assembly_Unicycler" ]]; then
   mkdir -p "${FOLDER}/Assembly_Unicycler"
fi

mv "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_assembly.fasta" "${FOLDER}/Assembly_Unicycler"
mv "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_assembly.gfa" "${FOLDER}/Assembly_Unicycler"
mv "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_unicycler.log" "${FOLDER}/Assembly_Unicycler"
mv "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_assembly_chrom.fasta" "${FOLDER}/Assembly_Unicycler"
mv "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_assembly.fasta.bak" "${FOLDER}/Assembly_Unicycler"

if [[ ! -d "${FOLDER}/PLASMe" ]]; then
   mkdir -p "${FOLDER}/PLASMe"
fi

mv "${SAMPLE}_predicted_plasmids.fasta" "${FOLDER}/PLASMe/"
mv "${SAMPLE}_predicted_plasmids.fasta_report.csv" "${FOLDER}/PLASMe/"

if [[ ! -d "${FOLDER}/CheckM" ]]; then
   mkdir -p "${FOLDER}/CheckM"
fi

mv "${SAMPLE}"_checkm/storage/bin_stats_ext.tsv "${FOLDER}"/CheckM/"${SAMPLE}"_qa_statistics.txt
mv "${SAMPLE}"_checkm/storage/bin_stats.analyze.tsv "${FOLDER}"/CheckM/"${SAMPLE}"_general_statistics.txt

if [[ ! -d "${FOLDER}/BUSCO" ]]; then
   mkdir -p "${FOLDER}/BUSCO"
fi

mv "${SAMPLE}"_BUSCO/short_summary*.txt "${FOLDER}"/BUSCO/"${SAMPLE}"_short_summary.txt
mv "${SAMPLE}"_BUSCO/"${SAMPLE}"_busco_figure.png "${FOLDER}"/BUSCO/"${SAMPLE}"_busco_figure.png

if [[ ! -d "${FOLDER}/Bakta" ]]; then
   mkdir -p "${FOLDER}/Bakta"
fi

mv "${SAMPLE}"_chrom_bakta "${FOLDER}/Bakta"
mv "${SAMPLE}"_plasmid_bakta "${FOLDER}/Bakta"

if [[ ! -d "${FOLDER}/Bowtie2" ]]; then
   mkdir -p "${FOLDER}/Bowtie2"
fi

mv "${SAMPLE}_assembly.sam" "${FOLDER}/Bowtie2"
mv "${SAMPLE}_assembly.bam" "${FOLDER}/Bowtie2"
mv "${SAMPLE}"_assembly.sorted.ba* "${FOLDER}/Bowtie2"
mv "${SAMPLE}_MeanDepthCoverage.txt" "${FOLDER}/Bowtie2"
mv "${SAMPLE}_Bowtie2Assembly_run${RUNDATE}.log" "${FOLDER}/Bowtie2"
# ---------------------------------

# ---------------------------------
# Graph and Statistic assembly
# ---------------------------------
conda deactivate
conda activate bandage_env
# include:
# bandage=0.9.0

echo "Calculate statistics and make an image of Unicycler assembly for sample: $SAMPLE"

cd "${FOLDER}/Assembly_Unicycler"

Bandage info "${SAMPLE}_assembly.gfa" > "${SAMPLE}_Bandage_statistics.temp"
grep -E 'Node count:|Edge count:|Smallest edge overlap \(bp\):|Largest edge overlap \(bp\):|Total length \(bp\):|Total length no overlaps \(bp\):|Dead ends:|Percentage dead ends:|Connected components:|Largest component \(bp\):|Total length orphaned nodes \(bp\):|N50 \(bp\):|Shortest node \(bp\):|Lower quartile node \(bp\):|Median node \(bp\):|Upper quartile node \(bp\):|Longest node \(bp\):|Median depth:|Estimated sequence length \(bp\):' "${SAMPLE}_Bandage_statistics.temp" | awk '{print $NF}' > "${SAMPLE}_Bandage_statistics.temp2"
#rm "${SAMPLE}"_unicycler_assembly/"${SAMPLE}_Bandage_statistics.temp"

Bandage image "${SAMPLE}_assembly.gfa" "${SAMPLE}_assembly.svg"
# ---------------------------------

# ---------------------------------
# Cleaning Working Directory
# ---------------------------------
ls -R > "${FOLDER}/Scripts/List_files_remaining_in_LocalWorkingDir_for_${SAMPLE}_run${RUNDATE}.txt"
rm -R "${LOCAL_WORK_DIR}"/*
# ---------------------------------

# ---------------------------------
mv "${FOLDER}"/Scripts/P01_DeNovoAssembly_Annotation."${SLURM_ARRAY_TASK_ID}".* "${FOLDER}/Scripts/Sbatch_log"
rm -f "${FOLDER}"/Scripts/P01_DeNovoAssembly_Annotation.*.*.out
# ---------------------------------
