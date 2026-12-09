# Prokaryotic Pangenome Analysis Pipeline

A  pipeline for prokaryotic comparative genomics based on Illumina sequencing data, from paired-end FASTQ files to genome assembly, annotation, pangenome analysis, ortholog identification, multiple sequence alignment (MSA), and phylogenetic analysis.

The pipeline is designed to run on a High-Performance Computing (HPC) environment using the SLURM workload manager.

## Overview

The pipeline is organized into multiple analysis steps:

1. **De novo genome assembly and annotation** – Assembly of Illumina sequencing reads and genome annotation.
2. **Pangenome and ortholog analysis** – Identification of orthologous genes and pangenome reconstruction using Panaroo.
3. **MSA and phylogenetic analysis** – Alignment of gene sequences, sequence quality assessment, recombination analysis, evolutionary statistics and gene tree construction.
4. **Selection analysis** – Detection of gene positive selection using HyPhy.
5. **COG classification** – Functional classification of genes based on Clusters of Orthologous Groups (COGs).

The workflow is controlled through a central configuration script, allowing users to select the analysis steps and customize the main parameters.

## Pipeline structure

| Script | Description |
|---|---|
| `Config_Pipeline_Pangenome_Prokaryote_Template.sh` | Central configuration and SLURM job submission |
| `List_samples_RUN.txt` |  List of sample in text format |
| `P01_DeNovoAssembly_Annotation_Template.sh` | De novo genome assembly and annotation |
| `P02_Orthologs_Template.sh` | Pangenome reconstruction and ortholog identification using Panaroo |
| `P03_MSA_QC_GeneTree_Template.sh` | Multiple sequence alignment, sequence QC and gene tree construction |
| `P04_SelectionTest_Template.sh` | Molecular selection analysis using HyPhy |
| `P05_COGclassifier_pangenome_Template.sh` | COG functional classification of pangenome genes |

**Note:** The configuration script references the five analysis scripts above. All corresponding scripts must be available in the `Scripts/` directory to run the selected analyses.

## Requirements

### Computing environment

- Linux environment
- HPC cluster with SLURM workload manager
- Sufficient CPU, RAM and storage resources for genome assembly and comparative genomics
- Access to Illumina paired-end sequencing data

### Software

The exact software dependencies and versions should be documented in the individual analysis scripts and their associated environments.

The configuration script uses SLURM for job submission and `dos2unix` to normalize the sample list file.

The analysis workflow also refers to the following tools.

- Panaroo – Pangenome analysis and ortholog identification
- TranslatorX – Codon-aware multiple sequence alignment
- HyPhy – Molecular selection analysis
- IQ-TREE – Phylogenetic inference
- Bakta – Genome annotation
- Fastp – Read quality filtering

For de novo assembly, genome annotation, quality check, and species taxonomic verification:
- bowtie2=2.5.4
- checkm-genome=1.2.3
- fastp=0.23.4
- unicycler=0.5.1
- SPAdes=4.0.0
- samtools=1.20
- Kraken2=2.1.3
- Krona=2.8.1
- PLASMe.py=1.1
- seqkit=2.9.0
- bakta=1.11.0
- busco=5.8.2
- bandage=0.9.0

For pangenome and ortholog analysis:
- pyani=0.2.13.1
- csvtk=0.30.0
- panaroo=1.5.2
- iqtree=2.4.0

For ortholog identification,  MSA, recombination, mutation rate, and phylogenetic analysis :
- mafft=7.520
- phipack=1.1
- KaKs_Calculator=2.0

For positive selection tests:
- newick_utils=1.6
- hyphy=2.5.65

For COG classification:
-  cogclassifier=2.0.0

Additional software may be required depending on the implementation of each analysis step.

## Input data organization

The pipeline expects a project directory containing the Illumina sequencing data and the analysis scripts.

Example directory structure:

```text
GROUP
└── PROJECT/
     ├── Output_Illumina/
     │   └── RUN/
     │       └── Fastq/
     │           ├── Sample1_R1.fastq.gz
     │           ├── Sample1_R2.fastq.gz
     │           ├── Sample2_R1.fastq.gz
     │           └── Sample2_R2.fastq.gz
     │
     └── Scripts/
         ├── Config_Pipeline_Pangenome_Prokaryote_Template.sh
         ├── P01_DeNovoAssembly_Annotation_Template.sh
         ├── P02_Orthologs_Template.sh
         ├── P03_MSA_QC_GeneTree_Template.sh
         ├── P04_SelectionTest_Template.sh
         ├── P05_COGclassifier_pangenome_Template.sh
         └── List_samples_RUN.txt
  ```


Replace `RUN` with the actual sequencing run identifier.

### Sample list

The sample list must be named: `List_samples_RUN.txt`

Each line should contain one sample identifier corresponding to the FASTQ filenames.
Sample names must:
- Start with a letter (A–Z or a–z).
- Contain no spaces.
- Contain no underscores.

The order of samples in the list must correspond to the SLURM array indices used for job submission.

## Configuration

Before running the pipeline, edit the configuration variables in: `Config_Pipeline_Pangenome_Prokaryote_Template.sh`

The configuration script currently provides the following options:

| Value | Analysis |
|---|---|
| `all` | Complete workflow (Steps 1–3 as currently implemented) |
| `step_1` | De novo genome assembly and annotation |
| `step_2` | Pangenome and ortholog analysis |
| `step_3` | MSA, sequence QC and gene tree construction |
| `step_4` | Positive selection analysis using HyPhy |
| `step_5` | COG classification |

**Important:** Although additional analyses are referenced in the configuration script, the `all` option currently submits only Steps 1–3. Steps 4 and 5 must be run separately.

## Running the pipeline

Navigate to the `Scripts/` directory and execute:

```bash
bash Config_Pipeline_Pangenome_Prokaryote_Template.sh
```

The configuration script submits jobs to SLURM using `sbatch`.
The actual job dependencies and execution order depend on the selected workflow and the configuration script implementation.

## Expected outputs

The precise output directories and file names are defined in the individual analysis scripts.

Typical expected outputs include:

- Quality-filtered Illumina reads.
- De novo assembled genomes.
- Annotated genome files.
- Pangenome and ortholog tables.
- Core and pan-gene sequence alignments.
- Gene phylogenetic trees.
- Molecular selection analysis results.
- COG functional classification results.


## Important

- Verify that all FASTQ files correspond to the sample identifiers in `List_samples_RUN.txt`.
- Ensure that paired-end R1 and R2 files are correctly named.
- Check that the SLURM array indices match the sample list.
- Verify that all required scripts are available.
- Review job dependencies before submitting downstream analyses.
