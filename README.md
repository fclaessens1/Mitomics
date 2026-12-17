# Mitomics v1.0

Mitomics is a pipeline used for alignment and variant calling of mitochondrial DNA (mtDNA) according to the forensic 
guidelines, with alignment of insertions and deletions to the right (3' end). The pipeline uses an alignment strategy in 
which mitochondrial reads are first extracted from BAM files. Following extraction of the mtDNA reads are aligned to the 
revised Cambridge Reference Sequence (rCRS) (*alignment step 1*). These reads are then used to make a sample-specific 
consensus sequence. The original mtDNA reads are then aligned to this sample-specific consensus sequence (*alignment 
step 2*) and subsequently realigned to the rCRS for variant calling (*alignment step 3*). This three-stage alignment 
approach is intended to reduce interference from nuclear mitochondrial DNA segments (NUMTs) during mitochondrial variant 
calling **[1–3]**.

## Requirements
The Mitomics pipeline requires the following software:
- GATK: 4.2.0.0
- SAMtools: 1.18
- BWA: 07.7.17
- BCFtools: 1.20
- Reference `rCRS.fa` file

## Installation
The Mitomics pipeline consists of 5 steps and 8 scripts, with 4 different script options in step 3. 

- **Step 1: Extract mtDNA reads.**

`1_Mitomics_filter_chrM.sh`

- **Step 2: Removal of duplicate reads (RDR).** | Optional step.

`2_Mitomics_RDR.sh`

- **Step 3: Processing and alignment of reads prior to variant calling.**

`3_Mitomics_noRDR_paired-end.sh`, `3_Mitomics_noRDR_single-end.sh`, `3_Mitomics_RDR_paired-end.sh`, 
`3_Mitomics_RDR_single-end.sh`

- **Step 4: Variant calling.**

`4_Mitomics_VariantCalling.sh`

- **Step 5: Processing and filtering of variant calls.**

`5_Mitomics_split_VCFtoReadable.sh`

```
 Graphical overview of the Mitomics workflow:
 
 GRCh38 BAM files
        │
        ▼
Step 1: Extract chrM reads
        │
        ▼
mtDNA BAM files
        │
        ├───────────────┐
        │               │
        ▼               ▼
   Without RDR       With RDR
        │               │
        │          Step 2: Remove
        │          duplicate reads
        │               │
        └───────┬───────┘
                ▼
Step 3: Process and align to rCRS
                │
                ▼
Step 4: Variant calling
                │
                ▼
Step 5: Filter/process variants
                │
                ▼
        Final variant list
```

## Input
The pipeline is designed to process `.bam` files from shotgun sequencing that have been aligned to GRCh38 (hg38). 
Scripts for both paired-end and single-end sequencing data are available.

## Usage
**Always download or clone the scripts and locate them in the correct working directory**. All 
scripts are designed to loop through all applicable files in the specified folder and process them sequentially.

Scripts for steps 1, 3 and 5 are run in the terminal:

```
cd path/to/your/folder/
./Script_name
```

Scripts for steps 2 and 4 are run in `GATK4-2-0-0`:

```
cd path/to/your/folder/
./Script_name
```
### Working directory without removal of duplicate reads

```
Original BAMs
└── Step 1
    └── mtDNA BAMs
        └── Step 3
            └── final_bams
                ├── Step 4
                │   └── variant_calls
                │       └── processed (after Step 5)
                └── Step 5
```

### Working directory with removal of duplicate reads

```
Original BAMs
└── Step 1
    └── mtDNA BAMs
        └── Step 2
            └── dedup_bams
                └── Step 3
                    └── final_bams
                        ├── Step 4
                        │   └── variant_calls
                        │       └── processed (after Step 5)
                        └── Step 5
```


## Pipeline steps | Details

### Step 1: Extract mtDNA reads
Script: `1_Mitomics_filter_chrM.sh`

This script extracts reads mapping to the mitochondrial chromosome (chrM) from all BAM files in the specified input 
folder using SAMtools. The extracted reads are written to a new BAM file and indexed for use in subsequent steps of the 
pipeline.

Input: GRCh38-aligned `.bam` files

Output: For each input BAM file:
- a chrM-only BAM file `_chrM.bam`
- a corresponding BAM index `_chrM.bam.bai`

***Note:*** The mitochondrial chromosome name may differ between BAM files. The script is set to **chrM** by default, 
but this can be modified to match the chromosome naming convention used in the input BAM files (e.g., chrMT, MT).

### Step 2: Removal of duplicate reads (RDR)
Script: `2_Mitomics_RDR.sh`

This optional script removes duplicate reads from the BAM files using GATK MarkDuplicates. The original BAM files are 
not modified. For each input BAM file, a deduplicated BAM file and a duplicate-read metrics file are generated.

Input: chrM-only `.bam` files from Step 1

Output: For each input BAM file:
- a deduplicated BAM file `_rmdup.bam` in the `dedup_bams` folder 
- a duplicate-read metrics file `_rmdup_metrics.txt` in the `metrics` folder

### Step 3: Processing and alignment of reads prior to variant calling
Scripts: `3_Mitomics_noRDR_paired-end.sh`, `3_Mitomics_noRDR_single-end.sh`, `3_Mitomics_RDR_paired-end.sh` and 
`3_Mitomics_RDR_single-end.sh`

In Step 3 reads are first aligned to the revised Cambridge Reference Sequence (rCRS) to generate a sample-specific 
consensus sequence. The reads are then remapped to this sample-specific consensus and subsequently realigned to the rCRS
for final variant calling.

Four scripts are provided depending on the sequencing data and whether duplicate reads have been removed:
```
Script	                            Sequencing type	    Duplicate removal
3_Mitomics_noRDR_paired-end.sh	    Paired-end	            No
3_Mitomics_noRDR_single-end.sh	    Single-end	            No
3_Mitomics_RDR_paired-end.sh	    Paired-end	            Yes
3_Mitomics_RDR_single-end.sh	    Single-end	            Yes
```
***Note:*** Remember to include the path to your reference `.fa` file on line 37 (noRDR) or 39 (RDR) of the script. 

Input:
- Without RDR: chrM-only `bam` files from Step 1. 
- With RDR: deduplicated BAM files `_rmdup.bam` from Step 2

Output: For each sample:
- intermediate `fastq` and alignment files
- a sample-specific consensus `fasta` file
- a final sorted and indexed `bam` file in `final_bams` - used as input for Step 4
- alignment statistics in `logs`

### Step 4: Variant calling
Script: `4_Mitomics_VariantCalling.sh`

This script performs mitochondrial variant calling on the final BAM files generated in Step 3. GATK Mutect2 is run in 
`mitochondrial mode` and restricted to the mitochondrial chromosome (chrM). The resulting variant calls are subsequently 
filtered using GATK `FilterMutectCalls` with mitochondrial-specific filtering.

Only BAM files ending in _consensus_sorted_rCRS_sorted.bam are processed.

***Note:*** Remember to include the path to your reference `.fa` file on line 29 of the script. 

Input: Final consensus-remapped and sorted `.bam` files from Step 3

Output: For each sample:
- an unfiltered Mutect2 VCF `.vcf.gz`
- a filtered VCF `.filtered.vcf.gz`
- a Mutect2 log file `.mutect2.log`
- a FilterMutectCalls log file `.filter.log`

All output files are stored in the `variant_calls` folder.

### Step 5: Filter/process variants
Script: `5_Mitomics_split_VCFtoReadable.sh`

This script processes the filtered VCF files generated in Step 4 and converts the variant calls into readable TSV files
and a merged CSV summary file. The script performs the following
processing steps:
1) Splits multiallelic VCF records into individual records.
2) Extracts relevant variant information, including chromosome, position, reference allele, alternate allele, filter 
status, quality, read depth (DP), and allele frequency (AF).
3) Applies reporting thresholds of **DP ≥ 20** and **AF ≥ 0.10 (10%)**.
4) Splits multi-nucleotide variants (MNVs) into individual nucleotide changes.
5) Converts heteroplasmic SNPs and MNVs with AF **between 0.10 and 0.90** to the corresponding IUPAC ambiguity code.
6) Converts selected indel positions from VCF left-aligned positions to the corresponding right-aligned forensic positions.
7) Generates a processed TSV file for each sample.
8) Combines all sample TSV files into a single CSV summary file.

***Note:*** The default reporting thresholds are **DP ≥ 20** and **AF ≥ 0.10 (10%)**. These thresholds can be modified 
in the script. 

Input: Filtered Mutect2 VCF files from Step 4 `.filtered.vcf.gz`

Output:
- normalized/split VCF files in the `variant_calls` folder 
- one processed TSV file per sample in the `processed.20-10` folder
- one merged CSV summary file: `all_samples.summary.20-10.csv`

## Author
Developed by:
```
Floor Claessens in collabroation with BioInformatic Science Support (BISS)
Copenhagen University
Faculty of Health Sciences
Department of Forensic Medicine
Section of Forensic Genetics
https://retsmedicin.ku.dk/english/
```

## Support 
For questions, suggestions or comments, please contact Floor Claessens (floor.claessens@sund.ku.dk).

## License and citation
License can be found at: https://github.com/fclaessens1/Mitomics/blob/main/LICENSE.md

## References
**[1]** Ring JD, Sturk‐Andreaggi K, Alyse Peck M, Marshall C. Bioinformatic removal of NUMT‐associated variants in 
mitotiling next‐generation sequencing data from whole blood samples. Electrophoresis. 2018;39(21):2785–97. 
https://doi.org/10.1002/elps.201800135.

**[2]** Sturk-Andreaggi K, Ring JD, Ameur A, Gyllensten U, Bodner M, Parson W, et al. The Value of Whole-Genome 
Sequencing for Mitochondrial DNA Population Studies: Strategies and Criteria for Extracting High-Quality Mitogenome 
Haplotypes. Int J Mol Sci. 2022;23(4):2244. https://doi.org/10.3390/ijms23042244.

**[3]** Sturk-Andreaggi K, Bodner M, Ring JD, Ameur A, Gyllensten U, Parson W, et al. Complete Mitochondrial DNA Genome 
Variation in the Swedish Population. Genes (Basel). 2023;14(11):1989. https://doi.org/10.3390/genes14111989.
