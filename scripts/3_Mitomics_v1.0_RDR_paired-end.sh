#!/bin/bash

#########################################################################
# Purpose:
# Process duplicate-removed paired-end mitochondrial BAM files through a
# consensus-based remapping workflow before final variant calling.
#
# This script is specifically intended to process BAM files produced by
# the preceding duplicate-removal step using GATK MarkDuplicates.
#
# Workflow:
#   1. Sort the input BAM by read name
#   2. Convert the BAM to paired-end FASTQ
#   3. Map reads to the rCRS reference
#   4. Process, sort, and index the aligned BAM
#   5. Generate a sample-specific consensus sequence
#   6. Index the consensus sequence
#   7. Remap the reads to the sample-specific consensus
#   8. Convert the consensus alignment back to FASTQ
#   9. Remap these reads to the rCRS with a read group
#  10. Generate the final sorted and indexed BAM for variant calling
#
# Input:
#   Paired-end  BAM files ending in _rmdup.bam.
#
# Output:
#   logs/       -> flagstat reports
#   fastq/      -> FASTQ files generated during the workflow
#   aligned/    -> intermediate SAM files
#   consensus/  -> sample-specific consensus FASTA files
#   final_bams/ -> final BAM files used for downstream variant calling
#
# Note:
#   Only _rmdup.bam files are processed. Other BAM files in the directory
#   are ignored. The original _rmdup.bam files are not modified.
#########################################################################

# Path to the revised Cambridge Reference Sequence (rCRS) - TO BE FILLED IN
REF_RCRS= 

# Create output directories if they do not already exist
mkdir -p logs fastq aligned consensus final_bams

# Loop through all BAM files in the current directory
for BAM in *_rmdup.bam; do

    # Extract the sample ID from the BAM filename.
  SAMPLE_ID=$(basename "$BAM" .bam)
  
    # Report which sample and BAM file are currently being processed
  echo "Processing deduplicated sample: $SAMPLE_ID (from $BAMFILE)"

    ######################################################################
    # Step 1: Sort BAM by read name
    #
    # Name sorting is required before converting the BAM to paired-end
    # FASTQ so that reads belonging to the same pair are grouped together.
    ######################################################################
	
  samtools sort -n -o ${SAMPLE_ID}_sorted.bam "$BAM"

    ######################################################################
    # Step 2: Convert the name-sorted BAM to paired-end FASTQ
    #
    # -1 = FASTQ file containing read 1
    # -2 = FASTQ file containing read 2
    # -0 = discard reads that are not part of a pair
    # -s = discard singleton reads
    #
    # Only properly paired reads are therefore written to R1/R2 FASTQ
    # files.
    ######################################################################
	
  samtools fastq -1 fastq/${SAMPLE_ID}_R1.fastq -2 fastq/${SAMPLE_ID}_R2.fastq \
    -0 /dev/null -s /dev/null ${SAMPLE_ID}_sorted.bam

    ######################################################################
    # Step 3: Map paired-end FASTQ reads to the rCRS
    #
    # -t 12 = use 12 threads
    #
    # The SAM output contains the alignment of the original reads against
    # the rCRS reference.
    ######################################################################
	
  bwa mem -t 12 "$REF_RCRS" fastq/${SAMPLE_ID}_R1.fastq fastq/${SAMPLE_ID}_R2.fastq \
    > aligned/${SAMPLE_ID}_sorted_rCRS.sam

    ######################################################################
    # Step 4: Convert the SAM alignment to BAM 
	# Step 5: Sort and index the rCRS-aligned BAM
    ######################################################################
	
  samtools view -Sb aligned/${SAMPLE_ID}_sorted_rCRS.sam > ${SAMPLE_ID}_sorted_rCRS.bam
  samtools sort ${SAMPLE_ID}_sorted_rCRS.bam -o ${SAMPLE_ID}_sorted_rCRS_sorted.bam
  samtools index ${SAMPLE_ID}_sorted_rCRS_sorted.bam
  
    ######################################################################
    # Step 6: Generate alignment statistics
    #
    # flagstat provides a summary of the number of mapped, unmapped,
    # paired, properly paired, and other alignment statistics.
    ######################################################################
  
  samtools flagstat ${SAMPLE_ID}_sorted_rCRS.bam > logs/${SAMPLE_ID}_sorted_rCRS.flagstat.txt

    ######################################################################
    # Step 7: Generate a sample-specific consensus sequence
    #
    # The consensus sequence is generated from the reads aligned to the
    # rCRS. This creates a sample-specific mitochondrial reference that
    # will subsequently be used for remapping.
    #
    # -f fasta = output the consensus in FASTA format
    ######################################################################

  samtools consensus -f fasta ${SAMPLE_ID}_sorted_rCRS_sorted.bam \
    -o consensus/${SAMPLE_ID}_conc.fa

    ######################################################################
    # Step 8: Index the consensus FASTA
    #
    # BWA index is required to use the consensus sequence as a mapping
    # reference.
    #
    # samtools faidx creates the FASTA index required by samtools.
    ######################################################################
	
  bwa index consensus/${SAMPLE_ID}_conc.fa
  samtools faidx consensus/${SAMPLE_ID}_conc.fa

    ######################################################################
    # Step 9: Remap the paired-end FASTQ reads to the sample consensus
    #
    # The same original paired-end reads are now mapped against the
    # sample-specific consensus sequence rather than the rCRS.
    ######################################################################
	
  bwa mem -t 12 consensus/${SAMPLE_ID}_conc.fa \
    fastq/${SAMPLE_ID}_R1.fastq fastq/${SAMPLE_ID}_R2.fastq \
    > aligned/${SAMPLE_ID}_consensus.sam

    ######################################################################
    # Step 10: Convert the consensus alignment to BAM and name-sort it
    ######################################################################
	
  samtools view -Sb aligned/${SAMPLE_ID}_consensus.sam > ${SAMPLE_ID}_consensus.bam
  samtools sort -n -o ${SAMPLE_ID}_consensus_sorted.bam ${SAMPLE_ID}_consensus.bam
  
    ######################################################################
    # Step 11: Generate alignment statistics for the consensus alignment
    ######################################################################
	
  samtools flagstat ${SAMPLE_ID}_consensus.bam > logs/${SAMPLE_ID}_consensus.flagstat.txt

    ######################################################################
    # Step 12: Convert the consensus-aligned BAM back to paired-end FASTQ
    #
    # These FASTQ files contain the reads after the intermediate
    # consensus-based mapping step and are used for the final mapping
    # back to the rCRS.
    ######################################################################
	
  samtools fastq -1 fastq/${SAMPLE_ID}_conc_R1.fastq -2 fastq/${SAMPLE_ID}_conc_R2.fastq \
    -0 /dev/null -s /dev/null ${SAMPLE_ID}_consensus_sorted.bam

    ######################################################################
    # Step 13: Final mapping to the rCRS
    #
    # The consensus-derived FASTQ files are mapped back to the rCRS.
    #
    # -R = add a read-group header
    # ID = read-group identifier
    # SM = sample name
    #
    # The sample ID is inserted automatically from the BAM filename.
    ######################################################################
	
  bwa mem -t 12 -R "@RG\tID:1\tSM:${SAMPLE_ID}" "$REF_RCRS" \
    fastq/${SAMPLE_ID}_conc_R1.fastq fastq/${SAMPLE_ID}_conc_R2.fastq \
    > aligned/${SAMPLE_ID}_consensus_sorted_rCRS.sam

    ######################################################################
    # Step 14: Convert the final SAM to BAM
	# Step 15: Sort and index the final BAM
    ######################################################################
	
  samtools view -Sb aligned/${SAMPLE_ID}_consensus_sorted_rCRS.sam > ${SAMPLE_ID}_consensus_sorted_rCRS.bam
  samtools sort ${SAMPLE_ID}_consensus_sorted_rCRS.bam -o final_bams/${SAMPLE_ID}_consensus_sorted_rCRS_sorted.bam
  samtools index final_bams/${SAMPLE_ID}_consensus_sorted_rCRS_sorted.bam
    
	######################################################################
    # Step 16: Generate final alignment statistics
    ######################################################################
	
  samtools flagstat ${SAMPLE_ID}_consensus_sorted_rCRS.bam > logs/${SAMPLE_ID}_consensus_sorted_rCRS.flagstat.txt

  # Report that processing of this sample is complete
  echo "Done processing $SAMPLE_ID"
done

# Report that all input BAM files have been processed
echo "All deduplicated BAM files processed!"
