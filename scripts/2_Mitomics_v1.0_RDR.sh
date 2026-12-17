#!/bin/bash

#########################################################################
# Purpose:
# Remove duplicate reads from all BAM files using GATK MarkDuplicates.
# A separate deduplicated BAM file and duplicate metrics file are created
# for each input BAM.
#
# Input:
#   BAM files in the current directory.
#
# Output:
#   dedup_bams/  -> deduplicated BAM files
#   metrics/     -> duplicate read metrics produced by GATK
#
# Note:
#   The original BAM files are not modified.
#########################################################################

# Create output directories if they do not already exist
mkdir -p dedup_bams metrics

# Loop through all BAM files in the current directory
for BAM in *.bam; do
  
 # Extract the sample ID from the filename.
  SAMPLE_ID=$(basename "$BAM" .bam)

 # Report which sample and BAM file are currently being processed
  echo "Processing sample: $SAMPLE_ID from $BAM"

# Remove duplicate reads using GATK MarkDuplicates.
    # -I = input BAM
    # -O = output deduplicated BAM
    # -M = file containing duplicate metrics
    # --REMOVE_DUPLICATES true = remove duplicate reads from the output BAM
  gatk MarkDuplicates \
    -I "$BAM" \
    -O dedup_bams/${SAMPLE_ID}_rmdup.bam \
    -M metrics/${SAMPLE_ID}_rmdup_metrics.txt \
    --REMOVE_DUPLICATES true

  # Report that processing of this sample is complete
  echo "Done with $SAMPLE_ID"
done

# Report that all input BAM files have been processed
echo "All BAM files processed."