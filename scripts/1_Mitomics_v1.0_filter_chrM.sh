#!/bin/bash

#######################################################################
# Purpose:
# Extract mitochondrial (chrM) reads from all BAM files in the specified
# folder and create an indexed BAM file containing only chrM reads.
#
# Input:
#   BAM files containing aligned sequencing reads.
#
# Output:
#   One chrM-only BAM file and its index (.bai) for each input BAM.
######################################################################

# Folder containing the input BAMs (change to your folder path if needed)
BAM_FOLDER="."

# Loop through all BAM files in the input folder
for BAM in "$BAM_FOLDER"/*.bam
do
    # Get the input filename without the .bam extension
    BASENAME=$(basename "$BAM" .bam)
    
    # Define the output filename for the chrM-only BAM
    OUT_BAM="${BASENAME}_chrM.bam"
    
    # Report which file is currently being processed
    echo "Processing $BAM -> $OUT_BAM"
    
     # Extract reads mapped to chrM
        # -b = output in BAM format
        # -h = retain the BAM header
    samtools view -b -h -o "$OUT_BAM" "$BAM" chrM
    
    # Create an index (.bai) for the chrM BAM
    samtools index "$OUT_BAM"
    
     # Report that processing of this BAM is complete
    echo "Finished $OUT_BAM"
done

# Report that all input BAM files have been processed
echo "All BAMs processed."
