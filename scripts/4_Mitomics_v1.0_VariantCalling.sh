#!/bin/bash

#########################################################################
# Purpose:
# Call mitochondrial variants from the final consensus-remapped BAM files
# using GATK Mutect2 in mitochondrial mode, followed by FilterMutectCalls.
#
# Input:
#   BAM files ending in:
#   _consensus_sorted_rCRS_sorted.bam
#
#   Only these final BAM files are processed. Other BAM files in the
#   directory are ignored.
#
# Output:
#   variant_calls/
#       -> Mutect2 unfiltered VCF files
#       -> FilterMutectCalls filtered VCF files
#       -> Mutect2 log files
#       -> FilterMutectCalls log files
#
# Variant calling:
#   Mutect2 is run in mitochondrial mode and restricted to chrM.
#   FilterMutectCalls is subsequently used to apply GATK's mitochondrial
#   variant filtering.
#########################################################################

# Path to the revised Cambridge Reference Sequence (rCRS) - TO BE FILLED IN
REF_RCRS=

# Create the output directory if it does not already exist
mkdir -p variant_calls

# Loop through all BAM files in the current directory
for BAM in *_consensus_sorted_rCRS_sorted.bam; do

    #Extract the sample ID by removing the pipeline-generated suffix.
  SAMPLE=$(basename "$BAM" _consensus_sorted_rCRS_sorted.bam)

    # Report which sample is currently being processed
  echo "Processing sample: $SAMPLE (from $BAM)"

    #####################################################################
    # Step 1: Call mitochondrial variants using GATK Mutect2
    #
    # -R = reference genome
    # -L chrM = restrict variant calling to mitochondrial chromosome
    # -I = input BAM
    # -tumor = sample name used by Mutect2
    # --mitochondria-mode true = enable GATK's mitochondrial-specific
    #                            variant calling mode
    # -O = output compressed VCF
    #
    # Standard error is redirected to a log file so that Mutect2 messages
    # and warnings are retained separately from the VCF output.
    ######################################################################
	
  gatk Mutect2 \
    -R "$REF_RCRS" \
    -L chrM \
    -I "$BAM" \
    -tumor "$SAMPLE" \
    --mitochondria-mode true \
    -O "variant_calls/${SAMPLE}.vcf.gz" \
    2> "variant_calls/${SAMPLE}.mutect2.log"

    ######################################################################
    # Step 2: Filter the Mutect2 variants
    #
    # FilterMutectCalls applies GATK's variant filtering to the Mutect2
    # output.
    #
    # -V = Mutect2 VCF
    # -R = reference genome
    # --mitochondria-mode true = use mitochondrial-specific filtering
    # -O = filtered VCF
    #
    # The filtering log is stored separately for each sample.
    ######################################################################
	
  gatk FilterMutectCalls \
    -V "variant_calls/${SAMPLE}.vcf.gz" \
    -R "$REF_RCRS" \
	--mitochondria-mode true \
    -O "variant_calls/${SAMPLE}.filtered.vcf.gz" \
    2> "variant_calls/${SAMPLE}.filter.log"

    # Report that processing of this sample is complete
    echo "Done: $SAMPLE"
	
done

# Report that all final BAM files have been processed
echo "All final BAM files processed and variants called!"