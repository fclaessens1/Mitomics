#!/bin/bash
#########################################################################
# Purpose:
# Convert filtered GATK Mutect2 VCF files into readable TSV files and
# combine all samples into a single CSV summary file.
#
# Workflow:
#   1. Split multiallelic VCF records into individual records
#   2. Extract relevant variant fields from the VCF
#   3. Apply reporting thresholds of AF >= 0.10 and DP >= 20
#   4. Split MNVs into individual nucleotide changes
#   5. Convert heteroplasmic SNPs/MNVs with AF <= 0.90 to IUPAC codes
#   6. Convert selected indel positions from left-aligned VCF positions
#      to the corresponding right-aligned forensic positions
#   7. Create a TSV file for each sample
#   8. Merge all sample TSV files into one CSV file
#
# Input:
#   Filtered Mutect2 VCF files:
#       *.filtered.vcf.gz
#
# Output:
#   processed.20-10/
#       -> one summary TSV per sample
#       -> one merged CSV containing all samples
#
# Threshold:
#   Minimum read depth (DP) = 20
#   Minimum allele frequency (AF) = 0.10 (10%)
#
#########################################################################

#########################################################################
# Step 1: Split multiallelic records
#
# bcftools norm -m -any splits multiallelic VCF records into separate
# biallelic records.
#
# Example:
#   REF=A
#   ALT=C,G
#
# becomes:
#   A -> C
#   A -> G
#
# This makes downstream SNP, MNV, and allele-frequency processing easier.
##########################################################################

echo "Splitting multiallelic variants..."

# Process all filtered Mutect2 VCF files
for VCF in *.filtered.vcf.gz; do

    # Extract the sample name by removing the VCF processing suffix
    SAMPLE=$(basename "$VCF" .filtered.vcf.gz)

    echo "Normalizing $SAMPLE..."
	
    # Split multiallelic records and write a compressed VCF
    bcftools norm \
        -m -any \
        "$VCF" \
        -Oz \
        -o "${SAMPLE}.filtered.split.vcf.gz"
    # Create a tabix index for the normalized VCF
    bcftools index \
        -t \
        "variant_calls/${SAMPLE}.filtered.split.vcf.gz"

done


##########################################################################
# Step 2: Convert VCFs to TSV
#
# The VCF is queried for the following fields:
#
#   CHROM  = chromosome
#   POS    = variant position
#   REF    = reference allele
#   ALT    = alternate allele
#   FILTER = Mutect2 filtering status
#   QUAL   = variant quality
#   DP     = read depth
#   AF     = allele frequency
#
# The extracted information is then processed using awk.
##########################################################################

# Create the directory for the processed TSV files
mkdir -p processed.20-10

# Define the final merged CSV filename
OUTPUT_CSV="processed.20-10/all_samples.summary.20-10.csv"

# Process each normalized VCF
for VCF in *.filtered.split.vcf.gz; do

    # Extract the sample name from the normalized VCF filename.
    SAMPLE=$(basename "$VCF" .filtered.split.vcf.gz)

    # Define the output TSV filename
    OUT_TSV="processed.20-10/${SAMPLE}.summary.20-10.tsv"

    echo "Processing $SAMPLE..."

    ######################################################################
    # Extract selected fields from the VCF.
    #
    # The FORMAT fields DP and AF are extracted for each variant.
    # The output is tab-separated so that it can be processed by awk.
    ######################################################################
	
    bcftools query \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%QUAL\t[%DP]\t[%AF]\n' "$VCF" |

    awk -F'\t' '

BEGIN {
    OFS="\t"

    ######################################################################
    # IUPAC ambiguity codes
    #
    # Heteroplasmic positions with two different nucleotides are converted
    # to the corresponding IUPAC ambiguity code.
    ######################################################################

    map["A,G"]="R"; map["G,A"]="R"
    map["A,C"]="M"; map["C,A"]="M"
    map["A,T"]="W"; map["T,A"]="W"
    map["G,C"]="S"; map["C,G"]="S"
    map["G,T"]="K"; map["T,G"]="K"
    map["C,T"]="Y"; map["T,C"]="Y"

    ######################################################################
    # Left-aligned VCF positions -> right-aligned forensic positions
    #
    # These position changes are applied only to indels.
    ######################################################################

    shift["302"] = 309
    shift["310"] = 315
    shift["513"] = 524
    shift["2404"] = 2405
}

{
    # Assign VCF fields to variables for easier processing
    chrom=$1
    pos=$2
    ref=$3
    alt=$4
    filter=$5
    qual=$6
    dp=$7
    af=$8

    ######################################################################
    # Remove variants where DP or AF is missing.
    ######################################################################
	
    if (af == "." || dp == ".")
        next
		
    # Determine the length of the REF and ALT alleles
    reflen = length(ref)
    altlen = length(alt)

    ######################################################################
    # Standard SNPs
    #
    # A standard SNP has one reference nucleotide and one alternate
    # nucleotide.
    ######################################################################

    if (reflen == 1 && altlen == 1) {
	
        # Apply reporting thresholds:
        #   DP >= 20
        #   AF >= 0.10
        if (dp >= 20 && af >= 0.10) {

            ################################################################
            # Convert heteroplasmic SNPs to IUPAC codes.
            #
            # AF between 10% and 90% is treated as heteroplasmic.
            # The REF/ALT combination is converted to the corresponding
            # IUPAC ambiguity code.
            ################################################################
            if (af >= 0.10 && af <= 0.90) {

                key = ref "," alt

                if (key in map) {
                    alt = map[key]
                }
            }
			
            # Output the processed SNP
            print chrom, pos, ref, alt, filter, qual, dp, af
        }
    }

    ######################################################################
    # MNV handling
    #
    # If REF and ALT have the same length but contain multiple nucleotides,
    # the variant is treated as a multi-nucleotide variant (MNV).
    #
    # Each nucleotide position is examined individually.
    ######################################################################

    else if (reflen == altlen) {

        # Examine each nucleotide within the MNV
        for (i = 1; i <= reflen; i++) {

            r = substr(ref, i, 1)
            a = substr(alt, i, 1)

            # Keep only positions where REF and ALT differ
            if (r != a) {

                # Calculate the position of the individual nucleotide
                newpos = pos + i - 1
				
			    # Store the individual alternate nucleotide
                newalt = a
				
                # Apply reporting thresholds#
                if (dp >= 20 && af >= 0.10) {

                    ########################################################
                    # Convert heteroplasmic MNV positions to IUPAC codes
                    ########################################################
                    if (af >= 0.10 && af <= 0.90) {

                        key = r "," a

                        if (key in map) {
                            newalt = map[key]
                        }
                    }
					
                    # Output the individual nucleotide change
                    print chrom, newpos, r, newalt, filter, qual, dp, af
                }
            }
        }
    }

    ######################################################################
    # Insertions and deletions
    #
    # Indels are retained rather than being split into individual
    # nucleotide changes.
    #
    # Selected VCF left-aligned positions are converted to the desired
    # right-aligned forensic positions.
    ######################################################################

else {

    # Convert selected VCF positions to forensic numbering
    if (pos in shift) {
        pos = shift[pos]
    }

    # Apply reporting thresholds
    if (dp >= 20 && af >= 0.10) {

        # Retain the original REF and ALT alleles for the indel
        print chrom, pos, ref, alt, filter, qual, dp, af

    }

}

}' |

##########################################################################
# Add the column header to the beginning of the TSV file
##########################################################################

    sed '1iCHROM\tPOS\tREF\tALT\tFILTER\tQUAL\tDP\tAF' \
    > "$OUT_TSV"


done


##########################################################################
# Step 3: Merge all sample TSV files into one CSV
#
# Each TSV already contains the processed variants for one sample.
# Here the sample name is added as the first column and all samples are
# combined into one comma-separated file.
##########################################################################

echo "Creating merged CSV..."

{
    # Write the header for the merged CSV
    echo "Sample,CHROM,POS,REF,ALT,FILTER,QUAL,DP,AF"

    # Loop through all processed sample TSV files
    for FILE in processed.20-10/*.summary.20-10.tsv; do

        # Extract the sample name from the TSV filename
        SAMPLE=$(basename "$FILE" .summary.20-10.tsv)

        # Skip the TSV header and add the sample name as the first column
        tail -n +2 "$FILE" |

        awk -v sample="$SAMPLE" -F'\t' \
        'BEGIN {OFS=","}
        {
            print sample,$1,$2,$3,$4,$5,$6,$7,$8
        }'


    done


} > "$OUTPUT_CSV"

##########################################################################
# Completion message
##########################################################################

echo "Done. Merged CSV created at:"
echo "$OUTPUT_CSV"