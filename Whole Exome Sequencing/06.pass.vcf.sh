#!/bin/bash
BCF=~/WESequence-PRJNA960652/tools/bcftools-1.19/bcftools

cat tumor_normal_pairs.txt | while read tumor normal; do
    $BCF view -f PASS \
        "5.mutect2/${tumor}_vs_${normal}.filtered.vcf.gz" \
        -Oz -o "6.somatic_pass/${tumor}_vs_${normal}.pass.vcf.gz"
    
    $BCF index "6.somatic_pass/${tumor}_vs_${normal}.pass.vcf.gz"
done
