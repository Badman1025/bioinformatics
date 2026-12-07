#!/bin/bash

cat tumor_normal_pairs.txt | while read tumor normal; do
    echo "处理 ${tumor}_vs_${normal}"
    
    gunzip -c "8.vep/${tumor}_vs_${normal}.vep.vcf.gz" > tmp.vcf
    
    vcf2maf.pl \
        --input-vcf tmp.vcf \
        --output-maf "9.maf/${tumor}_vs_${normal}.maf" \
        --tumor-id "$tumor" \
        --normal-id "$normal" \
        --ref-fasta 0.ref/Homo_sapiens_assembly38.fasta \
        --vep-path $(dirname $(which vep)) \
        --vep-data "$VEP_CACHE" \
        --ncbi-build GRCh38 \
        --inhibit-vep
    
    rm tmp.vcf
done

head -1 9.maf/*.maf | head -1 > 9.maf/all_samples.maf
tail -n +2 9.maf/*.maf >> 9.maf/all_samples.maf

