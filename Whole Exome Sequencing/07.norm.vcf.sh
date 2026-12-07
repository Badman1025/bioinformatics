BCF=~/WESequence-PRJNA960652/tools/bcftools-1.19/bcftools
cat tumor_normal_pairs.txt | while read tumor normal; do
    $BCF norm -m -any \
        -f 0.ref/Homo_sapiens_assembly38.fasta \
        "6.somatic_pass/${tumor}_vs_${normal}.pass.vcf.gz" \
        -Oz -o "7.normalized/${tumor}_vs_${normal}.norm.vcf.gz"
    
    $BCF index "7.normalized/${tumor}_vs_${normal}.norm.vcf.gz"
done
