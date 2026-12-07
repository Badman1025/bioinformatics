VEP_CACHE="0.ref/vep_cache"
VEP_FASTA="0.ref/Homo_sapiens_assembly38.fasta"

cat tumor_normal_pairs.txt | while read tumor normal; do
    vep \
        -i "7.normalized/${tumor}_vs_${normal}.norm.vcf.gz" \
        -o "8.vep/${tumor}_vs_${normal}.vep.vcf.gz" \
        --vcf --compress_output bgzip \
        --fork 4 \
        --species homo_sapiens \
        --assembly GRCh38 \
        --cache --dir_cache "$VEP_CACHE" \
        --fasta "$VEP_FASTA" \
        --symbol --biotype --canonical \
        --af --af_1kg --af_gnomad \
        --sift b --polyphen b \
        --pick
done

