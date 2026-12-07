REF="0.ref/Homo_sapiens_assembly38.fasta"
DBSNP="0.ref/dbsnp_138.hg38.vcf.gz"
MILLS="0.ref/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"
KG="0.ref/1000G_phase1.snps.high_confidence.hg38.vcf.gz"
BED="0.ref/xgen_plus_spikein.GRCh38.bed"

cat SRR_Acc_List.txt | while read name; do
    (
    gatk BaseRecalibrator \
        -R "$REF" \
        -I "3.align/${name}.markdup.bam" \
        --known-sites "$DBSNP" \
        --known-sites "$MILLS" \
        --known-sites "$KG" \
        -O "4.bqsr/${name}.recal.table" \
        -L "$BED"

    gatk ApplyBQSR \
        -R "$REF" \
        -I "3.align/${name}.markdup.bam" \
        --bqsr-recal-file "4.bqsr/${name}.recal.table" \
        -O "4.bqsr/${name}.recal.bam" \
        -L "$BED"

    samtools index "4.bqsr/${name}.recal.bam"
    ) &
    [ $(jobs -r | wc -l) -ge 2 ] && wait
done
wait

