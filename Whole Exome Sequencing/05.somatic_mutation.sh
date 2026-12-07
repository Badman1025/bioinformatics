REF="0.ref/Homo_sapiens_assembly38.fasta"
GERMLINE="0.ref/af-only-gnomad.hg38.vcf.gz"
PON="0.ref/1000g_pon.hg38.vcf.gz"
BED="0.ref/xgen_plus_spikein.GRCh38.bed"   # WES capture BED：优先给公司要，次之下载UK Biobank提供的外显子BED

cat tumor_normal_pairs.txt | while read tumor normal; do
    (
    # ========== 1. Mutect2 配对 call（原始 unfiltered VCF）==========
    gatk Mutect2 \
        -R "$REF" \
        -I "4.bqsr/${tumor}.recal.bam" \
        -I "4.bqsr/${normal}.recal.bam" \
        -normal "$normal" \
        --germline-resource "$GERMLINE" \
        --panel-of-normals "$PON" \
        -L "$BED" \
        -O "5.mutect2/${tumor}_vs_${normal}.vcf.gz" \
        --f1r2-tar-gz "5.mutect2/${tumor}_vs_${normal}.f1r2.tar.gz"

    # ========== 2. 读方向偏差模型（用于过滤 artifact）==========
    gatk LearnReadOrientationModel \
        -I "5.mutect2/${tumor}_vs_${normal}.f1r2.tar.gz" \
        -O "5.mutect2/${tumor}_vs_${normal}.read-orientation-model.tar.gz"

    # ========== 3. 计算污染度（tumor 和 normal 分别）==========
    gatk GetPileupSummaries \
        -I "4.bqsr/${tumor}.recal.bam" \
        -V "$GERMLINE" \
        -L "$BED" \
        -O "5.mutect2/${tumor}.pileups.table"

    gatk GetPileupSummaries \
        -I "4.bqsr/${normal}.recal.bam" \
        -V "$GERMLINE" \
        -L "$BED" \
        -O "5.mutect2/${normal}.pileups.table"

    gatk CalculateContamination \
        -I "5.mutect2/${tumor}.pileups.table" \
        -matched "5.mutect2/${normal}.pileups.table" \
        -O "5.mutect2/${tumor}.contamination.table" \
        --tumor-segmentation "5.mutect2/${tumor}.segments.table"

    # ========== 4. 过滤 ==========
    gatk FilterMutectCalls \
        -R "$REF" \
        -V "5.mutect2/${tumor}_vs_${normal}.vcf.gz" \
        --contamination-table "5.mutect2/${tumor}.contamination.table" \
        --tumor-segmentation "5.mutect2/${tumor}.segments.table" \
        --ob-priors "5.mutect2/${tumor}_vs_${normal}.read-orientation-model.tar.gz" \
        -O "5.mutect2/${tumor}_vs_${normal}.filtered.vcf.gz"

    # 清理中间大文件（可选）
    rm "5.mutect2/${tumor}_vs_${normal}.f1r2.tar.gz"
    ) &
    [ $(jobs -r | wc -l) -ge 2 ] && wait
done
wait

