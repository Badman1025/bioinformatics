#!/bin/bash
# 11.purity.sh —— 肿瘤纯度与倍性（COBALT + AMBER）

set -e

REF="0.ref/Homo_sapiens_assembly38.fasta"
GC_PROFILE="0.ref/GC_profile.1000bp.38.cnp"
AMBER_LOCI="0.ref/amber/amber.38.loci.vcf.gz"

mkdir -p 13.purity/cobalt 13.purity/amber

command -v cobalt >/dev/null 2>&1 || { echo "❌ 未安装 cobalt"; exit 1; }
command -v amber >/dev/null 2>&1 || { echo "❌ 未安装 amber"; exit 1; }

# 检查文件
[ -f "${GC_PROFILE}" ] || { echo "❌ GC profile 不存在"; exit 1; }
[ -f "${AMBER_LOCI}" ] || { echo "❌ AMBER loci 不存在，请先生成"; exit 1; }

cat tumor_normal_pairs.txt | while read tumor normal; do
    echo "🧪 处理配对: ${tumor} vs ${normal}"

    # ========== COBALT ==========
    cobalt \
        -Xmx16g \
        -ref_genome_version 38 \
        -ref_genome "${REF}" \
        -gc_profile "${GC_PROFILE}" \
        -reference "${normal}" \
        -reference_bam "4.bqsr/${normal}.recal.bam" \
        -tumor "${tumor}" \
        -tumor_bam "4.bqsr/${tumor}.recal.bam" \
        -output_dir "13.purity/cobalt" \
        -threads 8

    # ========== AMBER ==========
    amber \
        -Xmx16g \
        -ref_genome_version 38 \
        -ref_genome "${REF}" \
        -loci "${AMBER_LOCI}" \
        -reference "${normal}" \
        -reference_bam "4.bqsr/${normal}.recal.bam" \
        -tumor "${tumor}" \
        -tumor_bam "4.bqsr/${tumor}.recal.bam" \
        -output_dir "13.purity/amber" \
        -threads 8

    echo "✅ 完成 ${tumor} 纯度/倍性分析"
done

echo "🎉 所有样本纯度/倍性分析完成"