#!/bin/bash
# 14.msi.sh —— 微卫星不稳定分析

set -e

BASE="$(pwd)"
REF="${BASE}/0.ref/Homo_sapiens_assembly38.fasta"
BED="${BASE}/0.ref/xgen_plus_spikein.GRCh38.bed"
MSI_SITES="${BASE}/0.ref/msi_sites"          # ← 去掉 .list

mkdir -p 14.msi

command -v msisensor-pro >/dev/null 2>&1 || { echo "❌ msisensor-pro 未安装"; exit 1; }

# 扫描（如果不存在）
if [ ! -f "${MSI_SITES}" ]; then
    echo "🔧 扫描 MSI 位点..."
    msisensor-pro scan \
        -d "${REF}" \
        -o "${BASE}/0.ref/msi_sites"
    echo "✅ 位点扫描完成"
fi

# 确认
[ -f "${MSI_SITES}" ] || { echo "❌ 位点文件未生成"; exit 1; }
echo "📄 位点文件: ${MSI_SITES} ($(du -h ${MSI_SITES} | cut -f1))"

# MSI 分析
cat tumor_normal_pairs.txt | while read tumor normal; do
    echo "🧪 MSI 分析: ${tumor} vs ${normal}"

    msisensor-pro msi \
        -d "${MSI_SITES}" \
        -n "4.bqsr/${normal}.recal.bam" \
        -t "4.bqsr/${tumor}.recal.bam" \
        -o "${BASE}/14.msi/${tumor}" \
        -b "${BED}"

    echo "✅ ${tumor} MSI 分析完成"
done

# 汇总
echo -e "Sample\tMSI_Score\tStatus" > 14.msi/msi_summary.tsv
for f in 14.msi/*.msi; do
    [ -f "$f" ] || continue
    sample=$(basename "$f" .msi)
    score=$(grep -i "msi score" "$f" | grep -oE '[0-9]+\.?[0-9]*' | head -1)
    [ -z "${score}" ] && score="NA"
    status=$(grep -i "msi status" "$f" | awk '{print $NF}')
    [ -z "${status}" ] && status="NA"
    echo -e "${sample}\t${score}\t${status}" >> 14.msi/msi_summary.tsv
done

echo "📊 MSI 汇总:"
cat 14.msi/msi_summary.tsv