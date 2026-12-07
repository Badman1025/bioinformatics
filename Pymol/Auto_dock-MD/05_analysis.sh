#!/bin/bash
# ============================================================
# 05_analysis.sh —— PBC + 提取数据 + 归档
# 依赖：md.tpr / md.xtc（04 产物）
# 用法：bash 05_analysis.sh
# ============================================================
set -e

cd ~/pymol/GPC1/chagpt/MD_Setup/GPC1_estradiol

echo "=================================================="
echo "[0/4] PBC 处理：居中 + 消除跨边界跳变"
echo "=================================================="
if [ ! -f md_center.xtc ]; then
    gmx trjconv -s md.tpr -f md.xtc -o md_center.xtc -pbc mol -center <<EOF
1
0
EOF
else
    echo "  md_center.xtc 已存在，跳过"
fi

echo ""
echo "=================================================="
echo "[1/4] 建 index.ndx（Protein + UNL 并集组）"
echo "=================================================="
if [ ! -f index.ndx ]; then
    gmx make_ndx -f md.tpr -o index.ndx <<EOF
1 | 13
q
EOF
else
    echo "  index.ndx 已存在，跳过"
fi

echo ""
echo "=================================================="
echo "[2/4] 提取数据"
echo "=================================================="

# 2.1 RMSD backbone
echo "  → rmsd_backbone.xvg"
printf "4\n4\n" | gmx rms -s md.tpr -f md_center.xtc -n index.ndx -tu ns -o rmsd_backbone.xvg

# 2.2 RMSD ligand
echo "  → rmsd_ligand.xvg"
printf "13\n13\n" | gmx rms -s md.tpr -f md_center.xtc -n index.ndx -tu ns -o rmsd_ligand.xvg

# 2.3 RMSF
echo "  → rmsf.xvg"
printf "1\n" | gmx rmsf -s md.tpr -f md_center.xtc -n index.ndx -res -o rmsf.xvg

# 2.4 Gyrate
echo "  → gyrate.xvg"
printf "1\n" | gmx gyrate -s md.tpr -f md_center.xtc -n index.ndx -o gyrate.xvg

# 2.5 COM 距离
echo "  → dist.xvg"
gmx distance -s md.tpr -f md_center.xtc -n index.ndx \
  -select 'com of group "Protein" plus com of group "UNL"' -oav dist.xvg

# 2.6 氢键（原脚本漏掉的）
echo "  → hbnum.xvg"
gmx hbond -s md.tpr -f md_center.xtc -n index.ndx -num hbnum.xvg <<EOF
Protein
UNL
EOF

echo ""
echo "=================================================="
echo "[3/4] 取末帧结构"
echo "=================================================="
gmx trjconv -s md.tpr -f md_center.xtc -o final_frame.pdb -dump 99999999

echo ""
echo "=================================================="
echo "[4/4] 归档到 result_MD/"
echo "=================================================="
mkdir -p result_MD
cp rmsd_backbone.xvg rmsd_ligand.xvg rmsf.xvg dist.xvg gyrate.xvg hbnum.xvg final_frame.pdb result_MD/
ls -lh result_MD/

echo ""
echo "✅ 分析数据提取完成！"
echo "   下一步：python3 06_plot_md.py"
