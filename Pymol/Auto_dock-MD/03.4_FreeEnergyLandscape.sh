#!/bin/bash

cd MD_Setup/GPC1_estradiol

# 1. 运行 GROMACS PCA 分析
echo "Backbone" "Protein" | gmx covar -s npt.tpr -f npt_center.xtc -o eigenvalues.xvg -v eigenvectors.trr -av average.pdb -l covar.log
echo "Backbone" "Protein" | gmx anaeig -s npt.tpr -f npt_center.xtc -v eigenvectors.trr -2d proj_2d.xvg -first 1 -last 2

# 2. 生成画图脚本
cat << 'EOF' > plot_fel.py
import numpy as np
import matplotlib.pyplot as plt
import os
from scipy.ndimage import gaussian_filter

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']
plt.rcParams['axes.linewidth'] = 1.2
plt.rcParams['xtick.direction'] = 'in'
plt.rcParams['ytick.direction'] = 'in'

def read_2d_xvg(filename):
    if not os.path.exists(filename):
        return None, None, None
    try:
        data = np.loadtxt(filename, comments=['#', '@'])
        if data.shape[1] == 3:
            return data[:, 0], data[:, 1], data[:, 2]
        else:
            return None, data[:, 0], data[:, 1]
    except Exception:
        return None, None, None

time, pc1, pc2 = read_2d_xvg("proj_2d.xvg")

if pc1 is not None:
    # ==========================================
    # 图 1：FEL_Plot.png (标准版)
    # ==========================================
    hist1, xedges1, yedges1 = np.histogram2d(pc1, pc2, bins=50, density=True)
    fe1 = np.zeros_like(hist1)
    valid1 = hist1 > 0
    fe1[valid1] = -np.log(hist1[valid1])
    fe1 = fe1 - np.min(fe1)
    fe1[~valid1] = np.nan # 空白区留白

    fig1, ax1 = plt.subplots(figsize=(6, 5))
    im1 = ax1.imshow(fe1.T, origin='lower', aspect='auto',
                     extent=[xedges1[0], xedges1[-1], yedges1[0], yedges1[-1]],
                     cmap='jet', interpolation='bilinear', vmax=8)
    cbar1 = fig1.colorbar(im1, ax=ax1, pad=0.03)
    cbar1.set_label('G (kJ/mol)', fontsize=12)
    ax1.set_xlabel('PC1', fontsize=12)
    ax1.set_ylabel('PC2', fontsize=12)
    ax1.set_title('Gibbs Energy Landscape', fontsize=14, fontweight='bold')
    fig1.tight_layout()
    output_path1 = os.path.join("..", "..", "FEL_Plot.png")
    plt.savefig(output_path1, dpi=300)
    plt.close(fig1)
    print(f"✅ 已生成标准版: {os.path.abspath(output_path1)}")

    # ==========================================
    # 图 2：FEL_Plot_Advanced.png (高级平滑版)
    # ==========================================
    hist2, xedges2, yedges2 = np.histogram2d(pc1, pc2, bins=50, density=True)
    fe2 = np.zeros_like(hist2)
    valid2 = hist2 > 0
    fe2[valid2] = -np.log(hist2[valid2])
    fe2 = fe2 - np.min(fe2)
    
    vmax_val = 8.0
    fe2[~valid2] = vmax_val
    fe2 = gaussian_filter(fe2, sigma=1.0)
    fe2 = np.clip(fe2, 0, vmax_val)

    fig2, ax2 = plt.subplots(figsize=(6.5, 5.5))
    im2 = ax2.imshow(fe2.T, origin='lower', aspect='auto',
                     extent=[xedges2[0], xedges2[-1], yedges2[0], yedges2[-1]],
                     cmap='jet', interpolation='bicubic', vmin=0, vmax=vmax_val)
    cbar2 = fig2.colorbar(im2, ax=ax2, pad=0.03)
    cbar2.set_label('Gibbs Free Energy (kJ/mol)', fontsize=13, labelpad=10)
    cbar2.ax.tick_params(labelsize=11)
    
    ax2.set_xlabel('PC1', fontsize=14, fontweight='bold')
    ax2.set_ylabel('PC2', fontsize=14, fontweight='bold')
    ax2.set_title('Gibbs Energy Landscape', fontsize=16, fontweight='bold', pad=15)
    ax2.tick_params(axis='both', which='major', labelsize=12)
    fig2.tight_layout()
    output_path2 = os.path.join("..", "..", "FEL_Plot_Advanced.png")
    plt.savefig(output_path2, dpi=300)
    plt.close(fig2)
    print(f"✅ 已生成高级版: {os.path.abspath(output_path2)}")

else:
    print("❌ 未找到 proj_2d.xvg，或者文件格式不兼容。")
EOF

# 3. 运行画图脚本
python plot_fel.py