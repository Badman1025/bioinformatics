import numpy as np
import matplotlib.pyplot as plt
import os

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial']
plt.rcParams['axes.linewidth'] = 1.5

# ⚠️ 已修复：因为 gmx 用了 -tu ns，时间列已是 ns，不再 /1000

def plot_rmsd():
    p_data = np.loadtxt("rmsd_backbone.xvg", comments=['#', '@'])
    l_data = np.loadtxt("rmsd_ligand.xvg",   comments=['#', '@'])
    plt.figure(figsize=(6, 4))
    plt.plot(p_data[:, 0], p_data[:, 1], label='Protein Backbone', color='blue',  linewidth=1.5)
    plt.plot(l_data[:, 0], l_data[:, 1], label='Ligand (Estradiol)', color='green', linewidth=1.5)
    plt.xlabel('Time (ns)', fontsize=12)
    plt.ylabel('RMSD (nm)',  fontsize=12)
    plt.legend(frameon=False)
    plt.tight_layout()
    plt.savefig('RMSD_plot.png', dpi=300)
    plt.close()
    print("RMSD_plot.png 生成完毕！")

def plot_rmsf():
    data = np.loadtxt("rmsf.xvg", comments=['#', '@'])
    plt.figure(figsize=(8, 4))
    plt.plot(data[:, 0], data[:, 1], color='red', linewidth=1.2)
    plt.xlabel('Residue Number', fontsize=12)
    plt.ylabel('RMSF (nm)', fontsize=12)
    plt.tight_layout()
    plt.savefig('RMSF_plot.png', dpi=300)
    plt.close()
    print("RMSF_plot.png 生成完毕！")

def plot_gyrate():
    data = np.loadtxt("gyrate.xvg", comments=['#', '@'])
    plt.figure(figsize=(6, 4))
    plt.plot(data[:, 0], data[:, 1], color='purple', linewidth=1.5)
    plt.xlabel('Time (ns)', fontsize=12)
    plt.ylabel('Radius of Gyration (nm)', fontsize=12)
    plt.tight_layout()
    plt.savefig('Gyrate_plot.png', dpi=300)
    plt.close()
    print("Gyrate_plot.png 生成完毕！")

def plot_dist():
    data = np.loadtxt("dist.xvg", comments=['#', '@'])
    plt.figure(figsize=(6, 4))
    plt.plot(data[:, 0], data[:, 1], color='orange', linewidth=1.5)
    plt.xlabel('Time (ns)', fontsize=12)
    plt.ylabel('COM Distance (nm)', fontsize=12)
    plt.tight_layout()
    plt.savefig('Distance_plot.png', dpi=300)
    plt.close()
    print("Distance_plot.png 生成完毕！")

def plot_hbond():
    if not os.path.exists("hbnum.xvg"):
        print("未找到 hbnum.xvg，跳过氢键画图。")
        return
    data = np.loadtxt("hbnum.xvg", comments=['#', '@'])
    plt.figure(figsize=(6, 4))
    plt.plot(data[:, 0], data[:, 1], color='teal', linewidth=1.0)
    plt.axhline(np.mean(data[:, 1]), color='red', linestyle='--',
                label=f'Average: {np.mean(data[:, 1]):.2f}')
    plt.xlabel('Time (ns)', fontsize=12)
    plt.ylabel('Number of H-bonds', fontsize=12)
    plt.legend(frameon=False)
    plt.tight_layout()
    plt.savefig('Hbond_plot.png', dpi=300)
    plt.close()
    print("Hbond_plot.png 生成完毕！")

if __name__ == "__main__":
    plot_rmsd()
    plot_rmsf()
    plot_gyrate()
    plot_dist()
    plot_hbond()
    print("\n✅ 全部出图完成！")
