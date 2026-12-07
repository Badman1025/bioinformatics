import os
import subprocess
import matplotlib.pyplot as plt

# 指向你的工作目录
WORK_DIR = "MD_Setup/GPC1_estradiol"

def get_energy(xvg_file, term, out_file):
    """调用 gmx energy 提取数据"""
    # 模拟输入 'term'（如 'Temperature'）和 '0'（结束）
    input_str = f"{term}\n0\n"
    cmd = f"echo -e '{input_str}' | gmx energy -f {xvg_file} -o {out_file}"
    print(f"提取数据: {term} -> {out_file}")
    subprocess.run(cmd, shell=True, check=True, cwd=WORK_DIR, stdout=subprocess.DEVNULL)

def plot_xvg(xvg_file, title, ylabel, color="b", ax=None):
    """解析 xvg 文件并画图"""
    data = []
    with open(os.path.join(WORK_DIR, xvg_file), 'r') as f:
        for line in f:
            if line.startswith(('#', '@')):
                continue
            parts = line.split()
            if len(parts) >= 2:
                data.append((float(parts[0]), float(parts[1])))
    
    if not data:
        print(f"警告: {xvg_file} 没有数据！")
        return

    x, y = zip(*data)
    
    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 5))
        
    ax.plot(x, y, color=color, linewidth=1.5)
    ax.set_title(title, fontsize=14)
    ax.set_xlabel("Time (ps) / Step", fontsize=12)
    ax.set_ylabel(ylabel, fontsize=12)
    ax.grid(True, linestyle='--', alpha=0.6)

def main():
    if not os.path.isdir(WORK_DIR):
        print("找不到工作目录，请检查路径")
        return

    print("开始提取数据并绘图...")

    # 1. 能量最小化 (EM) - 提取 Potential Energy
    get_energy("em.edr", "Potential", "em_potential.xvg")
    
    # 2. NVT 平衡 - 提取 Temperature
    get_energy("nvt.edr", "Temperature", "nvt_temp.xvg")
    
    # 3. NPT 平衡 - 提取 Pressure, Density, Temperature
    get_energy("npt.edr", "Pressure", "npt_pres.xvg")
    get_energy("npt.edr", "Density", "npt_dens.xvg")
    get_energy("npt.edr", "Temperature", "npt_temp.xvg")

    # 开始绘制
    fig, axs = plt.subplots(2, 2, figsize=(14, 10))
    fig.suptitle('GROMACS Equilibration QC Plots', fontsize=16)

    # 图1：EM 势能
    plot_xvg("em_potential.xvg", "Energy Minimization", "Potential Energy (kJ/mol)", color="purple", ax=axs[0, 0])
    axs[0, 0].set_xlabel("Step")

    # 图2：NVT 温度
    plot_xvg("nvt_temp.xvg", "NVT Equilibration", "Temperature (K)", color="red", ax=axs[0, 1])

    # 图3：NPT 压强
    plot_xvg("npt_pres.xvg", "NPT Equilibration", "Pressure (bar)", color="green", ax=axs[1, 0])

    # 图4：NPT 密度
    plot_xvg("npt_dens.xvg", "NPT Equilibration", "Density (kg/m^3)", color="blue", ax=axs[1, 1])

    plt.tight_layout()
    plt.savefig(os.path.join(WORK_DIR, "Equilibration_QC.png"), dpi=300)
    print(f"\n绘图完成！图片已保存至: {os.path.join(WORK_DIR, 'Equilibration_QC.png')}")
    
    # 如果你想直接看，可以取消下面这行注释
    # plt.show()

if __name__ == "__main__":
    main()
