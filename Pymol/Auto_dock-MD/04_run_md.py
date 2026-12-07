import os
import subprocess
import sys

WORK_DIR = "MD_Setup/GPC1_estradiol"

def run(cmd, cwd):
    print(f"\n>>> {cmd}")
    try:
        subprocess.run(cmd, shell=True, check=True, text=True, cwd=cwd)
    except subprocess.CalledProcessError:
        print(f"!! 命令失败: {cmd}")
        sys.exit(1)

def main():
    full_work_dir = os.path.join(os.getcwd(), WORK_DIR)
    if not os.path.isdir(full_work_dir):
        sys.exit(f"找不到 {full_work_dir}")

    # 生产模拟（从 NPT 的 checkpoint 续）
    print("\n[1/1] 生产模拟 MD ...")
    run("gmx grompp -f md.mdp -c npt.gro -t npt.cpt -p topol.top -o md.tpr -maxwarn 1", cwd=full_work_dir)
    run("gmx mdrun -v -deffnm md", cwd=full_work_dir)

    print(f"\n生产模拟完成！md.tpr/md.xtc 在 {full_work_dir}")

if __name__ == "__main__":
    main()
