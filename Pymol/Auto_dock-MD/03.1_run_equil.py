import os
import subprocess
import sys

WORK_DIR = "MD_Setup/GPC1_estradiol"

MDP_TEMPLATES = {
    "ions.mdp": """integrator = steep
emtol = 1000.0
emstep = 0.01
nsteps = 50000
nstlist = 10
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb = 1.0
rvdw = 1.0
pbc = xyz
""",
    "em.mdp": """integrator = steep
emtol = 1000.0
emstep = 0.01
nsteps = 50000
nstlist = 10
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb = 1.0
rvdw = 1.0
pbc = xyz
constraints = none
""",
    "nvt.mdp": """integrator = md
dt = 0.002
nsteps = 50000
nstxout-compressed = 500
nstenergy = 500
nstlog = 500
continuation = no
constraint_algorithm = lincs
constraints = h-bonds
lincs_iter = 1
lincs_order = 4
nstlist = 10
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb = 1.0
rvdw = 1.0
pbc = xyz
tcoupl = V-rescale
tc-grps = System
tau_t = 0.1
ref_t = 300
gen_vel = yes
gen_temp = 300
gen_seed = 12345
pcoupl = no
""",
    "npt.mdp": """integrator = md
dt = 0.002
nsteps = 500000
nstxout-compressed = 500
nstenergy = 500
nstlog = 500
continuation = yes
constraint_algorithm = lincs
constraints = h-bonds
lincs_iter = 1
lincs_order = 4
nstlist = 10
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb = 1.0
rvdw = 1.0
pbc = xyz
tcoupl = V-rescale
tc-grps = System
tau_t = 0.1
ref_t = 300
pcoupl = Parrinello-Rahman
pcoupltype = isotropic
tau_p = 2.0
ref_p = 1.0
compressibility = 4.5e-5
gen_vel = no
""",
    "md.mdp": """integrator = md
dt = 0.002
nsteps = 50000000
nstxout-compressed = 1000
nstenergy = 1000
nstlog = 1000
continuation = yes
constraint_algorithm = lincs
constraints = h-bonds
lincs_iter = 1
lincs_order = 4
nstlist = 10
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb = 1.0
rvdw = 1.0
pbc = xyz
tcoupl = V-rescale
tc-grps = System
tau_t = 0.1
ref_t = 300
pcoupl = Parrinello-Rahman
pcoupltype = isotropic
tau_p = 2.0
ref_p = 1.0
compressibility = 4.5e-5
gen_vel = no
"""
}

def run(cmd, cwd, stdin_str=None):
    print(f"\n>>> {cmd}")
    try:
        subprocess.run(cmd, shell=True, check=True, input=stdin_str, text=True, cwd=cwd)
    except subprocess.CalledProcessError:
        print(f"\n!! 命令执行失败: {cmd}")
        sys.exit(1)

def main():
    full_work_dir = os.path.join(os.getcwd(), WORK_DIR)
    if not os.path.isdir(full_work_dir):
        print(f"❌ 错误：找不到工作目录 {full_work_dir}")
        sys.exit(1)

    # 自动补齐 MDP
    print(f"[*] 自动检查并生成 MDP 文件于: {full_work_dir}")
    for fname, content in MDP_TEMPLATES.items():
        fpath = os.path.join(full_work_dir, fname)
        if not os.path.exists(fpath):
            with open(fpath, "w") as f:
                f.write(content)
            print(f"  + 已生成 {fname}")
        else:
            print(f"  - 已存在 {fname} (跳过，如需更新参数请手动删除该文件后重跑)")

    print("\n================ 开始体系平衡流程 ================")

    # 1. 离子化 —— 若已加过，跳过
    ions_gro = os.path.join(full_work_dir, "complex_ions.gro")
    if os.path.exists(ions_gro):
        print(f"\n[1/4] ⚠️  {ions_gro} 已存在，跳过离子化步骤（避免重复加离子）")
        print("     如需重做，请先删除 complex_ions.gro 和 ions.tpr，并恢复 topol.top")
    else:
        print("\n[1/4] 添加离子中和电荷 (0.15M NaCl)...")
        run("gmx grompp -f ions.mdp -c complex_solv.gro -p topol.top -o ions.tpr -maxwarn 1", cwd=full_work_dir)
        run("gmx genion -s ions.tpr -o complex_ions.gro -p topol.top -pname NA -nname CL -neutral -conc 0.15", cwd=full_work_dir, stdin_str="SOL\n")

    # 2. 能量最小化 (EM)
    print("\n[2/4] 能量最小化 (EM)...")
    run("gmx grompp -f em.mdp -c complex_ions.gro -p topol.top -o em.tpr -maxwarn 1", cwd=full_work_dir)
    run("gmx mdrun -v -deffnm em", cwd=full_work_dir)

    # 3. NVT 平衡（控温）
    print("\n[3/4] NVT 平衡（100ps, 300K）...")
    run("gmx grompp -f nvt.mdp -c em.gro -r em.gro -p topol.top -o nvt.tpr -maxwarn 1", cwd=full_work_dir)
    run("gmx mdrun -v -deffnm nvt", cwd=full_work_dir)

    # 4. NPT 平衡（控压）
    print("\n[4/4] NPT 平衡（1 ns, 1 bar）...")
    run("gmx grompp -f npt.mdp -c nvt.gro -r nvt.gro -t nvt.cpt -p topol.top -o npt.tpr -maxwarn 1", cwd=full_work_dir)
    run("gmx mdrun -v -deffnm npt", cwd=full_work_dir)

    print("\n================ 平衡完成！ ================")
    print(f"请进入 {WORK_DIR} 检查 npt.gro 的结构是否完好。")

if __name__ == "__main__":
    main()
