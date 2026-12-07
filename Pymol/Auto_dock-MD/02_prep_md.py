import os
import re
import shutil
import subprocess
import sys

# ================= 配置区 =================
DOCKING_DIR = "Docking_Results"
LIGAND_NAME = "estradiol"
PROTEIN_NAME = "GPC1"
# ==========================================

def run(cmd, cwd=None):
    print(f"\n>>> {' '.join(cmd) if isinstance(cmd, list) else cmd}")
    try:
        return subprocess.run(cmd, cwd=cwd, check=True, text=True, capture_output=True)
    except subprocess.CalledProcessError as e:
        print("!! 命令失败:", e)
        print("stdout:", e.stdout)
        print("stderr:", e.stderr)
        sys.exit(1)

def find_latest_docking():
    base = os.path.join(os.getcwd(), DOCKING_DIR)
    if not os.path.isdir(base):
        sys.exit(f"!! 找不到 {base} 文件夹")
    subdirs = [d for d in os.listdir(base) if os.path.isdir(os.path.join(base, d))]
    subdirs.sort(reverse=True)
    return os.path.join(base, subdirs[0])

def extract_molname_from_itp(itp_path):
    with open(itp_path) as f:
        lines = f.readlines()
    for i, line in enumerate(lines):
        if "[ moleculetype ]" in line:
            for j in range(i+1, min(i+4, len(lines))):
                toks = lines[j].split()
                if toks and not toks[0].startswith(";"):
                    return toks[0]
    return "UNL"

def strip_atomtypes(itp_in, itp_out):
    with open(itp_in) as f:
        lines = f.readlines()
    atomtypes, clean = [], []
    inside = False
    for line in lines:
        s = line.strip()
        if s.startswith("[ atomtypes ]"):
            inside = True
            atomtypes.append(line)
            continue
        if inside and s.startswith("[") and not s.startswith("[ atomtypes ]"):
            inside = False
        if inside:
            atomtypes.append(line)
        else:
            clean.append(line)
    with open(itp_out, "w") as f:
        f.writelines(clean)
    return atomtypes

def main():
    docking_dir = find_latest_docking()
    print(f"[1] 使用对接结果目录: {docking_dir}")

    rec_pdb = os.path.join(docking_dir, f"{PROTEIN_NAME}_receptor.pdb")
    lig_pdb = os.path.join(docking_dir, f"{LIGAND_NAME}_docked.pdb")
    for f in (rec_pdb, lig_pdb):
        if not os.path.isfile(f):
            sys.exit(f"!! 缺少文件: {f}")

    md_dir = os.path.join(os.getcwd(), "MD_Setup", f"{PROTEIN_NAME}_{LIGAND_NAME}")
    os.makedirs(md_dir, exist_ok=True)
    print(f"[2] MD 工作目录: {md_dir}")

    # ========== 新增：先提取纯 A 链 ==========
    print("\n[3a] 强制提取纯 A 链 ...")
    pure_a_pdb = os.path.join(md_dir, "receptor_A.pdb")
    with open(rec_pdb) as f, open(pure_a_pdb, "w") as g:
        for line in f:
            if line.startswith("ATOM") and line[21] == 'A':
                g.write(line)
            elif line.startswith("TER") or line.startswith("END"):
                continue
        g.write("END\n")

    # ========== 新增：PDBFixer 修复缺失原子 ==========
    print("\n[3b] PDBFixer 修复 HIS158 等缺失原子 ...")
    fix_script = f"""
from pdbfixer import PDBFixer
from openmm.app import PDBFile
fixer = PDBFixer(filename=r"{pure_a_pdb}")
fixer.findMissingResidues()
fixer.findMissingAtoms()
fixer.addMissingAtoms()
with open(r"{os.path.join(md_dir, 'receptor_fixed.pdb')}", "w") as f:
    PDBFile.writeFile(fixer.topology, fixer.positions, f)
"""
    tmp_fix = os.path.join(md_dir, "_fix.py")
    with open(tmp_fix, "w") as f:
        f.write(fix_script)
    run(["python3", tmp_fix], cwd=md_dir)
    os.remove(tmp_fix)

    # ========== pdb2gmx ==========
    print("\n[3c] gmx pdb2gmx 生成蛋白拓扑 ...")
    run(["gmx", "pdb2gmx", "-f", "receptor_fixed.pdb",
         "-o", "protein.gro", "-p", "topol.top",
         "-i", "posre.itp", "-water", "tip3p",
         "-ff", "amber99sb-ildn", "-ignh"], cwd=md_dir)

    # ---------- [4] 配体 acpype 参数化 ----------
    print("\n[4] obabel + acpype 生成配体参数 ...")
    shutil.copy(lig_pdb, os.path.join(md_dir, "ligand.pdb"))
    run(["obabel", "ligand.pdb", "-O", "lig.mol2", "-h"], cwd=md_dir)
    run(["acpype", "-i", "lig.mol2", "-b", LIGAND_NAME,
         "-n", "0", "-a", "gaff2"], cwd=md_dir)

    acpype_dir = os.path.join(md_dir, f"{LIGAND_NAME}.acpype")
    itp_full   = os.path.join(acpype_dir, f"{LIGAND_NAME}_GMX.itp")
    itp_clean  = os.path.join(acpype_dir, f"{LIGAND_NAME}_clean.itp")
    gro_lig    = os.path.join(acpype_dir, f"{LIGAND_NAME}_GMX.gro")

    if not os.path.isfile(itp_full):
        sys.exit(f"!! acpype 输出缺失: {itp_full}")

    mol_name = extract_molname_from_itp(itp_full)
    print(f"  ✅ 配体真实分子名: {mol_name}")

    atomtypes_block = strip_atomtypes(itp_full, itp_clean)
    print(f"  ✅ 从 itp 剥离 {len(atomtypes_block)} 行 atomtypes")

    # ---------- [5] 拼接坐标 ----------
    print("\n[5] 拼接 protein.gro + ligand gro ...")
    with open(os.path.join(md_dir, "protein.gro")) as f:
        p_lines = f.readlines()
    with open(gro_lig) as f:
        l_lines = f.readlines()

    n_p = int(p_lines[1].strip())
    n_l = int(l_lines[1].strip())

    with open(os.path.join(md_dir, "complex_initial.gro"), "w") as f:
        f.write("Protein-Ligand Complex\n")
        f.write(f"{n_p + n_l}\n")
        f.writelines(p_lines[2:2 + n_p])
        f.writelines(l_lines[2:2 + n_l])
        f.write(p_lines[2 + n_p])

    # ---------- [6] 修改 topol.top ----------
    print("\n[6] 修改 topol.top ...")
    with open(os.path.join(md_dir, "topol.top")) as f:
        top = f.readlines()

    new_top = []
    inserted_atomtypes = False
    inserted_include  = False
    for line in top:
        if not inserted_atomtypes and line.strip().startswith('#include "amber99sb-ildn.ff/forcefield.itp"'):
            new_top.append(line)
            new_top.append("\n; === Ligand atomtypes ===\n")
            new_top.extend(atomtypes_block)
            new_top.append("\n")
            inserted_atomtypes = True
            continue
        if not inserted_include and line.strip().startswith("[ system ]"):
            new_top.append(f'; Include ligand topology\n#include "{LIGAND_NAME}.acpype/{LIGAND_NAME}_clean.itp"\n\n')
            inserted_include = True
        if line.strip().startswith("[ molecules ]"):
            new_top.append("[ molecules ]\n")
            new_top.append("; Compound        #mols\n")
            new_top.append(f"Protein_chain_A     1\n")
            new_top.append(f"{mol_name:<20} 1\n")
            break
        new_top.append(line)

    with open(os.path.join(md_dir, "topol.top"), "w") as f:
        f.writelines(new_top)

    # ---------- [7] 建盒加水 ----------
    print("\n[7] editconf 建盒子 ...")
    run(["gmx", "editconf", "-f", "complex_initial.gro",
         "-o", "complex_box.gro", "-bt", "cubic", "-d", "1.0", "-c"], cwd=md_dir)

    print("\n[8] solvate 加水 ...")
    run(["gmx", "solvate", "-cp", "complex_box.gro",
         "-cs", "spc216.gro", "-o", "complex_solv.gro",
         "-p", "topol.top"], cwd=md_dir)

    print("\n[9] 生成 final_check.pdb 供 PyMOL 检查 ...")
    run(["gmx", "editconf", "-f", "complex_solv.gro",
         "-o", "final_check.pdb"], cwd=md_dir)

    print(f"\n[✓] 全部完成！MD 目录: {md_dir}")

if __name__ == "__main__":
    main()