import os
import re
import glob
import subprocess
from datetime import datetime

PROTEIN_PDB = "4BWE-GPC1.pdb"
PROTEIN_NAME = "GPC1"
BOX_SIZE = 20
EXHAUSTIVENESS = 8
VINA_SEED = 42
VINA_CPU = 0
FIXED_CENTER = None

def run(cmd, **kw):
    print(f"\n>>> {' '.join(cmd) if isinstance(cmd, list) else cmd}")
    try:
        return subprocess.run(cmd, check=True, text=True, capture_output=True, **kw)
    except subprocess.CalledProcessError as e:
        print("!! 命令失败:", e)
        print("stdout:", e.stdout)
        print("stderr:", e.stderr)
        raise

def parse_vina_mode1(log_file):
    try:
        txt = open(log_file).read()
        m = re.search(r'-----+\+------------.*?\n\s*1\s+(-?\d+\.\d+)', txt, re.S)
        if m: return float(m.group(1))
    except Exception: pass
    return None

def detect_pocket_center(pdb_path):
    het_xyz, heavy_xyz = [], []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("HETATM"):
                het_xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            elif line.startswith("ATOM") and line[76:78].strip() != "H":
                heavy_xyz.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    if het_xyz:
        n = len(het_xyz)
        return (sum(p[0] for p in het_xyz)/n, sum(p[1] for p in het_xyz)/n, sum(p[2] for p in het_xyz)/n), "ligand"
    if heavy_xyz:
        n = len(heavy_xyz)
        return (sum(p[0] for p in heavy_xyz)/n, sum(p[1] for p in heavy_xyz)/n, sum(p[2] for p in heavy_xyz)/n), "protein"
    raise RuntimeError("PDB 中没有原子！")

CURRENT_DIR = os.getcwd()
RUN_ID = datetime.now().strftime("%Y%m%d_%H%M%S")
TEMP_DIR = os.path.join(CURRENT_DIR, "Docking_Temp", RUN_ID)
RESULT_DIR = os.path.join(CURRENT_DIR, "Docking_Results", RUN_ID)
os.makedirs(TEMP_DIR, exist_ok=True)
os.makedirs(RESULT_DIR, exist_ok=True)

print("\n[1] 提取纯 A 链并获取中心...")
temp_chainA_het = os.path.join(TEMP_DIR, f"{PROTEIN_NAME}_A_het.pdb")
run(["pymol", "-cq", "-d", f"load {os.path.join(CURRENT_DIR, PROTEIN_PDB)}, prot; remove solvent; remove not polymer and not chain A; save {temp_chainA_het}, prot"])

if FIXED_CENTER:
    CX, CY, CZ = FIXED_CENTER
else:
    (CX, CY, CZ), src = detect_pocket_center(temp_chainA_het)
print(f"  盒子中心: ({CX:.3f}, {CY:.3f}, {CZ:.3f}) [来源: {src}]")

pure_A_pdb = os.path.join(RESULT_DIR, "GPC1_receptor.pdb")
with open(temp_chainA_het) as f, open(pure_A_pdb, "w") as g:
    for line in f:
        if not line.startswith("HETATM"): g.write(line)

print("\n[2] 开始对接...")
run(["obabel", pure_A_pdb, "-O", os.path.join(TEMP_DIR, "rec.pdbqt"), "-xr"])
sdf_files = sorted(glob.glob(os.path.join(CURRENT_DIR, "*.sdf")))
scores = []

for idx, sdf in enumerate(sdf_files, 1):
    LIG = os.path.splitext(os.path.basename(sdf))[0]
    print(f"[{idx}/{len(sdf_files)}] {LIG}")
    lig_pdbqt = os.path.join(TEMP_DIR, f"{LIG}.pdbqt")
    run(["obabel", sdf, "-O", lig_pdbqt, "-h", "-p", "7.4"])
    
    out_docked = os.path.join(RESULT_DIR, f"{LIG}_docked.pdbqt")
    log_file = os.path.join(RESULT_DIR, f"vina_{LIG}.log")
    conf = f"receptor = {os.path.join(TEMP_DIR, 'rec.pdbqt')}\nligand = {lig_pdbqt}\ncenter_x = {CX:.3f}\ncenter_y = {CY:.3f}\ncenter_z = {CZ:.3f}\nsize_x = {BOX_SIZE}\nsize_y = {BOX_SIZE}\nsize_z = {BOX_SIZE}\nout = {out_docked}\nexhaustiveness = {EXHAUSTIVENESS}\nseed = {VINA_SEED}\ncpu = {VINA_CPU}\n"
    open(os.path.join(TEMP_DIR, f"conf_{LIG}.txt"), "w").write(conf)
    run(["vina", "--config", os.path.join(TEMP_DIR, f"conf_{LIG}.txt"), "--log", log_file])
    
    score = parse_vina_mode1(log_file)
    scores.append((LIG, score))
    # 把 pose 转成 pdb 方便查看
    run(["obabel", out_docked, "-O", os.path.join(RESULT_DIR, f"{LIG}_docked.pdb"), "-f", "1", "-l", "1"])

with open(os.path.join(RESULT_DIR, "scores.csv"), "w") as f:
    f.write("ligand,mode1_affinity\n")
    for name, s in scores: f.write(f"{name},{s}\n")
print(f"\n[✓] 对接完成！检查 {RESULT_DIR}/scores.csv 以及 xxx_docked.pdb")