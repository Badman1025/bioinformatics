cd MD_Setup/GPC1_estradiol

echo "Backbone" "Protein" | gmx rms -s npt.tpr -f npt.xtc -o rmsd.xvg -tu ns
echo "Protein" | gmx gyrate -s npt.tpr -f npt.xtc -o gyrate.xvg
echo "Protein" "System" | gmx trjconv -s npt.tpr -f npt.xtc -o npt_center.xtc -pbc mol -center
echo "Protein" | gmx rmsf -s npt.tpr -f npt_center.xtc -o rmsf.xvg -res

echo -e "name 13 Ligand\nq" | gmx make_ndx -f npt.tpr -o index.ndx > /dev/null 2>&1
printf "1\n13\n" | gmx hbond -s npt.tpr -f npt.xtc -n index.ndx -num hbnum.xvg -tu ns -r 0.35 > /dev/null 2>&1

cat << 'EOF' > plot_all.py
import numpy as np
import matplotlib.pyplot as plt
import os
from matplotlib.backends.backend_pdf import PdfPages

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']
plt.rcParams['axes.linewidth'] = 1.2
plt.rcParams['xtick.major.size'] = 5
plt.rcParams['ytick.major.size'] = 5

def read_xvg(filename):
    if not os.path.exists(filename):
        return None, None
    try:
        data = np.loadtxt(filename, comments=['#', '@'])
        return data[:, 0], data[:, 1]
    except:
        return None, None

pdf = PdfPages('Dynamics_Analysis.pdf')

time_rmsd, rmsd = read_xvg("rmsd.xvg")
if time_rmsd is not None:
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(time_rmsd, rmsd * 10, color='#1f77b4', linewidth=1.5)
    avg_rmsd = np.mean(rmsd[len(rmsd)//2:] * 10)
    ax.axhline(y=avg_rmsd, color='red', linestyle='--', linewidth=1.2, label=f'Avg: {avg_rmsd:.2f} A')
    ax.set_xlabel('Time (ns)', fontsize=12)
    ax.set_ylabel('Backbone RMSD (A)', fontsize=12)
    ax.set_title('Protein Backbone RMSD', fontsize=14, fontweight='bold')
    ax.legend(frameon=False, fontsize=10)
    ax.grid(True, linestyle='--', alpha=0.6)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close()

time_rg, rg = read_xvg("gyrate.xvg")
if time_rg is not None:
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(time_rg, rg, color='#2ca02c', linewidth=1.5)
    ax.set_xlabel('Time (ns)', fontsize=12)
    ax.set_ylabel('Radius of Gyration (nm)', fontsize=12)
    ax.set_title('Protein Radius of Gyration (Rg)', fontsize=14, fontweight='bold')
    ax.grid(True, linestyle='--', alpha=0.6)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close()

resi_rmsf, rmsf = read_xvg("rmsf.xvg")
if resi_rmsf is not None:
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.plot(resi_rmsf, rmsf * 10, color='#d62728', linewidth=1.2)
    ax.set_xlabel('Residue Number', fontsize=12)
    ax.set_ylabel('RMSF (A)', fontsize=12)
    ax.set_title('Residue Fluctuation (RMSF)', fontsize=14, fontweight='bold')
    ax.grid(True, linestyle='--', alpha=0.6)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close()

time_hb, hbonds = read_xvg("hbnum.xvg")
if time_hb is not None:
    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(time_hb, hbonds, color='#9467bd', linewidth=1.5)
    if np.sum(hbonds) == 0:
        ax.text(0.5, 0.5, 'No H-bonds found', transform=ax.transAxes, ha='center', va='center', color='red')
    ax.set_xlabel('Time (ns)', fontsize=12)
    ax.set_ylabel('Number of H-bonds', fontsize=12)
    ax.set_title('Protein-Ligand Hydrogen Bonds', fontsize=14, fontweight='bold')
    ax.grid(True, linestyle='--', alpha=0.6)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close()

pdf.close()
EOF

python plot_all.py