"""
04_md_analysis.py
Description: Extract pose1 from docked PDBQT to SDF/PDB, merge protein and ligand GRO, and parse GROMACS XVG results.
"""
import os
import yaml
import pandas as pd
from pathlib import Path
from rdkit import Chem

ROOT = Path(__file__).resolve().parent
with open(ROOT / "configs" / "config.yaml", "r", encoding="utf-8") as f:
    CFG = yaml.safe_load(f)

PATHS = CFG["paths"]


def extract_pose1(candidates, out_dir="md_inputs"):
    os.makedirs(ROOT / out_dir, exist_ok=True)
    for cid in candidates:
        sdf = ROOT / f"{cid}_ligand.sdf"
        if not sdf.exists():
            print(f"{cid}: 缺少 {sdf}")
            continue
        suppl = Chem.SDMolSupplier(str(sdf), removeHs=False)
        mol = suppl[0] if len(suppl) > 0 else None
        if mol is None:
            continue
        out_pdb = ROOT / out_dir / f"{cid}_pose1.pdb"
        Chem.MolToPDBFile(mol, str(out_pdb))
        print(f"{cid} -> {out_pdb}")


def merge_gro(protein_gro, ligand_gro, output_gro):
    with open(protein_gro) as f:
        p = f.readlines()
    with open(ligand_gro) as f:
        l = f.readlines()
    n_p, n_l = int(p[1].strip()), int(l[1].strip())
    total = n_p + n_l
    out = [p[0], f"{total}\n"] + p[2:-1] + l[2:-1] + [p[-1]]
    with open(output_gro, "w") as f:
        f.writelines(out)
    print(f"合并 {n_p}+{n_l}={total} -> {output_gro}")


def parse_xvg_mean(xvg_path):
    vals = []
    with open(xvg_path) as f:
        for line in f:
            if line.startswith(("#", "@", "&")):
                continue
            parts = line.split()
            if len(parts) >= 2:
                vals.append(float(parts[1]))
    return sum(vals) / len(vals) if vals else None


if __name__ == "__main__":
    # 1) 提取 6 个候选 pose1
    candidates = [
        "CHEMBL6001037", "CHEMBL5920247", "CHEMBL5571836",
        "CHEMBL3742060", "CHEMBL5959712", "CHEMBL5805459",
    ]
    extract_pose1(candidates)

    # 2) 合并蛋白+配体 gro（需要先跑完 gmx pdb2gmx 和 acpype）
    protein_gro = ROOT / "protein.gro"
    ligand_gro = ROOT / "CHEMBL6001037.acpype" / "CHEMBL6001037_GMX.gro"
    if protein_gro.exists() and ligand_gro.exists():
        merge_gro(str(protein_gro), str(ligand_gro), str(ROOT / "complex_CHEMBL6001037.gro"))

    # 3) 解析 RMSD
    for name in ["rmsd_backbone.xvg", "rmsd_ligand.xvg"]:
        p = ROOT / name
        if p.exists():
            print(name, "平均 =", parse_xvg_mean(str(p)))
