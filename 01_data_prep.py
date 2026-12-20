"""
01_data_prep.py
Description: Download ChEMBL actives for EGFR, apply Lipinski filter, generate 3D conformers, and convert to PDBQT.
"""
import os
import time
import yaml
import pandas as pd
from pathlib import Path
from chembl_webresource_client.new_client import new_client
from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, AllChem

ROOT = Path(__file__).resolve().parent
with open(ROOT / "configs" / "config.yaml", "r", encoding="utf-8") as f:
    CFG = yaml.safe_load(f)

PREP = CFG["data_prep"]
PATHS = CFG["paths"]


def download_chembl():
    target_uniprot = PREP["target_uniprot"]
    target = new_client.target
    tq = target.search(target_uniprot).filter(
        organism__iexact=PREP["target_organism"]
    ).only(["target_chembl_id", "pref_name"])
    tinfo = tq[0]
    tid = tinfo["target_chembl_id"]
    print(f"靶点: {tinfo['pref_name']} ({tid})")

    activity = new_client.activity
    res = activity.filter(
        target_chembl_id=tid,
        standard_type=PREP["activity_type"],
        standard_relation=PREP["standard_relation"],
        pchembl_value__isnull=False,
    ).only(["molecule_chembl_id", "canonical_smiles", "standard_value", "standard_units", "pchembl_value"])

    records, seen = [], set()
    for r in res:
        cid = r["molecule_chembl_id"]
        if cid in seen:
            continue
        seen.add(cid)
        records.append({
            "chembl_id": cid,
            "smiles": r["canonical_smiles"],
            "IC50": r["standard_value"],
            "units": r["standard_units"],
            "pChEMBL": r["pchembl_value"],
        })
    df = pd.DataFrame(records)
    out = ROOT / PATHS["actives_csv"]
    df.to_csv(out, index=False)
    print(f"下载完成: {len(df)} 条 -> {out}")


def filter_lipinski():
    src = ROOT / (PATHS["chembl203_actives_csv"] if (ROOT / PATHS["chembl203_actives_csv"]).exists() else PATHS["actives_csv"])
    df = pd.read_csv(src)
    records, invalid = [], 0
    for _, row in df.iterrows():
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None:
            invalid += 1
            continue
        mw = Descriptors.MolWt(mol)
        logp = Descriptors.MolLogP(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        violations = sum([mw > PREP["max_mw"], logp > PREP["max_logp"], hbd > PREP["max_hbd"], hba > PREP["max_hba"]])
        records.append({"chembl_id": row["chembl_id"], "smiles": row["smiles"], "MW": round(mw, 2), "LogP": round(logp, 2), "HBD": hbd, "HBA": hba, "violations": violations, "pChEMBL": row["pChEMBL"]})
    res = pd.DataFrame(records)
    filtered = res[res["violations"] <= PREP["max_violations"]].copy()
    out = ROOT / PATHS["druglike_csv"]
    filtered.to_csv(out, index=False)
    print(f"Lipinski 过滤: {len(res)} -> {len(filtered)}，无效 SMILES {invalid}")


def embed(sample_only=False):
    df = pd.read_csv(ROOT / PATHS["druglike_csv"])
    df = df[df["MW"] <= PREP["embed_max_mw"]].copy()
    if sample_only:
        df = df.sample(n=PREP["sample_n"], random_state=PREP["random_seed"]).reset_index(drop=True)
        df.to_csv(ROOT / "sample_100.csv", index=False)
    out_dir = ROOT / PATHS["ligands_3d"]
    os.makedirs(out_dir, exist_ok=True)
    success, skipped, failed = 0, 0, []
    for _, row in df.iterrows():
        cid = row["chembl_id"]
        sdf = out_dir / f"{cid}.sdf"
        if sdf.exists():
            skipped += 1
            continue
        mol = Chem.MolFromSmiles(row["smiles"])
        if mol is None:
            failed.append((cid, "SMILES parse failed"))
            continue
        mol = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = PREP["random_seed"]
        if AllChem.EmbedMolecule(mol, params) != 0:
            failed.append((cid, "3D embedding failed"))
            continue
        try:
            AllChem.MMFFOptimizeMolecule(mol)
        except Exception as e:
            failed.append((cid, f"MMFF failed: {e}"))
            continue
        w = Chem.SDWriter(str(sdf))
        w.write(mol)
        w.close()
        success += 1
    print(f"3D 生成完成: 成功 {success}, 跳过 {skipped}, 失败 {len(failed)}")


def convert_to_pdbqt():
    from meeko import MoleculePreparation, PDBQTWriterLegacy
    in_dir = ROOT / PATHS["ligands_3d"]
    out_dir = ROOT / PATHS["ligands_pdbqt"]
    os.makedirs(out_dir, exist_ok=True)
    files = sorted([f for f in os.listdir(in_dir) if f.endswith(".sdf")])
    success, skipped, failed = 0, 0, []
    for fname in files:
        cid = fname.replace(".sdf", "")
        out = out_dir / f"{cid}.pdbqt"
        if out.exists():
            skipped += 1
            continue
        suppl = Chem.SDMolSupplier(str(in_dir / fname), removeHs=False)
        mol = suppl[0] if len(suppl) > 0 else None
        if mol is None:
            failed.append((cid, "RDKit read failed"))
            continue
        try:
            prep = MoleculePreparation()
            setups = prep.prepare(mol)
            pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
            if not ok:
                failed.append((cid, f"Meeko: {err}"))
                continue
            out.write_text(pdbqt)
            success += 1
        except Exception as e:
            failed.append((cid, str(e)))
    print(f"PDBQT 转换完成: 成功 {success}, 跳过 {skipped}, 失败 {len(failed)}")


if __name__ == "__main__":
    download_chembl()
    filter_lipinski()
    embed(sample_only=True)
    # embed(sample_only=False)  # 全量时取消注释
    convert_to_pdbqt()
