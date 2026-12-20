"""
02_batch_docking.py
Description: Batch docking with AutoDock Vina using config parameters, rescore missing poses, merge and select top N.
"""
import os
import re
import yaml
import subprocess
import time
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parent
with open(ROOT / "configs" / "config.yaml", "r", encoding="utf-8") as f:
    CFG = yaml.safe_load(f)

DOCK = CFG["docking"]
PATHS = CFG["paths"]
RECEPTOR = ROOT / CFG["receptor"]["pdbqt"]


def batch_docking():
    lig_dir = ROOT / PATHS["ligands_pdbqt"]
    out_dir = ROOT / PATHS["docking_results"]
    os.makedirs(out_dir, exist_ok=True)
    ligands = sorted([f for f in os.listdir(lig_dir) if f.endswith(".pdbqt")])
    results, failed = [], []
    start = time.time()

    for i, lig in enumerate(ligands):
        cid = lig.replace(".pdbqt", "")
        out_path = out_dir / f"{cid}_out.pdbqt"
        if out_path.exists():
            continue
        cmd = [
            DOCK["vina_bin"],
            "--receptor", str(RECEPTOR),
            "--ligand", str(lig_dir / lig),
            "--center_x", str(DOCK["center_x"]),
            "--center_y", str(DOCK["center_y"]),
            "--center_z", str(DOCK["center_z"]),
            "--size_x", str(DOCK["size_x"]),
            "--size_y", str(DOCK["size_y"]),
            "--size_z", str(DOCK["size_z"]),
            "--exhaustiveness", str(DOCK["exhaustiveness"]),
            "--out", str(out_path),
            "--cpu", str(DOCK["cpu"]),
        ]
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=DOCK["timeout"])
            if proc.returncode != 0:
                failed.append((cid, proc.stderr.strip()[:100]))
                continue
            affinity = None
            for line in proc.stdout.splitlines():
                line = line.strip()
                if line.startswith("1 "):
                    parts = line.split()
                    if len(parts) >= 2:
                        affinity = float(parts[1])
                        break
            if affinity is not None:
                results.append({"chembl_id": cid, "affinity": affinity})
            else:
                failed.append((cid, "no affinity parsed"))
        except subprocess.TimeoutExpired:
            failed.append((cid, "timeout"))
        except Exception as e:
            failed.append((cid, str(e)))

    if results:
        df = pd.DataFrame(results).sort_values("affinity")
        df.to_csv(ROOT / "docking_results.csv", index=False)
    if failed:
        pd.DataFrame(failed, columns=["chembl_id", "reason"]).to_csv(ROOT / "docking_failed.csv", index=False)
    print(f"Docking 完成: 成功 {len(results)}, 失败 {len(failed)}")


def rescore_and_merge():
    rescore_csv = ROOT / "rescore_results.csv"
    main_csv = ROOT / "docking_results.csv"
    frames = []
    if main_csv.exists():
        frames.append(pd.read_csv(main_csv))
    if rescore_csv.exists():
        frames.append(pd.read_csv(rescore_csv))
    if not frames:
        print("没有可合并的结果")
        return
    merged = pd.concat(frames).drop_duplicates(subset="chembl_id", keep="first").sort_values("affinity")
    merged.to_csv(ROOT / "docking_results_full.csv", index=False)
    top_n = DOCK["top_n"]
    top = merged.head(top_n)
    top.to_csv(ROOT / "top50_docking.csv", index=False)
    print(f"合并 {len(merged)} 条，top{top_n} 已保存")


if __name__ == "__main__":
    batch_docking()
    rescore_and_merge()
