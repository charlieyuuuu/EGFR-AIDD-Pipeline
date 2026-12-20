import os
import yaml
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parent
with open(ROOT / "configs" / "config.yaml", "r", encoding="utf-8") as f:
    CFG = yaml.safe_load(f)

PATHS = CFG["paths"]
ADMET = CFG["admet"]


def run_admet_prediction():
    os.environ["CUDA_VISIBLE_DEVICES"] = ADMET["cuda_visible_devices"]
    from admet_ai import ADMETModel
    top50 = pd.read_csv(ROOT / "top50_docking.csv")
    raw = pd.read_csv(ROOT / (PATHS["chembl203_actives_csv"] if (ROOT / PATHS["chembl203_actives_csv"]).exists() else PATHS["actives_csv"]))
    top50 = top50.merge(raw[["chembl_id", "smiles"]], on="chembl_id", how="left").dropna(subset=["smiles"])
    model = ADMETModel()
    res = model.predict(smiles=top50["smiles"].tolist())
    core = res[["hERG", "Caco2_Wang", "CYP3A4_Veith", "Half_Life_Obach"]]
    df = pd.concat([top50[["chembl_id", "affinity", "smiles"]], core], axis=1)
    df.to_csv(ROOT / "top50_ADMET_evaluated.csv", index=False)
    print("ADMET 完成 -> top50_ADMET_evaluated.csv")


if __name__ == "__main__":
    run_admet_prediction()
