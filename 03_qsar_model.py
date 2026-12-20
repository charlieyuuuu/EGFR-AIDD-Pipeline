"""
03_qsar_model.py
Description: Train Morgan fingerprint + Random Forest QSAR model, predict top50, and compute correlation with docking.
"""
import yaml
import numpy as np
import pandas as pd
from pathlib import Path
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem
from sklearn.model_selection import train_test_split
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_squared_error, r2_score
from scipy.stats import pearsonr, spearmanr

rdBase.DisableLog("rdApp.warning")

ROOT = Path(__file__).resolve().parent
with open(ROOT / "configs" / "config.yaml", "r", encoding="utf-8") as f:
    CFG = yaml.safe_load(f)

QSAR = CFG["qsar"]
PATHS = CFG["paths"]


def smiles_to_fp(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    return np.array(AllChem.GetMorganFingerprintAsBitVect(mol, QSAR["radius"], nBits=QSAR["n_bits"]))


def train_and_predict():
    src = ROOT / (PATHS["chembl203_actives_csv"] if (ROOT / PATHS["chembl203_actives_csv"]).exists() else PATHS["actives_csv"])
    df = pd.read_csv(src).dropna(subset=["smiles", "pChEMBL"])
    df["pChEMBL"] = pd.to_numeric(df["pChEMBL"], errors="coerce")
    df = df.dropna(subset=["pChEMBL"])

    fps, ys = [], []
    for _, row in df.iterrows():
        fp = smiles_to_fp(row["smiles"])
        if fp is not None:
            fps.append(fp)
            ys.append(row["pChEMBL"])
    X, y = np.array(fps), np.array(ys)
    X_tr, X_te, y_tr, y_te = train_test_split(X, y, test_size=QSAR["test_size"], random_state=QSAR["random_seed"])
    model = RandomForestRegressor(
        n_estimators=QSAR["n_estimators"],
        max_depth=QSAR["max_depth"],
        min_samples_leaf=QSAR["min_samples_leaf"],
        random_state=QSAR["random_seed"],
        n_jobs=-1,
    )
    model.fit(X_tr, y_tr)
    pred = model.predict(X_te)
    print(f"QSAR 测试集 R2={r2_score(y_te, pred):.3f}, RMSE={np.sqrt(mean_squared_error(y_te, pred)):.3f}")

    top50 = pd.read_csv(ROOT / "top50_docking.csv")
    lookup = df.set_index("chembl_id")["smiles"].to_dict()
    rows, fp_list = [], []
    for _, r in top50.iterrows():
        smi = lookup.get(r["chembl_id"])
        if not smi:
            continue
        fp = smiles_to_fp(smi)
        if fp is not None:
            fp_list.append(fp)
            rows.append({"chembl_id": r["chembl_id"], "affinity": r["affinity"], "smiles": smi})
    if fp_list:
        preds = model.predict(np.array(fp_list))
        for item, p in zip(rows, preds):
            item["predicted_pIC50"] = round(float(p), 2)
        out = pd.DataFrame(rows).sort_values("predicted_pIC50", ascending=False)
        out.to_csv(ROOT / "top50_qsar_prediction.csv", index=False)

        # 相关性分析
        out["docking_score"] = -out["affinity"]
        pr, _ = pearsonr(out["docking_score"], out["predicted_pIC50"])
        sr, _ = spearmanr(out["docking_score"], out["predicted_pIC50"])
        print(f"Pearson r={pr:.3f}, Spearman r={sr:.3f}")


if __name__ == "__main__":
    train_and_predict()
