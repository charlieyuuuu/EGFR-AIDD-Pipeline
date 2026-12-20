import yaml
from pathlib import Path
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parent.parent

def test_config_exists():
    cfg = yaml.safe_load((ROOT / "configs" / "config.yaml").read_text())
    assert "docking" in cfg
    assert cfg["docking"]["exhaustiveness"] == 8

def test_fingerprint_shape():
    mol = Chem.MolFromSmiles("CCO")
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
    arr = np.array(fp)
    assert arr.shape == (2048,)
