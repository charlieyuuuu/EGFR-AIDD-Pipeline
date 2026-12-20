import argparse
import subprocess
import sys

STAGES = {
    "prep": "01_data_prep.py",
    "docking": "02_batch_docking.py",
    "qsar": "03_qsar_model.py",
    "md": "04_md_analysis.py",
    "admet": "05_admet_mmpbsa.py",
}

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--stage", choices=["all"] + list(STAGES), default="all")
    args = p.parse_args()
    targets = STAGES.values() if args.stage == "all" else [STAGES[args.stage]]
    for t in targets:
        print(f"=== Running {t} ===")
        r = subprocess.run([sys.executable, t])
        if r.returncode != 0:
            sys.exit(r.returncode)

if __name__ == "__main__":
    main()
