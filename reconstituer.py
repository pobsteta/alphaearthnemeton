"""Recrée v3pts.csv, v3b.gpkg et c_<annee>.npy attendus par data-raw/essences_suite.
Usage : python3 reconstituer.py <dossier du zip national décompressé> <dossier de sortie>"""
import os, shutil, sys
import numpy as np, pandas as pd
ici = os.path.dirname(os.path.abspath(__file__)); nat, sortie = sys.argv[1:3]
os.makedirs(sortie, exist_ok=True)
for a in (2020, 2021, 2023, 2024):
    np.save(f"{sortie}/c_{a}.npy", np.vstack([np.load(f"{nat}/national_{a}.npz")["e"], np.load(f"{ici}/v3_{a}.npz")["e"]]))
q = np.load(f"{ici}/v3_2022.npz")["e"].astype(np.float32)
m = pd.read_csv(f"{ici}/v3_points.csv.gz", dtype={"code": str}, low_memory=False)
e = pd.DataFrame(np.sign(q) * (q / 127.5) ** 2, columns=[f"A{i:02d}" for i in range(64)])
pd.concat([m, e], axis=1).to_csv(f"{sortie}/v3pts.csv", index=False)
shutil.copy(f"{ici}/v3b.gpkg", sortie)
