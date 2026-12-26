"""Metriques du nuage de points LiDAR HD autour des points de l'echantillon.

Lecture par morceaux des dalles COPC de l'IGN (requetes HTTP Range) : seule
une fenetre de 20 m autour de chaque point est lue, rien n'est garde sur
disque. Reprenable : les points deja ecrits dans la sortie sont sautes.

    python -I lidar_nuage.py lidar_echantillon.csv lidar_nuage.csv [processus]

Il faut laspy avec lazrs : pip install "laspy[lazrs]". Une fenetre coute
environ 5 Mo ; le service limite le debit (reponses 429, reprises avec
attente) : compter deux jours pour 12 000 points.
"""
import csv
import datetime as dt
import os
import sys
import time
from multiprocessing import Pool

import laspy
import numpy as np
from laspy.copc import Bounds

DEMI = 10.0
GPS0 = dt.datetime(1980, 1, 6)
COLONNES = [
    "patch_id", "n_pts", "n_sol", "penetration", "couv2_prem", "couv5_prem",
    "h_p25", "h_p50", "h_p75", "h_p95", "h_et",
    "prof_0_05", "prof_05_2", "prof_2_5", "prof_5_10", "prof_10_20", "prof_20",
    "multi_prem", "n_echos_prem",
    "i_sol", "i_canopee", "i_canopee_rel", "i_canopee_cv", "i_dernier_rel", "i_haut_rel",
    "angle", "date_vol",
]


def metriques(p, x0, y0):
    cl = np.asarray(p.classification)
    # La requete rend les noeuds entiers de l'octree : on recoupe a la fenetre.
    px, py = np.asarray(p.x), np.asarray(p.y)
    dedans = (np.abs(px - x0) <= DEMI) & (np.abs(py - y0) <= DEMI)
    garde = dedans & np.isin(cl, [1, 2, 3, 4, 5])
    if garde.sum() < 50:
        return None
    x, y, z = np.asarray(p.x)[garde], np.asarray(p.y)[garde], np.asarray(p.z)[garde]
    cl = cl[garde]
    it = np.asarray(p.intensity, dtype=float)[garde]
    rn = np.asarray(p.return_number)[garde]
    nr = np.asarray(p.number_of_returns)[garde]
    sol = cl == 2
    # Hauteur normalisee : plan ajuste sur les points sol de la fenetre.
    if sol.sum() >= 10:
        A = np.c_[np.ones(sol.sum()), x[sol] - x0, y[sol] - y0]
        coef, *_ = np.linalg.lstsq(A, z[sol], rcond=None)
        hn = z - (coef[0] + coef[1] * (x - x0) + coef[2] * (y - y0))
    else:
        hn = z - np.percentile(z, 1)
    prem = rn == 1
    veg = (~sol) & (hn > 2)
    hv = hn[veg]
    i_sol = np.median(it[sol]) if sol.sum() >= 5 else np.nan
    ic = it[prem & veg]
    i_can = np.median(ic) if ic.size >= 5 else np.nan
    dern = (rn == nr) & veg
    haut = veg & (hn > np.percentile(hv, 75)) if hv.size >= 20 else veg
    bornes = [-np.inf, 0.5, 2, 5, 10, 20, np.inf]
    prof = np.histogram(np.clip(hn, -1, 100), bins=bornes)[0] / hn.size
    q = np.percentile(hv, [25, 50, 75, 95]) if hv.size >= 5 else [np.nan] * 4
    gps = np.median(np.asarray(p.gps_time))
    date = (GPS0 + dt.timedelta(seconds=float(gps) + 1e9)).date().isoformat()

    def rel(v):
        return v / i_sol if np.isfinite(i_sol) and i_sol > 0 else np.nan

    return [
        int(garde.sum()), int(sol.sum()), sol.mean(),
        np.mean(hn[prem] > 2) if prem.any() else np.nan,
        np.mean(hn[prem] > 5) if prem.any() else np.nan,
        *q, np.std(hv) if hv.size >= 5 else np.nan,
        *prof,
        np.mean(nr[prem] > 1) if prem.any() else np.nan,
        np.mean(nr[prem]) if prem.any() else np.nan,
        i_sol, i_can, rel(i_can),
        np.std(ic) / np.mean(ic) if ic.size >= 5 and np.mean(ic) > 0 else np.nan,
        rel(np.median(it[dern])) if dern.sum() >= 5 else np.nan,
        rel(np.median(it[haut])) if haut.sum() >= 5 else np.nan,
        float(np.mean(np.abs(np.asarray(p.scan_angle)[garde]))) * (0.006 if p.point_format.id >= 6 else 1.0),
        date,
    ]


def traiter_dalle(args):
    url, lignes = args
    sorties = []
    for essai in range(8):
        try:
            with laspy.CopcReader.open(url) as rd:
                for l in lignes:
                    x0, y0 = float(l["x"]), float(l["y"])
                    p = rd.query(Bounds(mins=np.array([x0 - DEMI, y0 - DEMI]),
                                        maxs=np.array([x0 + DEMI, y0 + DEMI])))
                    m = metriques(p, x0, y0)
                    sorties.append([l["patch_id"]] + (m if m is not None else [""] * (len(COLONNES) - 1)))
            return sorties
        except Exception as e:  # coupure reseau : on recommence la dalle
            erreur = repr(e)
            sorties = []
            # 429 : le serveur limite le debit ; attente croissante.
            time.sleep(30 * (essai + 1) if "429" in erreur else 5 * (essai + 1))
    print("ECHEC", url, erreur, flush=True)
    return []


def main():
    entree, sortie = sys.argv[1], sys.argv[2]
    proc = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    with open(entree, newline="", encoding="utf-8") as f:
        lignes = list(csv.DictReader(f))
    faits = set()
    if os.path.exists(sortie):
        with open(sortie, newline="", encoding="utf-8") as f:
            faits = {r["patch_id"] for r in csv.DictReader(f)}
    reste = [l for l in lignes if l["patch_id"] not in faits]
    dalles = {}
    for l in reste:
        dalles.setdefault(l["url"], []).append(l)
    print(f"{len(reste)} points a lire sur {len(dalles)} dalles ({len(faits)} deja faits)", flush=True)
    neuf = not os.path.exists(sortie)
    t0 = time.time()
    with open(sortie, "a", newline="", encoding="utf-8") as f, Pool(proc) as pool:
        w = csv.writer(f)
        if neuf:
            w.writerow(COLONNES)
        for k, res in enumerate(pool.imap_unordered(traiter_dalle, dalles.items()), 1):
            w.writerows(res)
            f.flush()
            if k % 100 == 0:
                print(f"{time.strftime('%H:%M:%S')} {k}/{len(dalles)} dalles, {time.time() - t0:.0f} s", flush=True)
    print("FIN", flush=True)


if __name__ == "__main__":
    main()
