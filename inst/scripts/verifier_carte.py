#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verifier_carte.py
=================
Confronte la carte des essences à la BD Forêt V2, à la carte OSO et à la
carte de confiance.

  essences_aef/venv/bin/python verifier_carte.py                  # dossier essences_aef
  essences_aef/venv/bin/python verifier_carte.py AUTRE_DOSSIER
  essences_aef/venv/bin/python verifier_carte.py --oso /chemin/oso.tif
  essences_aef/venv/bin/python verifier_carte.py --cartes carte_bdforet

Pour chaque carte essences_*.tif du dossier carte/ :
  1. surface (ha) par type BD Forêt (lignes) et par essence prédite (colonnes) ;
  2. surface (ha) par classe OSO (lignes) et par essence prédite (colonnes),
     puis accord feuillus / résineux entre OSO et la carte ;
  3. confiance moyenne et part de pixels peu sûrs, par essence prédite.
Les tableaux sont aussi écrits en CSV à côté de la carte.

OSO : produit Theia / CESBIO, nomenclature à 23 classes (2018 et après),
celle du cache nemeton (<cache>/oso/oso.tif, EPSG:2154, 10 m). Le fichier
est rééchantillonné au plus proche voisin sur la grille de la carte.
"""
import argparse
import json
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.enums import Resampling
from rasterio.features import rasterize
from rasterio.warp import reproject

SEUIL = 50          # confiance (0-100) en dessous de laquelle un pixel est dit peu sûr
OSO_DEFAUT = Path.home() / ".local/share/nemeton/cache/oso/oso.tif"
OSO_CLASSES = {
    1: "Bâti dense", 2: "Bâti diffus", 3: "Zones industrielles et commerciales", 4: "Routes",
    5: "Colza", 6: "Céréales à paille", 7: "Protéagineux", 8: "Soja", 9: "Tournesol",
    10: "Maïs", 11: "Riz", 12: "Tubercules et racines", 13: "Prairies", 14: "Vergers",
    15: "Vignes", 16: "Forêt de feuillus", 17: "Forêt de conifères", 18: "Pelouses",
    19: "Landes ligneuses", 20: "Surfaces minérales", 21: "Plages et dunes",
    22: "Glaciers et neiges", 23: "Eau",
}
OSO_FEUILLUS, OSO_CONIFERES = 16, 17
# Indices de classe PureForest : 0 à 4 feuillus (chênes, hêtre, châtaignier, robinier),
# 5 à 12 résineux (pins, sapin, épicéa, mélèze, douglas). Sert quand la carte ne dit rien.
ESSENCES_FEUILLUES = {0, 1, 2, 3, 4}

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument("travail", nargs="?", default="essences_aef", help="dossier de travail du lanceur")
p.add_argument("--oso", default=None, help=f"carte OSO (défaut : {OSO_DEFAUT} si elle existe)")
p.add_argument("--cartes", default="carte",
               help="sous-dossier des cartes : carte (PureForest) ou carte_bdforet (étiquettes BD Forêt)")
args = p.parse_args()

travail = Path(args.travail)
cartes = sorted((travail / args.cartes).glob("essences_*.tif"))
if not cartes:
    sys.exit(f"Aucune carte essences_*.tif dans {travail / args.cartes}")
masques = sorted((travail / "donnees").glob("bdforet_*.gpkg"))
bdf = pd.concat([gpd.read_file(m) for m in masques], ignore_index=True) if masques else None
col = next((c for c in bdf.columns if c.lower() == "tfv"), None) if bdf is not None else None
if bdf is None:
    print(f"Pas de fichier bdforet_*.gpkg dans {travail / 'donnees'} : comparaison BD Forêt sautée.")
elif col is None:
    print(f"Pas de colonne TFV dans la BD Forêt (colonnes : {list(bdf.columns)}) : comparaison sautée.")
oso = Path(args.oso) if args.oso else (OSO_DEFAUT if OSO_DEFAUT.exists() else None)
if args.oso and not oso.exists():
    sys.exit(f"Carte OSO introuvable : {oso}")
if oso is None:
    print(f"Pas de carte OSO ({OSO_DEFAUT} absent, --oso non fourni) : comparaison OSO sautée.")
pd.set_option("display.width", 250, "display.max_columns", 30)


def croiser(lignes, colonnes, ha, titre_lignes):
    """Tableau des surfaces en hectares, avec totaux."""
    t = pd.crosstab(lignes, colonnes, rownames=[titre_lignes], colnames=["essence prédite"]) * ha
    t["TOTAL"] = t.sum(axis=1)
    t.loc["TOTAL"] = t.sum(axis=0)
    return t.round(1)


for f in cartes:
    with rasterio.open(f) as ds:
        carte = ds.read(1)
        noms = {int(k): v for k, v in json.loads(ds.tags().get("CLASSES", "{}")).items()}
        # Les cartes issues des étiquettes BD Forêt portent leur propre partage feuillus / résineux.
        groupes = json.loads(ds.tags().get("GROUPES", "{}"))
        feuillues = ({int(k) for k, v in groupes.items() if v == "feuillus"} if groupes
                     else ESSENCES_FEUILLUES)
        ha = abs(ds.transform.a * ds.transform.e) / 1e4
        grille = dict(crs=ds.crs, transform=ds.transform, width=ds.width, height=ds.height)
        forme = ds.shape
    ok = carte != 255
    essence = pd.Series(carte[ok]).map(lambda k: noms.get(int(k), str(k)))
    print(f"\n=== {f.name} : {ok.sum() * ha:.1f} ha classés ===")

    # 1. BD Forêt -----------------------------------------------------------
    if col is not None:
        b = bdf.to_crs(grille["crs"])
        code = {t: i + 1 for i, t in enumerate(sorted(b[col].astype(str).unique()))}
        tfv = rasterize([(g, code[str(t)]) for g, t in zip(b.geometry, b[col])],
                        out_shape=forme, transform=grille["transform"], fill=0, dtype="uint16")
        lig = pd.Series(tfv[ok]).map({v: k for k, v in code.items()}).fillna("hors BD Forêt")
        t = croiser(lig, essence, ha, "BD Forêt (TFV)")
        print("\nSurface en hectares, type BD Forêt en ligne, essence prédite en colonne :")
        print(t.to_string())
        t.to_csv(f.with_name(f.stem + "_vs_bdforet.csv"))

    # 2. OSO ----------------------------------------------------------------
    if oso is not None:
        with rasterio.open(oso) as src:
            if src.crs is None:
                sys.exit(f"{oso} n'a pas de système de coordonnées.")
            sens = f"{src.crs.to_string()}, pixel {abs(src.transform.a):g} m"
            # Plus proche voisin, sans approximation de la reprojection (tolerance=0).
            # Seule la partie du fichier qui couvre la carte est lue.
            classes_oso = np.zeros(forme, dtype=src.dtypes[0])
            reproject(rasterio.band(src, 1), classes_oso, dst_transform=grille["transform"],
                      dst_crs=grille["crs"], resampling=Resampling.nearest, tolerance=0)
            nodata = src.nodata
        v = pd.Series(classes_oso[ok].astype(int))
        inconnus = sorted(set(v.unique()) - set(OSO_CLASSES) - {0 if nodata is None else int(nodata), 0})
        if inconnus:
            print(f"\nATTENTION : codes OSO hors nomenclature à 23 classes : {inconnus}. "
                  "Ce fichier suit peut-être l'ancienne nomenclature à 17 classes.")
        lig = v.map(lambda k: OSO_CLASSES.get(k, "sans donnée" if k in (0, nodata) else f"code {k}"))
        t = croiser(lig, essence, ha, "OSO")
        print(f"\nSurface en hectares, classe OSO en ligne ({oso.name} : {sens}), essence prédite en colonne :")
        print(t.to_string())
        t.to_csv(f.with_name(f.stem + "_vs_oso.csv"))

        feuillu_pred = pd.Series(carte[ok]).isin(feuillues).to_numpy()
        f_oso, c_oso = (v == OSO_FEUILLUS).to_numpy(), (v == OSO_CONIFERES).to_numpy()
        foret = f_oso | c_oso
        n = len(v)
        bilan = pd.DataFrame({
            "surface_ha": [
                (f_oso & feuillu_pred).sum(), (f_oso & ~feuillu_pred).sum(),
                (c_oso & ~feuillu_pred).sum(), (c_oso & feuillu_pred).sum(), (~foret).sum()],
        }, index=["OSO feuillus, carte feuillus", "OSO feuillus, carte résineux",
                  "OSO conifères, carte résineux", "OSO conifères, carte feuillus",
                  "OSO hors forêt, carte classée"]) * ha
        bilan["part"] = (bilan["surface_ha"] / (n * ha)).map("{:.0%}".format)
        bilan["surface_ha"] = bilan["surface_ha"].round(1)
        print("\nAccord feuillus / résineux entre OSO et la carte :")
        print(bilan.to_string())
        if foret.any():
            accord = ((f_oso & feuillu_pred) | (c_oso & ~feuillu_pred)).sum() / foret.sum()
            print(f"Accord sur les pixels que OSO classe en forêt : {accord:.0%}")
        bilan.to_csv(f.with_name(f.stem + "_accord_oso.csv"))

    # 3. Confiance ----------------------------------------------------------
    fc = f.with_name(f.name.replace("essences_", "confiance_"))
    if fc.exists():
        d = pd.DataFrame({"essence": essence, "confiance": rasterio.open(fc).read(1)[ok]})
        r = d.groupby("essence")["confiance"].agg(
            surface_ha=lambda s: round(len(s) * ha, 1),
            confiance_moyenne=lambda s: round(s.mean(), 0),
            part_peu_sure=lambda s: f"{(s < SEUIL).mean():.0%}").sort_values("surface_ha", ascending=False)
        print(f"\nConfiance par essence prédite (peu sûr = confiance < {SEUIL}) :")
        print(r.to_string())
        r.to_csv(f.with_name(f.stem + "_confiance.csv"))
