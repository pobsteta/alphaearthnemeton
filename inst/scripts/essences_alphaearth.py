#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
essences_alphaearth.py
======================
Carte des essences forestières à 10 m : étiquettes PureForest (IGN) +
embeddings annuels AlphaEarth Foundations (Google), classifieur léger.

Sous-commandes :

  controler  Vérifie les colonnes des fichiers et ouvre une tuile réelle.
  extraire   Croise les placettes PureForest (50 m x 50 m, une essence) avec
             les tuiles AlphaEarth et écrit un tableau placette x 64 valeurs.
  entrainer  Entraîne une forêt aléatoire (ou un petit réseau). Validation sur le
             découpage train/val/test de PureForest, ou croisée par blocs
             spatiaux pour les étiquettes BD Forêt. Écrit le rapport.
  bdforet    Télécharge la BD Forêt V2 (IGN) sur une zone, pour le masque forêt,
             ou sur une région (grand tampon), pour en tirer des étiquettes.
  etiquettes Tire des points d'apprentissage dans les polygones mono-essence
             de la BD Forêt régionale, filtrés par OSO, hors zone à cartographier.
  produits   Met les cartes en Lambert-93, les lisse, les vectorise et les résume par parcelle.
  predire    Applique le modèle sur une zone (fichier vecteur) et écrit un
             GeoTIFF des essences et un GeoTIFF de confiance, limités à la
             forêt si un masque est fourni.

Dépendances : numpy pandas pyarrow geopandas shapely pyproj rasterio
              scikit-learn joblib (installées par essences_alphaearth.sh).

Points à connaître :
  * Les fichiers AlphaEarth sont des entiers signés 8 bits, nodata = -128,
    à déquantifier par ((v / 127.5) ** 2) * signe(v).
  * Ces fichiers sont rangés « de bas en haut » (résolution Y positive).
    Le script ne suppose aucune orientation : il passe toujours par la
    transformation affine inverse du fichier, et retourne les sorties
    pour les écrire nord en haut.
  * Attribution obligatoire (CC-BY 4.0) : "The AlphaEarth Foundations
    Satellite Embedding dataset is produced by Google and Google DeepMind."
  * PureForest et BD Forêt V2 : IGN, Licence Ouverte 2.0.
"""

import argparse
import datetime
import hashlib
import json
import math
import os
import re
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

# Réglages GDAL pour la lecture distante de COG publics (posés avant l'import
# de rasterio ; ils sont sans effet sur des fichiers locaux).
for _cle, _val in {
    "AWS_NO_SIGN_REQUEST": "YES",
    "AWS_REGION": "us-west-2",
    "AWS_VIRTUAL_HOSTING": "FALSE",      # nom de bucket avec des points
    "GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR",
    "GDAL_HTTP_MULTIRANGE": "YES",
    "GDAL_HTTP_MERGE_CONSECUTIVE_RANGES": "YES",
    "GDAL_HTTP_MAX_RETRY": "5",
    "GDAL_HTTP_RETRY_DELAY": "2",
    "VSI_CACHE": "TRUE",
    "GDAL_CACHEMAX": "1024",
}.items():
    os.environ.setdefault(_cle, _val)

import numpy as np
import pandas as pd

BANDES = [f"A{i:02d}" for i in range(64)]
NODATA = -128
BASE_DEFAUT = "/vsis3/us-west-2.opendata.source.coop/tge-labs/aef/v1/annual"
FIN_CHEMIN = re.compile(r"(\d{4}/\d{1,2}[NS]/[^/]+\.tiff?)$", re.I)
# Colonnes facultatives des étiquettes, recopiées telles quelles dans le tableau d'embeddings.
COLONNES_SUIVIES = ("groupe", "bloc", "id_polygone")
ATTRIBUTION = ("The AlphaEarth Foundations Satellite Embedding dataset is "
               "produced by Google and Google DeepMind.")


def info(*a):
    print(*a, file=sys.stderr, flush=True)


# --------------------------------------------------------------------------
# Outils communs
# --------------------------------------------------------------------------

def dequantifier(v):
    """int8 brut (-127..127) -> float32 (-1..1), formule de la documentation."""
    x = v.astype(np.float32) / 127.5
    return np.sign(x) * x * x


def chemin_gdal(chemin):
    """Traduit s3://, gs://, https:// en préfixes GDAL ; laisse le reste tel quel."""
    c = str(chemin)
    if c.startswith("/vsi"):
        return c
    if c.startswith("s3://"):
        return "/vsis3/" + c[5:]
    if c.startswith("gs://"):
        return "/vsigs/" + c[5:]
    if c.startswith(("http://", "https://")):
        return "/vsicurl/" + c
    return c


def lire_index(chemin_index, base, colonne_chemin=None):
    """Lit l'index AlphaEarth (aef_index.parquet ou .csv), une ligne par tuile.

    Renvoie : annee, crs, zone, utm_*, wgs84_*, nom, fichier (chemin GDAL).
    Le chemin de chaque tuile est reconstruit sous `base` à partir de la fin
    « année/zone/nom.tiff », pour que l'index de Google comme celui du miroir
    Source Cooperative fonctionnent avec n'importe quel hébergement.
    """
    chemin_index = str(chemin_index)
    if chemin_index.lower().endswith(".csv"):
        df = pd.read_csv(chemin_index)
        df = df.drop(columns=[c for c in ("WKT", "geometry") if c in df.columns])
    else:
        import pyarrow as pa
        import pyarrow.parquet as pq
        t = pq.read_table(chemin_index)
        garder = [f.name for f in t.schema
                  if not (pa.types.is_binary(f.type) or pa.types.is_large_binary(f.type))]
        df = t.select(garder).to_pandas()

    requis = ["year", "crs", "utm_west", "utm_south", "utm_east", "utm_north",
              "wgs84_west", "wgs84_south", "wgs84_east", "wgs84_north"]
    manquants = [c for c in requis if c not in df.columns]
    if manquants:
        sys.exit(f"Index AlphaEarth : colonnes absentes {manquants}. "
                 f"Colonnes trouvées : {list(df.columns)}")

    if colonne_chemin is None:
        motif = re.compile(r"\.tiff?$", re.I)
        for c in df.columns:
            if df[c].dtype == object or pd.api.types.is_string_dtype(df[c]):
                ech = df[c].dropna().astype(str).head(50)
                if len(ech) and ech.map(lambda s: bool(motif.search(s))).all():
                    colonne_chemin = c
                    break
    base = chemin_gdal(base).rstrip("/")

    def reloger(p):
        m = FIN_CHEMIN.search(str(p))
        return f"{base}/{m.group(1)}" if m else chemin_gdal(p)

    out = pd.DataFrame({"annee": df["year"].astype(int), "crs": df["crs"].astype(str)})
    if colonne_chemin is not None and colonne_chemin in df.columns:
        out["fichier"] = df[colonne_chemin].map(reloger)
        out["nom"] = out["fichier"].map(lambda p: Path(p).stem)
    else:
        # Index sans chemin de fichier : il sera retrouvé par les bornes UTM
        # à l'aide du manifeste (voir resoudre_fichiers).
        out["fichier"] = None
        out["nom"] = None
    for c in requis[2:]:
        out[c] = df[c].astype(float)
    if "utm_zone" in df.columns:
        out["zone_txt"] = df["utm_zone"].astype(str).str.upper().str.strip()
    else:
        code = out["crs"].str.extract(r"(\d{5})$")[0]
        out["zone_txt"] = code.str[3:].astype(int).astype(str) + np.where(code.str[2] == "6", "N", "S")
    out["zone"] = out["zone_txt"].str.extract(r"(\d+)")[0].astype(int)
    return out.reset_index(drop=True)


def resoudre_fichiers(index, ids, base, manifeste, cache):
    """Renseigne `fichier` et `nom` pour les lignes `ids` de l'index qui n'en ont pas.

    L'index documenté ne donne que les bornes des tuiles. On lit donc, pour
    chaque dossier année/zone utile, l'en-tête des fichiers listés dans le
    manifeste jusqu'à retrouver les tuiles cherchées par leur coin sud-ouest.
    Les bornes lues sont gardées dans <cache>/bornes_tuiles.json.
    """
    import rasterio
    ids = [i for i in ids if not isinstance(index.at[i, "fichier"], str)]
    if not ids:
        return index
    if not manifeste or not Path(manifeste).exists():
        sys.exit("L'index AlphaEarth ne contient pas le chemin des fichiers : "
                 "fournissez --manifeste manifest.txt (ou --colonne-chemin).")
    base = chemin_gdal(base).rstrip("/")
    besoin = {}
    for i in ids:
        besoin.setdefault((int(index.at[i, "annee"]), index.at[i, "zone_txt"]), []).append(i)
    listes = {k: [] for k in besoin}
    with open(manifeste, encoding="utf-8", errors="replace") as f:
        for ligne in f:
            m = FIN_CHEMIN.search(ligne.strip())
            if m:
                an, zo = m.group(1).split("/")[:2]
                if (int(an), zo.upper()) in listes:
                    listes[(int(an), zo.upper())].append(m.group(1))
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    fj = cache / "bornes_tuiles.json"
    bornes = json.loads(fj.read_text()) if fj.exists() else {}

    def entete(rel):
        with rasterio.open(f"{base}/{rel}") as ds:
            t = ds.transform
            xs = [t.c, t.c + t.a * ds.width]
            ys = [t.f, t.f + t.e * ds.height]
            return rel, [min(xs), min(ys), max(xs), max(ys)]

    for cle, lignes in besoin.items():
        reste = set(lignes)
        rels = listes[cle]
        info(f"  Recherche de {len(reste)} tuile(s) {cle[0]}/{cle[1]} parmi {len(rels)} fichiers...")

        def apparier(rel):
            w, s_, _, _ = bornes[rel]
            for i in list(reste):
                if abs(index.at[i, "utm_west"] - w) < 5 and abs(index.at[i, "utm_south"] - s_) < 5:
                    index.at[i, "fichier"] = f"{base}/{rel}"
                    index.at[i, "nom"] = Path(rel).stem
                    reste.discard(i)

        for rel in [r for r in rels if r in bornes]:
            apparier(rel)
        a_lire = [r for r in rels if r not in bornes]
        for d in range(0, len(a_lire), 32):
            if not reste:
                break
            with ThreadPoolExecutor(max_workers=16) as ex:
                for fut in [ex.submit(entete, r) for r in a_lire[d:d + 32]]:
                    try:
                        rel, b_ = fut.result()
                        bornes[rel] = b_
                        apparier(rel)
                    except Exception as e:
                        info(f"    en-tête illisible : {e}")
            fj.write_text(json.dumps(bornes))
        if reste:
            info(f"  {len(reste)} tuile(s) {cle[0]}/{cle[1]} introuvable(s) dans le manifeste.")
    return index


def affecter_tuiles(lon, lat, annee, index, demi=25.0):
    """Pour chaque point (lon, lat, année) renvoie le numéro de ligne de l'index
    de la tuile qui contient entièrement le carré de côté 2*demi, ou -1.
    Les tuiles de la zone UTM « naturelle » du point passent en premier,
    car les zones voisines se recouvrent et y sont souvent vides.
    """
    from pyproj import Transformer
    lon, lat, annee = map(np.asarray, (lon, lat, annee))
    res = np.full(len(lon), -1, dtype=np.int64)
    zone_nat = (np.floor((lon + 180.0) / 6.0) + 1).astype(int)
    transfos = {}
    for an in np.unique(annee):
        sel_an = annee == an
        idx = index[index["annee"] == an]
        if idx.empty:
            continue
        idx = idx[(idx["wgs84_east"] >= lon[sel_an].min()) &
                  (idx["wgs84_west"] <= lon[sel_an].max()) &
                  (idx["wgs84_north"] >= lat[sel_an].min()) &
                  (idx["wgs84_south"] <= lat[sel_an].max())]
        for meme_zone in (True, False):
            for i, t in idx.iterrows():
                m = sel_an & (res < 0)
                m &= (zone_nat == t["zone"]) if meme_zone else True
                m &= ((lon >= t["wgs84_west"]) & (lon <= t["wgs84_east"]) &
                      (lat >= t["wgs84_south"]) & (lat <= t["wgs84_north"]))
                if not m.any():
                    continue
                tr = transfos.get(t["crs"])
                if tr is None:
                    tr = transfos[t["crs"]] = Transformer.from_crs(
                        "EPSG:4326", t["crs"], always_xy=True)
                x, y = tr.transform(lon[m], lat[m])
                dedans = ((x - demi >= t["utm_west"]) & (x + demi <= t["utm_east"]) &
                          (y - demi >= t["utm_south"]) & (y + demi <= t["utm_north"]))
                pos = np.flatnonzero(m)[dedans]
                res[pos] = i
    return res


def pixels_dans(geom, tr, inv, largeur, hauteur):
    """Indices (lignes, colonnes) des pixels dont le centre tombe dans `geom`.
    Fonctionne quelle que soit l'orientation du fichier (affine inverse).
    Repli : le pixel qui contient le centroïde.
    """
    import shapely
    minx, miny, maxx, maxy = geom.bounds
    xs = np.array([minx, maxx, minx, maxx])
    ys = np.array([miny, miny, maxy, maxy])
    cs = inv.a * xs + inv.b * ys + inv.c
    rs = inv.d * xs + inv.e * ys + inv.f
    c0, c1 = int(math.floor(cs.min())), int(math.floor(cs.max()))
    r0, r1 = int(math.floor(rs.min())), int(math.floor(rs.max()))
    c0, c1 = max(c0, 0), min(c1, largeur - 1)
    r0, r1 = max(r0, 0), min(r1, hauteur - 1)
    if c0 <= c1 and r0 <= r1 and geom.geom_type != "Point":
        cc, rr = np.meshgrid(np.arange(c0, c1 + 1), np.arange(r0, r1 + 1))
        cc, rr = cc.ravel(), rr.ravel()
        px = tr.a * (cc + 0.5) + tr.b * (rr + 0.5) + tr.c
        py = tr.d * (cc + 0.5) + tr.e * (rr + 0.5) + tr.f
        ok = shapely.contains_xy(geom, px, py)
        if ok.any():
            return rr[ok], cc[ok]
    p = geom.centroid
    c = int(math.floor(inv.a * p.x + inv.b * p.y + inv.c))
    r = int(math.floor(inv.d * p.x + inv.e * p.y + inv.f))
    if 0 <= c < largeur and 0 <= r < hauteur:
        return np.array([r]), np.array([c])
    return np.array([], dtype=int), np.array([], dtype=int)


# --------------------------------------------------------------------------
# Étape 1 : extraire
# --------------------------------------------------------------------------

def lire_placettes(args):
    import geopandas as gpd
    gdf = gpd.read_file(args.placettes)
    info(f"Placettes : {len(gdf)} entités, CRS {gdf.crs}, colonnes {list(gdf.columns)}")
    if gdf.crs is None:
        info("  CRS absent : Lambert-93 (EPSG:2154) supposé.")
        gdf = gdf.set_crs("EPSG:2154")
    if "patch_id" not in gdf.columns:
        sys.exit("Le fichier des placettes n'a pas de colonne patch_id.")
    if gdf.geom_type.isin(["Point", "MultiPoint"]).all():
        if getattr(args, "points", False):
            info("  Géométries ponctuelles : un pixel AlphaEarth par point.")
        else:
            info("  Géométries ponctuelles : carré de 50 m reconstruit autour de chaque point.")
            gdf["geometry"] = gdf.geometry.centroid.buffer(25.0, cap_style="square")
    attendues = ["split", "class_index", "class_name"]
    if any(c not in gdf.columns for c in attendues):
        if not args.csv:
            sys.exit(f"Colonnes {attendues} absentes : fournissez --csv PureForest-patches.csv")
        meta = pd.read_csv(args.csv, dtype={"patch_id": str})
        ajout = [c for c in meta.columns if c not in gdf.columns]
        gdf = gdf.merge(meta[["patch_id"] + ajout], on="patch_id", how="inner")
        info(f"  Jointure avec le CSV : {len(gdf)} placettes.")
    gdf["split"] = gdf["split"].astype(str).str.lower()
    gdf["class_index"] = gdf["class_index"].astype(int)

    col_an = args.colonne_annee
    if col_an is None:
        cand = [c for c in gdf.columns if re.search(r"year|ann[eé]e", c, re.I)]
        col_an = cand[0] if cand else None
        if len(cand) > 1:
            info(f"  Plusieurs colonnes d'année {cand} : « {col_an} » retenue (--colonne-annee pour changer).")
    if col_an and col_an in gdf.columns:
        an = pd.to_numeric(gdf[col_an].astype(str).str.extract(r"((?:19|20)\d{2})")[0],
                           errors="coerce")
        info(f"  Année lue dans la colonne « {col_an} » "
             f"({int(an.notna().sum())} valeurs), défaut {args.annee} ailleurs.")
        gdf["annee_aef"] = an.fillna(args.annee).astype(int)
    else:
        info(f"  Pas de colonne d'année : embedding {args.annee} pour toutes les placettes.")
        gdf["annee_aef"] = int(args.annee)

    if args.max_par_classe and args.max_par_classe > 0:
        melange = gdf.sample(frac=1.0, random_state=args.graine)
        rang = melange.groupby(["split", "class_index"]).cumcount()
        gdf = melange[rang < args.max_par_classe]
        info(f"  Sous-échantillon : {len(gdf)} placettes "
             f"(au plus {args.max_par_classe} par classe et par lot).")
    return gdf.reset_index(drop=True)


def extraire_tuile(tuile, sous, marge, par_pixel, cellule=256, fils=1):
    """Lit les embeddings des placettes `sous` (GeoDataFrame) dans une tuile.

    Les placettes sont regroupées par cellules de `cellule` pixels ; chaque cellule
    donne une seule lecture de fenêtre. `fils` lectures tournent en parallèle,
    chacune avec sa propre ouverture du fichier.
    """
    import threading
    import rasterio
    from rasterio.windows import Window
    lignes = []
    local, ouverts = threading.local(), []

    def lire(fenetre):
        d = getattr(local, "ds", None)
        if d is None:
            d = local.ds = rasterio.open(tuile["fichier"])
            ouverts.append(d)
        return d.read(window=fenetre)

    with rasterio.open(tuile["fichier"]) as ds:
        if ds.count != 64:
            raise RuntimeError(f"{tuile['fichier']} : {ds.count} bandes au lieu de 64")
        tr, inv = ds.transform, ~ds.transform
        nodata = NODATA if ds.nodata is None else ds.nodata
        geoms = sous.geometry.to_crs(ds.crs)
        plans = []
        for k, g in enumerate(geoms):
            g2 = g.buffer(-marge) if marge > 0 else g
            if g2.is_empty:
                g2 = g.centroid
            rr, cc = pixels_dans(g2, tr, inv, ds.width, ds.height)
            if len(rr):
                plans.append((k, rr, cc))
        groupes = {}
        for k, rr, cc in plans:
            groupes.setdefault((int(cc.min()) // cellule, int(rr.min()) // cellule),
                               []).append((k, rr, cc))
    taches = []
    for membres in groupes.values():
        c0 = min(int(cc.min()) for _, _, cc in membres)
        c1 = max(int(cc.max()) for _, _, cc in membres)
        r0 = min(int(rr.min()) for _, rr, _ in membres)
        r1 = max(int(rr.max()) for _, rr, _ in membres)
        taches.append((membres, c0, r0, Window(c0, r0, c1 - c0 + 1, r1 - r0 + 1)))
    fils = max(1, int(fils))
    try:
        with ThreadPoolExecutor(max_workers=fils) as ex:
            # Par lots, pour ne garder en mémoire que quelques fenêtres à la fois.
            for d in range(0, len(taches), 2 * fils):
                lot = taches[d:d + 2 * fils]
                for (membres, c0, r0, _), bloc in zip(lot, ex.map(lire, [t[3] for t in lot])):
                    lignes += lignes_du_bloc(bloc, membres, c0, r0, sous, tuile, nodata, par_pixel)
    finally:
        for d in ouverts:
            d.close()
    return pd.DataFrame(lignes)


def lignes_du_bloc(bloc, membres, c0, r0, sous, tuile, nodata, par_pixel):
    """Transforme une fenêtre lue en lignes du tableau d'embeddings."""
    lignes = []
    for k, rr, cc in membres:
        brut = bloc[:, rr - r0, cc - c0].T            # (n_pixels, 64)
        brut = brut[(brut != nodata).all(axis=1)]
        if not len(brut):
            continue
        val = dequantifier(brut)
        rec = sous.iloc[k]
        tete = {c: rec[c] for c in COLONNES_SUIVIES if c in sous.columns}
        tete |= {"patch_id": rec["patch_id"], "split": rec["split"],
                "class_index": int(rec["class_index"]),
                "class_name": rec.get("class_name", ""),
                "annee_aef": int(tuile["annee"]), "n_pixels": len(val)}
        if par_pixel:
            for v in val:
                lignes.append({**tete, **dict(zip(BANDES, v.tolist()))})
        else:
            m = val.mean(axis=0)
            n = float(np.linalg.norm(m))
            if n > 0:
                m = m / n                              # retour sur la sphère unité
            lignes.append({**tete, **dict(zip(BANDES, m.tolist()))})
    return lignes


def cmd_extraire(args):
    gdf = lire_placettes(args)
    index = lire_index(args.index, args.base, args.colonne_chemin)
    annees_dispo = np.sort(index["annee"].unique())
    info(f"Index AlphaEarth : {len(index)} tuiles, années {annees_dispo.tolist()}")
    if index["fichier"].isna().all():
        info("  L'index n'a pas de colonne de chemin : recherche par le manifeste.")
    an = gdf["annee_aef"].to_numpy()
    proche = annees_dispo[np.abs(annees_dispo[None, :] - an[:, None]).argmin(axis=1)]
    if (proche != an).any():
        info(f"  {int((proche != an).sum())} placettes ramenées à l'année disponible la plus proche.")
    gdf["annee_aef"] = proche

    cent = gdf.geometry.centroid.to_crs("EPSG:4326")
    gdf["_tuile"] = affecter_tuiles(cent.x.to_numpy(), cent.y.to_numpy(),
                                    gdf["annee_aef"].to_numpy(), index)
    utiles = sorted(int(i) for i in gdf["_tuile"].unique() if i >= 0)
    index = resoudre_fichiers(index, utiles, args.base, args.manifeste, args.cache)
    connues = {i for i in utiles if isinstance(index.at[i, "fichier"], str)}
    gdf.loc[~gdf["_tuile"].isin(connues), "_tuile"] = -1
    sans = int((gdf["_tuile"] < 0).sum())
    if sans:
        info(f"  {sans} placettes sans tuile AlphaEarth (ignorées).")
    gdf = gdf[gdf["_tuile"] >= 0]
    if gdf.empty:
        sys.exit("Aucune placette ne recoupe l'index AlphaEarth.")

    cache = Path(args.cache)
    cache.mkdir(parents=True, exist_ok=True)
    taches = [(index.loc[i], d) for i, d in gdf.groupby("_tuile")]
    info(f"Lecture de {len(gdf)} placettes dans {len(taches)} tuiles "
         f"({args.jobs} lectures en parallèle)...")

    def travail(tuile, sous):
        # La clé de cache dépend des placettes demandées et des réglages :
        # changer l'échantillon ou la marge ne réutilise pas un ancien résultat.
        cle = hashlib.md5(("|".join(sorted(sous["patch_id"].astype(str))) +
                           f"|{args.marge}|{args.pixels}").encode()).hexdigest()[:10]
        f = cache / f"emb_{tuile['annee']}_{tuile['nom']}_{cle}.parquet"
        if f.exists():
            return f, len(sous), "cache"
        df = extraire_tuile(tuile, sous, args.marge, args.pixels, fils=args.jobs)
        df.to_parquet(f, index=False)
        return f, len(sous), f"{df['patch_id'].nunique() if len(df) else 0} lues"

    fichiers, echecs = [], 0
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        futs = {ex.submit(travail, t, d): t for t, d in taches}
        for n, fut in enumerate(as_completed(futs), 1):
            t = futs[fut]
            try:
                f, nb, etat = fut.result()
                fichiers.append(f)
                info(f"  [{n}/{len(taches)}] {t['annee']} {t['nom']} : {nb} placettes, {etat}")
            except Exception as e:                              # tuile illisible : on continue
                echecs += 1
                info(f"  [{n}/{len(taches)}] {t['annee']} {t['nom']} : ÉCHEC {e}")
    morceaux = [pd.read_parquet(f) for f in fichiers]
    morceaux = [m for m in morceaux if len(m)]
    if not morceaux:
        sys.exit("Aucun embedding lu : vérifiez --base et l'accès réseau.")
    tout = pd.concat(morceaux, ignore_index=True)
    tout = tout[tout["patch_id"].isin(set(gdf["patch_id"]))]
    tout.to_parquet(args.sortie, index=False)
    info(f"Écrit : {args.sortie} ({len(tout)} lignes, "
         f"{tout['patch_id'].nunique()} placettes sur {len(gdf)} ; {echecs} tuiles en échec)")
    info(tout.groupby(["split", "class_name"]).size().unstack(0, fill_value=0).to_string())
    if echecs:
        info("Relancez la même commande : les tuiles déjà lues sont reprises du cache.")


def cmd_controler(args):
    """Contrôle rapide avant le gros traitement : colonnes, index, une tuile réelle."""
    import rasterio
    from rasterio.windows import Window
    args.max_par_classe = 0
    gdf = lire_placettes(args)
    info(gdf.groupby(["split", "class_name"]).size().unstack(0, fill_value=0).to_string())
    index = lire_index(args.index, args.base, args.colonne_chemin)
    info(f"Index AlphaEarth : {len(index)} tuiles, années {[int(a) for a in sorted(index['annee'].unique())]}")
    if index["fichier"].isna().all():
        info("  L'index n'a pas de colonne de chemin : recherche par le manifeste.")
    else:
        info(f"  exemple de chemin : {index['fichier'].iloc[0]}")
    ech = gdf.sample(min(len(gdf), 500), random_state=args.graine)
    dispo = np.sort(index["annee"].unique())
    an = dispo[np.abs(dispo[None, :] - ech["annee_aef"].to_numpy()[:, None]).argmin(axis=1)]
    cent = ech.geometry.centroid.to_crs("EPSG:4326")
    tu = affecter_tuiles(cent.x.to_numpy(), cent.y.to_numpy(), an, index)
    info(f"  {int((tu >= 0).sum())} placettes sur {len(ech)} tirées au hasard trouvent une tuile.")
    if not (tu >= 0).any():
        sys.exit("Aucune tuile trouvée : vérifiez l'index et le CRS des placettes.")
    i0 = int(tu[tu >= 0][0])
    index = resoudre_fichiers(index, [i0], args.base, args.manifeste, args.cache)
    t = index.loc[i0]
    if not isinstance(t["fichier"], str):
        sys.exit("Fichier de la tuile introuvable dans le manifeste.")
    with rasterio.open(t["fichier"]) as ds:
        sens = "bas vers haut" if ds.transform.e > 0 else "haut vers bas"
        info(f"Tuile ouverte : {t['fichier']}")
        info(f"  {ds.width} x {ds.height} px, {ds.count} bandes, type {ds.dtypes[0]}, "
             f"nodata {ds.nodata}, CRS {ds.crs}, blocs {ds.block_shapes[0]}, rangement {sens}")
        v = ds.read(window=Window(ds.width // 2, ds.height // 2, 8, 8))
        info(f"  fenêtre 8 x 8 au centre : min {int(v.min())}, max {int(v.max())}")
        if ds.count != 64 or ds.dtypes[0] != "int8":
            sys.exit("Format inattendu : 64 bandes int8 attendues.")
    info("Contrôle réussi.")


# --------------------------------------------------------------------------
# Étape 2 : entrainer
# --------------------------------------------------------------------------

def bilan_validation(titre, yt, yp, noms):
    """Lignes de rapport et matrice de confusion pour un jeu de prédictions."""
    from sklearn.metrics import (accuracy_score, balanced_accuracy_score,
                                 classification_report, confusion_matrix, f1_score)
    etiq = sorted(set(yt) | set(yp))
    lignes = [
        f"=== {titre} : {len(yt)} lignes ===",
        f"Précision globale   : {accuracy_score(yt, yp):.3f}",
        f"Précision équilibrée : {balanced_accuracy_score(yt, yp):.3f}",
        f"F1 macro            : {f1_score(yt, yp, average='macro', zero_division=0):.3f}",
        f"F1 pondéré          : {f1_score(yt, yp, average='weighted', zero_division=0):.3f}",
        "",
        classification_report(yt, yp, labels=etiq, zero_division=0,
                              target_names=[noms.get(i, str(i)) for i in etiq]),
    ]
    cm = pd.DataFrame(confusion_matrix(yt, yp, labels=etiq),
                      index=[f"vrai_{noms.get(i, i)}" for i in etiq],
                      columns=[f"predit_{noms.get(i, i)}" for i in etiq])
    return lignes, cm


def bonnes_reponses_brouillees(modele, X, y, classes, repetitions, rng, lot=8):
    """Importance par permutation, sur des données que le modèle n'a pas apprises.

    Pour chaque dimension, ses valeurs sont mélangées entre les lignes puis le modèle
    reprédit. Renvoie le nombre de bonnes réponses par classe sans mélange (vecteur)
    et avec mélange de chaque dimension (tableau dimensions x classes, moyenne des répétitions).
    """
    base = modele.predict(X)
    sans = np.array([((y == c) & (base == c)).sum() for c in classes], dtype=float)
    avec = np.zeros((X.shape[1], len(classes)))
    for d in range(0, X.shape[1], lot):
        cols = list(range(d, min(d + lot, X.shape[1])))
        copies = []
        for j in cols:
            for _ in range(repetitions):
                Xp = X.copy()
                Xp[:, j] = X[rng.permutation(len(X)), j]
                copies.append(Xp)
        yp = modele.predict(np.vstack(copies)).reshape(len(cols), repetitions, len(X))
        for a, j in enumerate(cols):
            for k, c in enumerate(classes):
                avec[j, k] = ((yp[a] == c) & (y == c)).sum(axis=1).mean()
    return sans, avec


def ecarts_standardises(X, y, classes):
    """Pour chaque dimension et chaque classe : moyenne de la classe moins moyenne des
    autres lignes, divisée par l'écart-type commun. Le signe donne le sens de l'écart."""
    e = np.zeros((X.shape[1], len(classes)))
    for k, c in enumerate(classes):
        a, b = X[y == c], X[y != c]
        if len(a) < 2 or len(b) < 2:
            continue
        commun = np.sqrt(((len(a) - 1) * a.var(axis=0, ddof=1) + (len(b) - 1) * b.var(axis=0, ddof=1))
                         / (len(a) + len(b) - 2))
        e[:, k] = (a.mean(axis=0) - b.mean(axis=0)) / np.where(commun > 0, commun, np.inf)
    return e


def tableau_importance(sans, avec, effectifs, ecarts, classes, noms, modele):
    """Une ligne par dimension : importance dans le modèle, perte au mélange, écart par essence."""
    perte = (sans[None, :] - avec) / np.maximum(effectifs[None, :], 1)
    nom = [noms.get(int(c), str(c)) for c in classes]
    t = pd.DataFrame({"perte_globale": perte[:, effectifs > 0].mean(axis=1)}, index=BANDES)
    arbres = getattr(modele, "feature_importances_", None)
    if arbres is not None:
        t["foret_aleatoire"] = arbres
    for k, n in enumerate(nom):
        t[f"perte_{n}"] = perte[:, k]
    for k, n in enumerate(nom):
        t[f"ecart_{n}"] = ecarts[:, k]
    t.index.name = "dimension"
    return t.sort_values("foret_aleatoire" if arbres is not None else "perte_globale", ascending=False)


def lignes_importance(t, n_global=10, n_classe=5):
    """Résumé lisible du tableau d'importance pour le rapport."""
    foret = "foret_aleatoire" in t.columns
    lignes = ["=== Dimensions AlphaEarth les plus utiles ===",
              "Mesures, détaillées dans importance_dimensions.csv :"]
    if foret:
        lignes.append("  forêt  : part de l'importance dans le modèle, partagée entre dimensions redondantes ;")
    lignes += ["  mélange : perte de précision équilibrée quand la dimension est mélangée, sur des données",
               "            non apprises ; faible si d'autres dimensions portent la même information ;",
               "  écart  : moyenne de l'essence moins moyenne des autres, en écarts-types (le signe donne le sens).",
               ""]
    if foret:
        lignes.append(f"Les {n_global} premières selon la forêt aléatoire (part, puis perte au mélange) :")
        lignes += [f"  {d}  {r.foret_aleatoire:.3f}  {r.perte_globale:.3f}" for d, r in t.head(n_global).iterrows()]
        cumul = t["foret_aleatoire"].sort_values(ascending=False).cumsum().to_numpy()
        lignes.append(f"{int((cumul < 0.5).sum()) + 1} dimensions portent la moitié de l'importance, "
                      f"{int((cumul < 0.9).sum()) + 1} en portent 90 %.")
    else:
        lignes.append(f"Les {n_global} premières selon la perte au mélange :")
        lignes += [f"  {d}  {v:.3f}" for d, v in t["perte_globale"].head(n_global).items()]
    lignes += [f"Dimensions dont le mélange seul coûte plus de 0,005 : {int((t['perte_globale'] > 0.005).sum())} sur {len(t)}.",
               "", "Dimensions qui distinguent le plus chaque essence (écart en écarts-types) :"]
    essences = [c[6:] for c in t.columns if c.startswith("ecart_")]
    for n in essences:
        e = t[f"ecart_{n}"]
        tete = e.reindex(e.abs().sort_values(ascending=False).index).head(n_classe)
        lignes.append(f"  {n} : " + ", ".join(f"{d} ({v:+.1f})" for d, v in tete.items()))
    lignes += ["", "Dimensions dont le mélange fait le plus chuter le rappel de chaque essence :"]
    for n in essences:
        tete = t[f"perte_{n}"].sort_values(ascending=False).head(n_classe)
        tete = tete[tete >= 0.005]
        lignes.append(f"  {n} : " + (", ".join(f"{d} ({v:.2f})" for d, v in tete.items())
                                      if len(tete) else "aucune dimension ne compte à elle seule"))
    return lignes + [""]


def regrouper_classes(df, fusions, exclues):
    """Fusionne ou retire des classes dans le tableau d'embeddings, sans rien relire.

    fusions : « Pin sylvestre+Pin laricio ou pin noir=Pins ; A+B=Nom »
    exclues : « Autre feuillu, Robinier »
    Les indices de classe sont renumérotés (feuillus d'abord, puis ordre alphabétique).
    """
    presentes = {n.lower(): n for n in df["class_name"].unique()}

    def trouver(nom):
        cle = nom.strip().lower()
        if cle not in presentes:
            sys.exit(f"Classe inconnue : « {nom.strip()} ». Classes du tableau : {sorted(presentes.values())}")
        return presentes[cle]

    faits = []
    if "groupe" not in df.columns:              # tableau PureForest : indices 0 à 4 feuillus
        df["groupe"] = np.where(df["class_index"] <= 4, "feuillus", "coniferes")
    for nom in [x for x in re.split(r"[,;]", exclues or "") if x.strip()]:
        n = trouver(nom)
        faits.append(f"classe retirée : {n} ({int((df['class_name'] == n).sum())} lignes)")
        df = df[df["class_name"] != n]
    for regle in [x for x in (fusions or "").split(";") if x.strip()]:
        if "=" not in regle or "+" not in regle.split("=")[0]:
            sys.exit(f"Fusion mal écrite : « {regle.strip()} ». Forme attendue : Classe A+Classe B=Nouveau nom")
        membres, nouveau = regle.rsplit("=", 1)
        membres = [trouver(m) for m in membres.split("+")]
        nouveau = nouveau.strip()
        sel = df["class_name"].isin(membres)
        if df.loc[sel, "groupe"].nunique() > 1:
            info(f"  Attention : « {nouveau} » réunit feuillus et conifères.")
        df.loc[sel, "groupe"] = df.loc[sel, "groupe"].iloc[0]
        df.loc[sel, "class_name"] = nouveau
        faits.append(f"classes fusionnées : {' + '.join(membres)} -> {nouveau} ({int(sel.sum())} lignes)")
    grp = df.drop_duplicates("class_name").set_index("class_name")["groupe"]
    ordre = sorted(grp.index, key=lambda n: (grp[n] != "feuillus", n))
    df["class_index"] = df["class_name"].map({n: i for i, n in enumerate(ordre)}).astype(int)
    return df.reset_index(drop=True), faits


def cmd_entrainer(args):
    import joblib
    from sklearn.base import clone
    from sklearn.ensemble import RandomForestClassifier
    df = pd.read_parquet(args.embeddings)
    df["class_name"] = df["class_name"].map(nettoyer_nom)
    regroupements = []
    if args.fusions or args.exclure_classes:
        df, regroupements = regrouper_classes(df, args.fusions, args.exclure_classes)
        for ligne in regroupements:
            info("  " + ligne)
    noms = (df.drop_duplicates("class_index").set_index("class_index")["class_name"]
              .sort_index().astype(str).to_dict())
    par_blocs = "bloc" in df.columns and df["bloc"].notna().all()

    if args.modele == "mlp":
        from sklearn.neural_network import MLPClassifier
        from sklearn.pipeline import make_pipeline
        from sklearn.preprocessing import StandardScaler
        modele = make_pipeline(StandardScaler(), MLPClassifier(
            hidden_layer_sizes=(256, 128), alpha=1e-3, early_stopping=True,
            max_iter=300, random_state=args.graine))
    else:
        modele = RandomForestClassifier(
            n_estimators=args.arbres, class_weight="balanced_subsample",
            min_samples_leaf=2, n_jobs=-1, random_state=args.graine)

    sortie = Path(args.sortie)
    sortie.mkdir(parents=True, exist_ok=True)
    rapport = [f"Modèle : {args.modele}", f"Source : {args.embeddings}",
               *[f"Regroupement : {x}" for x in regroupements], ""]
    classes = np.sort(df["class_index"].unique())
    hasard = np.random.default_rng(args.graine)
    imp = None                      # (bonnes réponses sans mélange, avec mélange, effectifs)

    if par_blocs:
        # Étiquettes régionales : validation croisée par blocs spatiaux. Un bloc entier
        # (donc tous les points de ses polygones) est soit appris, soit évalué, jamais
        # les deux. Le modèle final est ensuite entraîné sur toutes les lignes.
        from sklearn.model_selection import StratifiedGroupKFold
        X, y = df[BANDES].to_numpy(np.float32), df["class_index"].to_numpy()
        blocs = df["bloc"].astype(str).to_numpy()
        plis = min(args.plis, len(np.unique(blocs)))
        info(f"Apprentissage : {len(df)} lignes, {len(np.unique(y))} classes, "
             f"{len(np.unique(blocs))} blocs spatiaux, modèle {args.modele}")
        rapport[0] += f" | {len(df)} lignes | validation croisée sur {plis} plis de blocs spatiaux"
        if plis >= 2:
            predit = np.full(len(y), -1, dtype=y.dtype)
            decoupe = StratifiedGroupKFold(n_splits=plis, shuffle=True, random_state=args.graine)
            for k, (app_i, eva_i) in enumerate(decoupe.split(X, y, blocs), 1):
                m_pli = clone(modele).fit(X[app_i], y[app_i])
                predit[eva_i] = m_pli.predict(X[eva_i])
                info(f"  pli {k}/{plis} : {len(app_i)} lignes apprises, {len(eva_i)} évaluées")
                if not args.sans_importance:
                    sans, avec = bonnes_reponses_brouillees(m_pli, X[eva_i], y[eva_i], classes,
                                                            args.repetitions, hasard)
                    eff = np.array([(y[eva_i] == c).sum() for c in classes], dtype=float)
                    imp = (sans, avec, eff) if imp is None else (imp[0] + sans, imp[1] + avec, imp[2] + eff)
            lignes, cm = bilan_validation("Validation croisée par blocs spatiaux", y, predit, noms)
            rapport += lignes
            cm.to_csv(sortie / "confusion_blocs.csv")
            recap = df.groupby("class_name").agg(
                points=("patch_id", "size"), blocs=("bloc", "nunique"),
                **({"polygones": ("id_polygone", "nunique")} if "id_polygone" in df.columns else {}))
            rapport += ["Effectifs par classe :", recap.to_string(), ""]
        else:
            rapport += ["Un seul bloc spatial : pas de validation possible.", ""]
        modele.fit(X, y)
    else:
        app = df[df["split"] == "train"]
        if app.empty:
            sys.exit("Aucune ligne avec split == 'train'.")
        X, y = app[BANDES].to_numpy(np.float32), app["class_index"].to_numpy()
        info(f"Apprentissage : {len(app)} lignes, {len(np.unique(y))} classes, modèle {args.modele}")
        rapport[0] += f" | apprentissage : {len(app)} lignes"
        modele.fit(X, y)
        for lot in ("val", "test"):
            d = df[df["split"] == lot]
            if d.empty:
                continue
            lignes, cm = bilan_validation(f"Lot {lot}", d["class_index"].to_numpy(),
                                          modele.predict(d[BANDES].to_numpy(np.float32)), noms)
            rapport += lignes
            cm.to_csv(sortie / f"confusion_{lot}.csv")
        hors = df[df["split"].isin(["val", "test"])]
        if not args.sans_importance and len(hors):
            Xh, yh = hors[BANDES].to_numpy(np.float32), hors["class_index"].to_numpy()
            sans, avec = bonnes_reponses_brouillees(modele, Xh, yh, classes, args.repetitions, hasard)
            imp = (sans, avec, np.array([(yh == c).sum() for c in classes], dtype=float))

    if imp is not None:
        ecarts = ecarts_standardises(df[BANDES].to_numpy(np.float64), df["class_index"].to_numpy(), classes)
        t_imp = tableau_importance(imp[0], imp[1], imp[2], ecarts, classes, noms, modele)
        t_imp.round(4).to_csv(sortie / "importance_dimensions.csv")
        rapport += lignes_importance(t_imp)

    texte = "\n".join(rapport)
    (sortie / "rapport.txt").write_text(texte, encoding="utf-8")
    paquet = {"modele": modele, "bandes": BANDES, "classes": {int(k): v for k, v in noms.items()}}
    if "groupe" in df.columns:
        paquet["groupes"] = {int(k): str(v) for k, v in
                             df.drop_duplicates("class_index").set_index("class_index")["groupe"].items()}
    joblib.dump(paquet, sortie / "modele_essences.joblib", compress=3)
    (sortie / "classes.json").write_text(
        json.dumps(paquet["classes"], ensure_ascii=False, indent=2), encoding="utf-8")
    print(texte)
    info(f"Écrit : {sortie}/modele_essences.joblib, rapport.txt, confusion_*.csv, classes.json"
         + (", importance_dimensions.csv" if imp is not None else ""))


# --------------------------------------------------------------------------
# Étape 3 : predire
# --------------------------------------------------------------------------

# Une couleur par indice de classe, la même dans les GeoTIFF, les styles QGIS et le rapport.
# Les huit premières forment une palette catégorielle contrôlée (voisines distinctes, y compris
# pour les daltoniens) ; les suivantes ne servent qu'au-delà de huit classes.
PALETTE = [(37, 125, 224), (244, 114, 48), (0, 184, 148), (242, 166, 0),
           (238, 127, 172), (0, 138, 23), (106, 76, 226), (236, 70, 71),
           (14, 61, 126), (138, 74, 22), (0, 105, 90), (138, 122, 0),
           (163, 56, 111), (94, 94, 94), (60, 40, 140), (150, 30, 30)]


# --- Masque forêt : BD Forêt V2 de l'IGN, par le service WFS de la Géoplateforme ---

WFS_DEFAUT = "https://data.geopf.fr/wfs/ows"
COUCHE_BDFORET = "LANDCOVER.FORESTINVENTORY.V2:formation_vegetale"
# Postes de la BD Forêt V2 qui ne sont pas de la forêt : LA4 = lande, LA6 = formation herbacée.
CODES_EXCLUS_DEFAUT = "LA4,LA6"


def wfs_dalle(url, couche, bbox, limite, essais=4, attente=3.0):
    """Une requête GetFeature sur une emprise Lambert-93. Renvoie (objets, tronquée)."""
    import time
    import urllib.error
    import urllib.parse
    import urllib.request
    params = {
        "SERVICE": "WFS", "VERSION": "2.0.0", "REQUEST": "GetFeature",
        "TYPENAMES": couche, "OUTPUTFORMAT": "application/json",
        "SRSNAME": "EPSG:2154", "COUNT": str(limite),
        "BBOX": ",".join(f"{v:.2f}" for v in bbox) + ",EPSG:2154",
    }
    adresse = url + ("&" if "?" in url else "?") + urllib.parse.urlencode(params)
    erreur = None
    for k in range(essais):
        try:
            req = urllib.request.Request(adresse, headers={"User-Agent": "essences_alphaearth/1.0"})
            with urllib.request.urlopen(req, timeout=120) as rep:
                brut = rep.read()
            doc = json.loads(brut)
            if "features" not in doc:
                raise ValueError(f"réponse sans objets : {brut[:300]!r}")
            objets = doc["features"]
            total = doc.get("numberMatched", doc.get("totalFeatures"))
            # Tronquée si le serveur annonce plus d'objets qu'il n'en rend, si la limite
            # demandée est atteinte, ou, faute d'annonce, si le compte tombe pile sur un
            # millier (plafond serveur probable).
            tronquee = ((isinstance(total, int) and total > len(objets)) or len(objets) >= limite
                        or (not isinstance(total, int) and len(objets) > 0 and len(objets) % 1000 == 0))
            return objets, tronquee
        except (urllib.error.URLError, TimeoutError, ValueError, OSError) as e:
            erreur = e
            time.sleep(attente * (k + 1))
    raise RuntimeError(f"WFS injoignable ou réponse invalide après {essais} essais : {erreur}")


def cmd_bdforet(args):
    """Télécharge les polygones BD Forêt V2 qui recoupent la zone et les écrit en GeoPackage."""
    import geopandas as gpd
    from shapely.geometry import box, shape
    zone = gpd.read_file(args.zone)
    if zone.crs is None:
        sys.exit("La zone n'a pas de système de coordonnées.")
    z93 = zone.to_crs("EPSG:2154")
    emprise = z93.union_all() if hasattr(z93, "union_all") else z93.unary_union
    emprise = emprise.buffer(args.tampon) if args.tampon > 0 else emprise
    x0, y0, x1, y1 = emprise.bounds
    pas = args.dalle * 1000.0
    pile = [(x, y, min(x + pas, x1), min(y + pas, y1))
            for x in np.arange(x0, x1, pas) for y in np.arange(y0, y1, pas)]
    pile = [b for b in pile if box(*b).intersects(emprise)]
    info(f"BD Forêt V2 : {len(pile)} dalle(s) de {args.dalle} km au plus à interroger sur {args.url}")
    objets, requetes = {}, 0
    while pile:
        b = pile.pop()
        feats, tronquee = wfs_dalle(args.url, args.couche, b, args.limite)
        requetes += 1
        cote = max(b[2] - b[0], b[3] - b[1])
        if tronquee and cote > 500:
            # Réponse plafonnée par le serveur : on recoupe la dalle en quatre.
            xm, ym = (b[0] + b[2]) / 2, (b[1] + b[3]) / 2
            pile += [(b[0], b[1], xm, ym), (xm, b[1], b[2], ym),
                     (b[0], ym, xm, b[3]), (xm, ym, b[2], b[3])]
            continue
        if tronquee:
            info(f"  dalle {b} encore plafonnée à {len(feats)} objets : résultat peut-être incomplet.")
        for n, f in enumerate(feats):
            cle = f.get("id") or json.dumps(f.get("geometry"), sort_keys=True)[:200] + str(n)
            objets[cle] = f
        info(f"  requête {requetes} : {len(feats)} objets, {len(objets)} au total")
    if not objets:
        sys.exit("La BD Forêt ne renvoie aucun objet sur cette zone : pas de masque écrit.")
    lignes = [{**(f.get("properties") or {}), "id_wfs": k, "geometry": shape(f["geometry"])}
              for k, f in objets.items() if f.get("geometry")]
    gdf = gpd.GeoDataFrame(lignes, geometry="geometry", crs="EPSG:2154")
    gdf = gdf[gdf.intersects(emprise)]
    if gdf.empty:
        sys.exit("Des objets ont été reçus mais aucun ne recoupe la zone : "
                 "vérifiez le système de coordonnées renvoyé par le service.")
    for c in list(gdf.columns):                       # GeoPackage n'accepte ni listes ni dictionnaires
        if c != "geometry" and gdf[c].map(lambda v: isinstance(v, (list, dict))).any():
            gdf[c] = gdf[c].map(lambda v: json.dumps(v, ensure_ascii=False))
    Path(args.sortie).parent.mkdir(parents=True, exist_ok=True)
    gdf.to_file(args.sortie, driver="GPKG", layer="formation_vegetale")
    info(f"Écrit : {args.sortie} ({len(gdf)} polygones, {requetes} requêtes)")
    col = next((c for c in gdf.columns if c.lower() == "tfv_g11"), None)
    if col:
        ha = (gdf.geometry.area / 1e4).groupby(gdf[col]).sum().round(0).sort_values(ascending=False)
        info("Surface par poste (ha, polygones entiers) :\n" + ha.to_string())


# --- Étiquettes régionales : essences « pures » de la BD Forêt V2, filtrées par OSO ---

# Codes des postes mono-essence : FF1-09-09 (hêtre), FF1G01-01 (chênes décidus),
# FF2G61-61 (sapin ou épicéa)... Le premier chiffre donne feuillus (1) ou conifères (2).
# Les suffixes 00, 80 et 90 désignent des mélanges et sont écartés.
CODE_PUR = re.compile(r"^FF([12])[-G](\d\d)-(\d\d)$")
OSO_DEFAUT = Path.home() / ".local/share/nemeton/cache/oso/oso.tif"
OSO_ATTENDU = {"feuillus": 16, "coniferes": 17}       # nomenclature OSO à 23 classes


APOSTROPHES = re.compile("[\x00-\x1f\x7f-\x9f\u2018\u2019\u00b4`]")


def nettoyer_nom(nom):
    """Nom de classe lisible : la BD Forêt écrit certaines apostrophes avec un caractère
    invisible (« d'un autre feuillu » devenait « Dun autre feuillu »)."""
    nom = APOSTROPHES.sub("'", str(nom)).strip()
    nom = re.sub(r"^d'\s*", "", nom, flags=re.I)
    nom = re.sub(r"^(?:un|une)\s+", "", nom, flags=re.I)
    nom = re.sub(r"\s+", " ", nom).strip()
    return nom[:1].upper() + nom[1:]


def classe_bdforet(code, tfv):
    """(nom de classe, groupe) pour un poste mono-essence de la BD Forêt, sinon None."""
    code = str(code).strip().upper()
    m = CODE_PUR.match(code)
    if m and m.group(2) == m.group(3) and m.group(2) not in ("00", "80", "90"):
        groupe = "feuillus" if m.group(1) == "1" else "coniferes"
    elif code == "FP":
        groupe = "feuillus"
    else:
        return None
    nom = "" if tfv is None or (isinstance(tfv, float) and np.isnan(tfv)) else str(tfv).strip()
    nom = APOSTROPHES.sub("'", nom)
    nom = re.sub(r"^For[êe]t\s+ferm[ée]e\s+(?:de\s+|d'\s*|à\s+)?", "", nom, flags=re.I)
    nom = re.sub(r"\bpurs?\b", "", nom, flags=re.I)
    nom = nettoyer_nom(nom)
    return (nom if nom else code), groupe


def cmd_etiquettes(args):
    """Tire des points d'apprentissage dans les polygones mono-essence de la BD Forêt.

    Chaque point reçoit l'essence du polygone. Les polygones qui touchent la zone à
    cartographier sont écartés, pour que la carte reste contrôlable sur cette zone.
    Si une carte OSO est disponible, les points dont le type OSO (feuillus ou
    conifères) contredit la BD Forêt sont retirés : coupes, reboisements, erreurs.
    """
    import geopandas as gpd
    import shapely
    bdf = gpd.read_file(args.bdforet)
    if bdf.crs is None:
        bdf = bdf.set_crs("EPSG:2154")
    bdf = bdf.to_crs("EPSG:2154")
    col = {c.lower(): c for c in bdf.columns}
    if "code_tfv" not in col:
        sys.exit(f"Pas de colonne CODE_TFV dans {args.bdforet}. Colonnes : {list(bdf.columns)}")
    c_code, c_tfv = col["code_tfv"], col.get("tfv")
    exclus = {c.strip().upper() for c in args.codes_exclus.split(",") if c.strip()}
    cl = [None if str(c).strip().upper() in exclus else classe_bdforet(c, t)
          for c, t in zip(bdf[c_code], bdf[c_tfv] if c_tfv else [None] * len(bdf))]
    bdf = bdf[[x is not None for x in cl]].copy()
    bdf["code"] = bdf[c_code].astype(str).str.strip().str.upper()
    bdf["groupe"] = [x[1] for x in cl if x is not None]
    bdf["_nom"] = [x[0] for x in cl if x is not None]
    info(f"BD Forêt régionale : {len(cl)} polygones, dont {len(bdf)} mono-essence.")
    if bdf.empty:
        sys.exit("Aucun polygone mono-essence dans ce fichier.")
    # Un nom par code : le libellé le plus fréquent.
    nom_code = bdf.groupby("code")["_nom"].agg(lambda v: v.value_counts().index[0]).to_dict()
    bdf["class_name"] = bdf["code"].map(nom_code)

    if args.zone and args.exclusion >= 0:
        zone = gpd.read_file(args.zone).to_crs("EPSG:2154")
        emprise = zone.union_all() if hasattr(zone, "union_all") else zone.unary_union
        avant = len(bdf)
        bdf = bdf[~bdf.intersects(emprise.buffer(args.exclusion))]
        info(f"  {avant - len(bdf)} polygones écartés car à moins de {args.exclusion:g} m de la zone à cartographier.")

    rng = np.random.default_rng(args.graine)
    lignes = []
    for n_poly, rec in enumerate(bdf.itertuples()):
        dedans = rec.geometry.buffer(-args.retrait)
        if dedans.is_empty:
            continue
        voulu = int(np.clip(round(dedans.area / 1e4 * args.points_par_ha), 1, args.max_par_polygone))
        x0, y0, x1, y1 = dedans.bounds
        pris = {}
        for _ in range(6):                                   # tirages successifs si le polygone est étroit
            x = np.floor(rng.uniform(x0, x1, 40 * voulu) / 10) * 10 + 5      # centres d'une grille de 10 m
            y = np.floor(rng.uniform(y0, y1, 40 * voulu) / 10) * 10 + 5
            ok = shapely.contains_xy(dedans, x, y)
            for xi, yi in zip(x[ok], y[ok]):
                pris.setdefault((xi, yi), None)
                if len(pris) >= voulu:
                    break
            if len(pris) >= voulu:
                break
        c = rec.geometry.centroid
        bloc = f"{int(c.x // (args.bloc * 1000))}_{int(c.y // (args.bloc * 1000))}"
        for xi, yi in pris:
            lignes.append((rec.code, rec.class_name, rec.groupe, bloc, n_poly, xi, yi))
    if not lignes:
        sys.exit(f"Aucun point : tous les polygones disparaissent avec un retrait de {args.retrait:g} m.")
    pts = pd.DataFrame(lignes, columns=["code_tfv", "class_name", "groupe", "bloc", "id_polygone", "x", "y"])
    suivi = pts.groupby("class_name").agg(groupe=("groupe", "first"), polygones=("id_polygone", "nunique"),
                                          points_tires=("x", "size"))

    # Filtre OSO : feuillus attendus en classe 16, conifères en classe 17.
    oso = Path(args.oso) if args.oso else (OSO_DEFAUT if OSO_DEFAUT.exists() else None)
    if args.oso and not oso.exists():
        sys.exit(f"Carte OSO introuvable : {oso}")
    if oso is None:
        info(f"  Pas de carte OSO ({OSO_DEFAUT} absent, --oso non fourni) : aucun filtre de cohérence.")
    else:
        import rasterio
        from pyproj import Transformer
        from rasterio.windows import Window
        with rasterio.open(oso) as src:
            ox, oy = Transformer.from_crs("EPSG:2154", src.crs, always_xy=True).transform(
                pts["x"].to_numpy(), pts["y"].to_numpy())
            inv = ~src.transform
            cc = np.floor(inv.a * ox + inv.b * oy + inv.c).astype(int)
            rr = np.floor(inv.d * ox + inv.e * oy + inv.f).astype(int)
            couvert = (cc >= 0) & (cc < src.width) & (rr >= 0) & (rr < src.height)
            vu = np.zeros(len(pts), dtype=int)
            if couvert.any():
                c0, c1, r0, r1 = cc[couvert].min(), cc[couvert].max(), rr[couvert].min(), rr[couvert].max()
                bloc_oso = src.read(1, window=Window(c0, r0, c1 - c0 + 1, r1 - r0 + 1))
                vu[couvert] = bloc_oso[rr[couvert] - r0, cc[couvert] - c0]
        if not couvert.any() or not np.isin(vu, list(OSO_ATTENDU.values())).any():
            info(f"  {oso.name} ne couvre pas la région ou n'utilise pas les codes 16 et 17 : aucun filtre de cohérence.")
        else:
            garde = vu == pts["groupe"].map(OSO_ATTENDU).to_numpy()
            # Le mélèze perd ses aiguilles : OSO le rend souvent en feuillus. Les deux types passent.
            garde |= (pts["code_tfv"] == "FF2-63-63").to_numpy() & np.isin(vu, list(OSO_ATTENDU.values()))
            info(f"  Filtre OSO ({oso.name}) : {int((~garde).sum())} points sur {len(pts)} retirés "
                 "(type OSO différent du type BD Forêt).")
            pts = pts[garde]
    suivi["points_apres_oso"] = pts.groupby("class_name").size().reindex(suivi.index, fill_value=0)

    # Classes trop peu représentées pour être apprises et validées.
    eff = pts.groupby("class_name").agg(polygones=("id_polygone", "nunique"), blocs=("bloc", "nunique"))
    bonnes = eff[(eff["polygones"] >= args.min_polygones) & (eff["blocs"] >= 2)].index
    suivi["polygones_gardes"] = eff["polygones"].reindex(suivi.index, fill_value=0)
    suivi["blocs"] = eff["blocs"].reindex(suivi.index, fill_value=0)
    suivi["retenue"] = np.where(suivi.index.isin(bonnes), "oui", "non")
    pts = pts[pts["class_name"].isin(bonnes)]
    if pts.empty:
        info(suivi.to_string())
        sys.exit(f"Aucune classe n'atteint {args.min_polygones} polygones dans 2 blocs : "
                 "agrandissez le rayon ou baissez --min-polygones.")
    if args.max_par_classe > 0:
        pts = pts.sample(frac=1.0, random_state=args.graine)
        pts = pts[pts.groupby("class_name").cumcount() < args.max_par_classe]
    suivi["points_finaux"] = pts.groupby("class_name").size().reindex(suivi.index, fill_value=0)

    ordre = sorted(pts["class_name"].unique(), key=lambda n: (pts.loc[pts["class_name"] == n, "groupe"].iloc[0] != "feuillus", n))
    pts["class_index"] = pts["class_name"].map({n: i for i, n in enumerate(ordre)}).astype(int)
    pts = pts.sort_values(["class_index", "id_polygone"]).reset_index(drop=True)
    pts["patch_id"] = [f"BDF{i:07d}" for i in range(len(pts))]
    pts["split"] = "train"                                  # la validation se fait par blocs
    gdf = gpd.GeoDataFrame(pts.drop(columns=["x", "y"]),
                           geometry=gpd.points_from_xy(pts["x"], pts["y"]), crs="EPSG:2154")
    Path(args.sortie).parent.mkdir(parents=True, exist_ok=True)
    gdf.to_file(args.sortie, driver="GPKG", layer="etiquettes")
    suivi.to_csv(Path(args.sortie).with_name(Path(args.sortie).stem + "_classes.csv"))   # repris par le rapport PDF
    info("Classes d'étiquettes (une ligne par poste mono-essence trouvé) :\n" + suivi.to_string())
    info(f"Écrit : {args.sortie} ({len(gdf)} points, {gdf['class_name'].nunique()} classes, "
         f"{gdf['bloc'].nunique()} blocs de {args.bloc:g} km)")


def lire_masque_foret(chemin, codes_exclus):
    """Polygones forêt du masque (Lambert-93 ou autre), postes exclus retirés."""
    import geopandas as gpd
    m = gpd.read_file(chemin)
    if m.crs is None:
        m = m.set_crs("EPSG:2154")
    exclus = {c.strip().upper() for c in codes_exclus.split(",") if c.strip()}
    col = next((c for c in m.columns if c.lower() == "code_tfv"), None)
    if col is None:
        info(f"Masque forêt : pas de colonne CODE_TFV dans {chemin}, tous les polygones sont gardés.")
    elif exclus:
        avant = len(m)
        m = m[~m[col].astype(str).str.upper().str.strip().isin(exclus)]
        info(f"Masque forêt : {len(m)} polygones gardés sur {avant} (postes exclus : {sorted(exclus)}).")
    return m[~m.geometry.is_empty & m.geometry.notna()]


def cmd_predire(args):
    import geopandas as gpd
    import joblib
    import rasterio
    from affine import Affine
    from rasterio.features import geometry_mask
    from rasterio.windows import Window
    from shapely.geometry import box

    paquet = joblib.load(args.modele)
    modele, classes = paquet["modele"], paquet["classes"]
    index = lire_index(args.index, args.base, args.colonne_chemin)
    zone = gpd.read_file(args.zone)
    if zone.crs is None:
        sys.exit("La zone n'a pas de système de coordonnées.")
    foret = lire_masque_foret(args.masque, args.codes_exclus) if args.masque else None
    if foret is not None and foret.empty:
        sys.exit("Le masque forêt est vide après retrait des postes exclus.")
    w, s, e, n = zone.to_crs("EPSG:4326").total_bounds
    cand = index[(index["annee"] == args.annee) &
                 (index["wgs84_east"] >= w) & (index["wgs84_west"] <= e) &
                 (index["wgs84_north"] >= s) & (index["wgs84_south"] <= n)]
    if cand.empty:
        sys.exit(f"Aucune tuile AlphaEarth {args.annee} sur cette zone "
                 f"(années de l'index : {[int(a) for a in sorted(index['annee'].unique())]}).")
    sortie = Path(args.sortie)
    sortie.mkdir(parents=True, exist_ok=True)
    index = resoudre_fichiers(index, list(cand.index), args.base, args.manifeste, sortie)
    cand = index.loc[[i for i in cand.index if isinstance(index.at[i, "fichier"], str)]]
    ecrits = 0
    for _, t in cand.iterrows():
        zt = zone.to_crs(t["crs"])
        geom = zt.union_all() if hasattr(zt, "union_all") else zt.unary_union
        cadre = box(t["utm_west"], t["utm_south"], t["utm_east"], t["utm_north"])
        geom = geom.intersection(cadre)
        if geom.is_empty:
            continue
        with rasterio.open(t["fichier"]) as ds:
            tr, inv = ds.transform, ~ds.transform
            nodata = NODATA if ds.nodata is None else ds.nodata
            minx, miny, maxx, maxy = geom.bounds
            xs, ys = np.array([minx, maxx, minx, maxx]), np.array([miny, miny, maxy, maxy])
            cs = inv.a * xs + inv.b * ys + inv.c
            rs = inv.d * xs + inv.e * ys + inv.f
            c0, c1 = max(int(math.floor(cs.min())), 0), min(int(math.floor(cs.max())), ds.width - 1)
            r0, r1 = max(int(math.floor(rs.min())), 0), min(int(math.floor(rs.max())), ds.height - 1)
            if c0 > c1 or r0 > r1:
                continue
            larg, haut = c1 - c0 + 1, r1 - r0 + 1
            # Transformation de la fenêtre telle que rangée dans le fichier, et son
            # équivalent nord en haut (les tuiles AlphaEarth sont rangées de bas en haut).
            trf = tr * Affine.translation(c0, r0)
            bas_haut = trf.e > 0
            if bas_haut:
                trf = Affine(trf.a, trf.b, trf.c, trf.d, -trf.e, trf.f + trf.e * haut)
            # Pixels à classer : centre dans la zone et, s'il y a un masque, dans la forêt.
            garder = ~geometry_mask([geom], out_shape=(haut, larg), transform=trf)
            if foret is not None:
                ft = foret.to_crs(t["crs"])
                ft = ft[ft.intersects(box(*geom.bounds))]
                if ft.empty:
                    info(f"  {t['nom']} : aucune forêt du masque sur cette tuile.")
                    continue
                garder &= ~geometry_mask(list(ft.geometry), out_shape=(haut, larg), transform=trf)
            if not garder.any():
                continue
            garder_src = garder[::-1] if bas_haut else garder       # ordre des lignes du fichier
            classe = np.full((haut, larg), 255, np.uint8)
            conf = np.zeros((haut, larg), np.uint8)
            pas = 256
            for d in range(0, haut, pas):
                h = min(pas, haut - d)
                if garder_src[d:d + h].any():
                    bloc = ds.read(window=Window(c0, r0 + d, larg, h))      # (64, h, larg)
                    plat = bloc.reshape(64, -1).T
                    ok = (plat != nodata).all(axis=1) & garder_src[d:d + h].ravel()
                    if ok.any():
                        proba = modele.predict_proba(dequantifier(plat[ok]))
                        tmp = np.full(plat.shape[0], 255, np.uint8)
                        tmp[ok] = np.asarray(modele.classes_)[proba.argmax(axis=1)].astype(np.uint8)
                        classe[d:d + h] = tmp.reshape(h, larg)
                        tmpc = np.zeros(plat.shape[0], np.uint8)
                        tmpc[ok] = np.round(proba.max(axis=1) * 100).astype(np.uint8)
                        conf[d:d + h] = tmpc.reshape(h, larg)
                info(f"  {t['nom']} : lignes {d + h}/{haut}")
            if bas_haut:
                classe, conf = classe[::-1], conf[::-1]
            if (classe == 255).all():
                continue
            # Rognage des bords entièrement vides.
            lv, cv = np.flatnonzero((classe != 255).any(axis=1)), np.flatnonzero((classe != 255).any(axis=0))
            classe = classe[lv[0]:lv[-1] + 1, cv[0]:cv[-1] + 1]
            conf = conf[lv[0]:lv[-1] + 1, cv[0]:cv[-1] + 1]
            trf = trf * Affine.translation(int(cv[0]), int(lv[0]))
            haut, larg = classe.shape
            profil = dict(driver="GTiff", height=haut, width=larg, count=1, dtype="uint8",
                          crs=ds.crs, transform=trf, compress="deflate", tiled=True)
            etiquettes = dict(ATTRIBUTION=ATTRIBUTION, CLASSES=json.dumps(classes, ensure_ascii=False),
                              DATE_PREDICTION=datetime.date.today().isoformat(), ANNEE_EMBEDDINGS=str(args.annee))
            if paquet.get("groupes"):
                etiquettes["GROUPES"] = json.dumps(paquet["groupes"], ensure_ascii=False)
            if foret is not None:
                etiquettes["MASQUE_FORET"] = (f"BD Forêt V2 (IGN), postes exclus : "
                                              f"{args.codes_exclus or 'aucun'}")
            f1 = sortie / f"essences_{args.annee}_{t['nom']}.tif"
            with rasterio.open(f1, "w", nodata=255, **profil) as dst:
                dst.write(classe, 1)
                dst.write_colormap(1, {int(k): PALETTE[int(k) % len(PALETTE)] + (255,)
                                       for k in classes})
                dst.update_tags(**etiquettes)
            f2 = sortie / f"confiance_{args.annee}_{t['nom']}.tif"
            with rasterio.open(f2, "w", nodata=0, **profil) as dst:
                dst.write(conf, 1)
            ecrits += 1
            ha = pd.Series(classe[classe != 255]).value_counts().sort_index() * abs(trf.a * trf.e) / 1e4
            info(f"Écrit : {f1} et {f2}")
            info("Surface par essence (ha) :\n" + "\n".join(
                f"  {classes.get(int(k), classes.get(str(k), k))} : {v:.1f}" for k, v in ha.items()))
    if not ecrits:
        sys.exit("Aucun pixel valide sur la zone.")
    if foret is None:
        info("La carte couvre toute la zone : ajoutez --masque (sous-commande bdforet) pour ne garder que la forêt.")


# --------------------------------------------------------------------------
# Étape 4 : produits cartographiques (Lambert-93, carte lissée, polygones, parcelles)
# --------------------------------------------------------------------------

def nom_colonne(texte):
    """Nom de colonne sans accent ni espace, pour les tables attributaires."""
    import unicodedata
    t = unicodedata.normalize("NFKD", str(texte)).encode("ascii", "ignore").decode().lower()
    return re.sub(r"[^a-z0-9]+", "_", t).strip("_")


def filtre_majoritaire(arr, fenetre, nodata=255):
    """Remplace chaque pixel classé par la classe la plus fréquente de son voisinage.
    Les pixels sans donnée ne sont ni comptés ni remplis ; en cas d'égalité le pixel garde sa classe."""
    from scipy import ndimage
    valides = arr != nodata
    if fenetre < 2 or not valides.any():
        return arr.copy()
    meilleur = np.full(arr.shape, -1.0, np.float32)
    gagnant = arr.copy()
    du_pixel = np.zeros(arr.shape, np.float32)
    for v in np.unique(arr[valides]):
        ici = arr == v
        compte = ndimage.uniform_filter(ici.astype(np.float32), size=fenetre, mode="constant") * fenetre ** 2
        du_pixel[ici] = compte[ici]
        mieux = compte > meilleur + 1e-3
        gagnant[mieux] = v
        meilleur[mieux] = compte[mieux]
    garder = du_pixel >= meilleur - 1e-3
    return np.where(valides, np.where(garder, arr, gagnant), nodata).astype(arr.dtype)


def style_qgis_raster_classes(classes, titre=""):
    """Style QGIS (.qml) d'un raster de classes : une couleur et un libellé par essence."""
    from xml.sax.saxutils import quoteattr
    lignes = ["<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'>",
              '<qgis version="3.28.0" styleCategories="Symbology">', " <pipe>",
              '  <rasterrenderer type="paletted" band="1" opacity="1" alphaBand="-1" nodataColor="">',
              "   <colorPalette>"]
    for k in sorted(classes):
        c = PALETTE[int(k) % len(PALETTE)]
        lignes.append(f'    <paletteEntry value="{int(k)}" color="#{c[0]:02x}{c[1]:02x}{c[2]:02x}" '
                      f'alpha="255" label={quoteattr(str(classes[k]))}/>')
    lignes += ["   </colorPalette>", "  </rasterrenderer>", " </pipe>", "</qgis>", ""]
    return "\n".join(lignes)


RAMPE_CONFIANCE = [(0, "#cce3fd"), (25, "#84b9f3"), (50, "#338ced"), (75, "#1b64be"), (100, "#0e3d7e")]


def style_qgis_raster_confiance():
    """Style QGIS (.qml) de la carte de confiance : dégradé d'une seule teinte, de 0 à 100."""
    lignes = ["<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'>",
              '<qgis version="3.28.0" styleCategories="Symbology">', " <pipe>",
              '  <rasterrenderer type="singlebandpseudocolor" band="1" opacity="1" alphaBand="-1" '
              'classificationMin="0" classificationMax="100">',
              "   <rastershader>",
              '    <colorrampshader colorRampType="INTERPOLATED" classificationMode="1" clip="0" '
              'minimumValue="0" maximumValue="100">']
    lignes += [f'     <item value="{v}" color="{c}" alpha="255" label="{v}"/>' for v, c in RAMPE_CONFIANCE]
    lignes += ["    </colorrampshader>", "   </rastershader>", "  </rasterrenderer>", " </pipe>", "</qgis>", ""]
    return "\n".join(lignes)


def style_qgis_vecteur(classes, champ):
    """Style QGIS (.qml) d'une couche de polygones, catégorisée sur le champ `champ`."""
    from xml.sax.saxutils import quoteattr
    cats, syms = [], []
    for n, k in enumerate(sorted(classes)):
        c = PALETTE[int(k) % len(PALETTE)]
        nom = quoteattr(str(classes[k]))
        cats.append(f'   <category value={nom} label={nom} symbol="{n}" render="true"/>')
        syms += [f'   <symbol name="{n}" type="fill" alpha="1" clip_to_extent="1" force_rhr="0">',
                 '    <layer class="SimpleFill" enabled="1" locked="0" pass="0">',
                 f'     <prop k="color" v="{c[0]},{c[1]},{c[2]},255"/>',
                 '     <prop k="style" v="solid"/>',
                 '     <prop k="outline_color" v="60,60,60,255"/>',
                 '     <prop k="outline_style" v="solid"/>',
                 '     <prop k="outline_width" v="0.15"/>',
                 '     <prop k="outline_width_unit" v="MM"/>',
                 "    </layer>", "   </symbol>"]
    return "\n".join(["<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'>",
                      '<qgis version="3.28.0" styleCategories="Symbology">',
                      f' <renderer-v2 type="categorizedSymbol" attr={quoteattr(champ)} enableorderby="0" '
                      'forceraster="0" symbollevels="0">',
                      "  <categories>", *cats, "  </categories>", "  <symbols>", *syms, "  </symbols>",
                      " </renderer-v2>", "</qgis>", ""])


def cmd_produits(args):
    """Produits cartographiques prêts pour un SIG, à partir des cartes de l'étape predire."""
    import geopandas as gpd
    import rasterio
    from affine import Affine
    from rasterio.enums import Resampling
    from rasterio.features import geometry_mask, rasterize, shapes, sieve
    from rasterio.warp import reproject
    from shapely.geometry import shape

    tuiles = sorted(Path(args.cartes).glob(f"essences_{args.annee}_*.tif"))
    if not tuiles:
        sys.exit(f"Aucune carte essences_{args.annee}_*.tif dans {args.cartes} : lancez d'abord l'étape predire.")
    zone = gpd.read_file(args.zone)
    if zone.crs is None:
        sys.exit("La zone n'a pas de système de coordonnées.")
    zone = zone.to_crs("EPSG:2154")
    zone = zone[~zone.geometry.is_empty & zone.geometry.notna()].reset_index(drop=True)
    sortie = Path(args.sortie)
    sortie.mkdir(parents=True, exist_ok=True)

    # Grille Lambert-93 de 10 m, calée sur des multiples de 10 m, limitée à l'emprise de la zone.
    pas = 10.0
    minx, miny, maxx, maxy = zone.total_bounds
    x0, y1 = math.floor(minx / pas) * pas, math.ceil(maxy / pas) * pas
    larg, haut = int(math.ceil((maxx - x0) / pas)), int(math.ceil((y1 - miny) / pas))
    grille = Affine(pas, 0, x0, 0, -pas, y1)
    classe = np.full((haut, larg), 255, np.uint8)
    conf = np.zeros((haut, larg), np.uint8)
    classes, groupes, etiq = {}, {}, {}
    dates, datees = [], []
    for f in tuiles:
        with rasterio.open(f) as src:
            etiq = etiq or src.tags()
            dates.append(src.tags().get("DATE_PREDICTION")
                         or datetime.date.fromtimestamp(f.stat().st_mtime).isoformat())
            datees.append("DATE_PREDICTION" in src.tags())
            morceau = np.full((haut, larg), 255, np.uint8)
            reproject(rasterio.band(src, 1), morceau, dst_transform=grille, dst_crs="EPSG:2154",
                      src_nodata=255, dst_nodata=255, resampling=Resampling.nearest)
        fc = f.with_name(f.name.replace("essences_", "confiance_"))
        mc = np.zeros((haut, larg), np.uint8)
        if fc.exists():
            with rasterio.open(fc) as src:
                reproject(rasterio.band(src, 1), mc, dst_transform=grille, dst_crs="EPSG:2154",
                          src_nodata=0, dst_nodata=0, resampling=Resampling.nearest)
        libre = (classe == 255) & (morceau != 255)
        classe[libre], conf[libre] = morceau[libre], mc[libre]
    classes = {int(k): v for k, v in json.loads(etiq.get("CLASSES", "{}")).items()}
    groupes = {int(k): v for k, v in json.loads(etiq.get("GROUPES", "{}")).items()}
    if not groupes:                                  # carte PureForest : indices 0 à 4 feuillus
        groupes = {k: ("feuillus" if k <= 4 else "coniferes") for k in classes}
    hors = geometry_mask(list(zone.geometry), out_shape=(haut, larg), transform=grille)
    classe[hors], conf[hors] = 255, 0
    valides = classe != 255
    if not valides.any():
        sys.exit("Aucun pixel classé dans l'emprise de la zone.")

    palette = {int(k): PALETTE[int(k) % len(PALETTE)] + (255,) for k in classes}
    profil = dict(driver="GTiff", height=haut, width=larg, count=1, dtype="uint8", crs="EPSG:2154",
                  transform=grille, compress="deflate", tiled=True)
    tags = {k: v for k, v in etiq.items() if k in ("ATTRIBUTION", "CLASSES", "GROUPES", "MASQUE_FORET")}
    tags["DATE_PREDICTION"] = max(dates)
    tags["ANNEE_EMBEDDINGS"] = str(args.annee)

    def ecrire_classes(nom, tableau, **plus):
        with rasterio.open(sortie / nom, "w", nodata=255, **profil) as dst:
            dst.write(tableau, 1)
            dst.write_colormap(1, palette)
            dst.update_tags(**tags, **plus)
        (sortie / nom).with_suffix(".qml").write_text(style_qgis_raster_classes(classes), encoding="utf-8")

    brut = f"essences_{args.annee}_l93.tif"
    ecrire_classes(brut, classe)
    nom_conf = f"confiance_{args.annee}_l93.tif"
    with rasterio.open(sortie / nom_conf, "w", nodata=0, **profil) as dst:
        dst.write(conf, 1)
    (sortie / nom_conf).with_suffix(".qml").write_text(style_qgis_raster_confiance(), encoding="utf-8")

    # Carte lissée : filtre majoritaire, puis fusion des taches plus petites que la surface minimale.
    lisse = filtre_majoritaire(classe, args.fenetre)
    px_min = int(math.ceil(args.surface_min * 1e4 / (pas * pas)))
    if px_min > 1:
        lisse = sieve(lisse, size=px_min, mask=valides.astype(np.uint8), connectivity=4)
    lisse = np.where(valides, lisse, 255).astype(np.uint8)
    change = float((lisse[valides] != classe[valides]).mean())
    nom_lisse = f"essences_{args.annee}_lissee_l93.tif"
    ecrire_classes(nom_lisse, lisse, LISSAGE=f"filtre majoritaire {args.fenetre} x {args.fenetre} pixels, "
                                             f"surface minimale {args.surface_min:g} ha")

    # Polygones par essence, tirés de la carte lissée.
    formes = list(shapes(lisse, mask=valides, connectivity=4, transform=grille))
    poly = gpd.GeoDataFrame({"class_index": [int(v) for _, v in formes]},
                            geometry=[shape(g) for g, _ in formes], crs="EPSG:2154")
    ident = rasterize(((g, i + 1) for i, g in enumerate(poly.geometry)), out_shape=(haut, larg),
                      transform=grille, fill=0, dtype="int32")
    nb = np.bincount(ident[valides], minlength=len(poly) + 1)
    somme = np.bincount(ident[valides], weights=conf[valides], minlength=len(poly) + 1)
    poly["essence"] = poly["class_index"].map(classes)
    poly["groupe"] = poly["class_index"].map(groupes)
    poly["surface_ha"] = (poly.geometry.area / 1e4).round(2)
    poly["confiance_moyenne"] = np.round(somme[1:] / np.maximum(nb[1:], 1), 0)
    poly = poly.sort_values("surface_ha", ascending=False).reset_index(drop=True)
    nom_poly = f"essences_{args.annee}_polygones.gpkg"
    poly.to_file(sortie / nom_poly, driver="GPKG", layer="essences")
    (sortie / nom_poly).with_suffix(".qml").write_text(style_qgis_vecteur(classes, "essence"), encoding="utf-8")

    # Synthèse par parcelle, calculée sur la carte non lissée pour ne pas biaiser les surfaces.
    num = rasterize(((g, i + 1) for i, g in enumerate(zone.geometry)), out_shape=(haut, larg),
                    transform=grille, fill=0, dtype="int32")
    dans = valides & (num > 0)
    n_parc = len(zone)
    croise = np.bincount(num[dans].astype(np.int64) * 256 + classe[dans], minlength=(n_parc + 1) * 256)
    croise = croise.reshape(n_parc + 1, 256)[1:] * (pas * pas / 1e4)             # hectares
    s_conf = np.bincount(num[dans], weights=conf[dans], minlength=n_parc + 1)[1:]
    n_px = np.bincount(num[dans], minlength=n_parc + 1)[1:]
    pres = [k for k in sorted(classes) if croise[:, k].sum() > 0]
    synth = {"surface_parcelle_ha": (zone.geometry.area / 1e4).round(2).to_numpy(),
             "surface_classee_ha": croise.sum(axis=1).round(2)}
    total = np.maximum(croise.sum(axis=1), 1e-9)
    dom = croise[:, sorted(classes)].argmax(axis=1) if classes else np.zeros(n_parc, int)
    dom_k = np.array(sorted(classes))[dom]
    vide = croise.sum(axis=1) == 0
    synth["essence_dominante"] = [None if v else classes[int(k)] for k, v in zip(dom_k, vide)]
    synth["part_dominante_pct"] = np.where(vide, np.nan, np.round(100 * croise[np.arange(n_parc), dom_k] / total, 0))
    feu = [k for k in classes if groupes.get(k) == "feuillus"]
    synth["part_feuillus_pct"] = np.where(vide, np.nan, np.round(100 * croise[:, feu].sum(axis=1) / total, 0))
    synth["confiance_moyenne"] = np.where(vide, np.nan, np.round(s_conf / np.maximum(n_px, 1), 0))
    for k in pres:
        synth[f"ha_{nom_colonne(classes[k])}"] = croise[:, k].round(2)
    parc = zone.copy()
    for nom, val in synth.items():
        parc[nom if nom not in parc.columns else f"{nom}_aef"] = val
    nom_parc = f"parcelles_essences_{args.annee}.gpkg"
    parc.to_file(sortie / nom_parc, driver="GPKG", layer="parcelles")
    champ_dom = "essence_dominante" if "essence_dominante" not in zone.columns else "essence_dominante_aef"
    (sortie / nom_parc).with_suffix(".qml").write_text(style_qgis_vecteur(classes, champ_dom), encoding="utf-8")

    resume = {"annee": int(args.annee), "date_prediction": max(dates),
              "date_prediction_source": "carte" if all(datees) else "fichier", "fenetre": int(args.fenetre), "surface_min_ha": float(args.surface_min),
              "part_pixels_modifies_par_lissage": round(change, 4), "surface_classee_ha": round(float(valides.sum()) * pas * pas / 1e4, 2),
              "nombre_polygones": int(len(poly)), "nombre_parcelles": int(n_parc),
              "fichiers": {"essences": brut, "confiance": nom_conf, "essences_lissee": nom_lisse,
                           "polygones": nom_poly, "parcelles": nom_parc}}
    (sortie / "produits.json").write_text(json.dumps(resume, ensure_ascii=False, indent=2), encoding="utf-8")
    (sortie / "LISEZMOI.txt").write_text("\n".join([
        f"Carte des essences {args.annee} - produits cartographiques (Lambert-93, EPSG:2154, pixel de 10 m)",
        "",
        f"{brut} : essence par pixel, telle que prédite (255 = non classé).",
        f"{nom_conf} : confiance du modèle, de 0 à 100 (0 = non classé).",
        f"{nom_lisse} : carte lissée (filtre majoritaire {args.fenetre} x {args.fenetre}, "
        f"taches de moins de {args.surface_min:g} ha fusionnées).",
        f"{nom_poly} : polygones de la carte lissée (essence, groupe, surface_ha, confiance_moyenne).",
        f"{nom_parc} : vos parcelles avec l'essence dominante, la part de feuillus, la confiance",
        "  et la surface par essence (colonnes ha_...), calculées sur la carte non lissée.",
        "Les fichiers .qml portent le style QGIS de la couche du même nom et se chargent avec elle.",
        "", ATTRIBUTION, "Étiquettes et masque forêt : IGN, Licence Ouverte 2.0."]) + "\n", encoding="utf-8")
    info(f"Écrit dans {sortie} : {brut}, {nom_conf}, {nom_lisse}, {nom_poly} ({len(poly)} polygones), "
         f"{nom_parc} ({n_parc} parcelles), styles .qml")
    info(f"Lissage : {change:.1%} des pixels classés ont changé d'essence.")


# --------------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="commande", required=True)

    def commun(q):
        q.add_argument("--index", required=True, help="aef_index.parquet (ou .csv) local")
        q.add_argument("--base", default=BASE_DEFAUT,
                       help="racine des tuiles : dossier local, /vsis3/..., s3://, gs://, https://")
        q.add_argument("--colonne-chemin", default=None,
                       help="colonne de l'index qui porte le chemin du .tiff (détection auto sinon)")
        q.add_argument("--manifeste", default=None,
                       help="manifest.txt, utilisé seulement si l'index n'a pas de colonne de chemin")

    def placettes(q):
        commun(q)
        q.add_argument("--placettes", required=True, help="PureForest-patches.gpkg")
        q.add_argument("--csv", default=None, help="PureForest-patches.csv (si le gpkg n'a pas split/classe)")
        q.add_argument("--annee", type=int, default=2022, help="année AlphaEarth par défaut")
        q.add_argument("--colonne-annee", default=None, help="colonne d'année des placettes")
        q.add_argument("--graine", type=int, default=42)
        q.add_argument("--cache", default="cache_aef")

    c = sp.add_parser("controler", help="vérifie les fichiers et ouvre une tuile réelle")
    placettes(c)
    c.set_defaults(f=cmd_controler)

    e = sp.add_parser("extraire", help="placettes PureForest -> tableau d'embeddings")
    placettes(e)
    e.add_argument("--marge", type=float, default=10.0,
                   help="retrait en mètres à l'intérieur de la placette (pixels de bord exclus)")
    e.add_argument("--pixels", action="store_true", help="une ligne par pixel au lieu d'une moyenne par placette")
    e.add_argument("--points", action="store_true",
                   help="les placettes sont des points : un pixel par point (étiquettes BD Forêt)")
    e.add_argument("--max-par-classe", type=int, default=0, help="plafond par classe et par lot (0 = tout)")
    e.add_argument("--jobs", type=int, default=4)
    e.add_argument("--sortie", default="embeddings_placettes.parquet")
    e.set_defaults(f=cmd_extraire)

    t = sp.add_parser("entrainer", help="tableau d'embeddings -> modèle + rapport")
    t.add_argument("--embeddings", default="embeddings_placettes.parquet")
    t.add_argument("--modele", choices=["rf", "mlp"], default="rf")
    t.add_argument("--arbres", type=int, default=500)
    t.add_argument("--graine", type=int, default=42)
    t.add_argument("--fusions", default="",
                   help="classes à réunir : « Classe A+Classe B=Nouveau nom », plusieurs règles séparées par ;")
    t.add_argument("--exclure-classes", default="",
                   help="classes à retirer de l'apprentissage, séparées par des virgules")
    t.add_argument("--sans-importance", action="store_true",
                   help="ne pas calculer l'importance des 64 dimensions")
    t.add_argument("--repetitions", type=int, default=3,
                   help="mélanges par dimension pour le calcul d'importance")
    t.add_argument("--plis", type=int, default=5,
                   help="nombre de plis de la validation par blocs spatiaux (si le tableau a une colonne bloc)")
    t.add_argument("--sortie", default="modele")
    t.set_defaults(f=cmd_entrainer)

    b = sp.add_parser("bdforet", help="télécharge la BD Forêt V2 sur une zone (masque forêt)")
    b.add_argument("--zone", required=True, help="fichier vecteur de la zone")
    b.add_argument("--sortie", default="bdforet_zone.gpkg")
    b.add_argument("--url", default=WFS_DEFAUT, help="service WFS de la Géoplateforme")
    b.add_argument("--couche", default=COUCHE_BDFORET)
    b.add_argument("--dalle", type=float, default=10.0, help="côté des dalles de requête, en km")
    b.add_argument("--limite", type=int, default=5000, help="objets demandés par requête")
    b.add_argument("--tampon", type=float, default=50.0,
                   help="marge autour de la zone, en mètres (25000 pour une région de 25 km)")
    b.set_defaults(f=cmd_bdforet)

    q = sp.add_parser("etiquettes", help="BD Forêt régionale -> points d'apprentissage par essence")
    q.add_argument("--bdforet", required=True, help="BD Forêt de la région (sortie de bdforet avec un grand tampon)")
    q.add_argument("--zone", default=None, help="zone à cartographier, écartée des étiquettes")
    q.add_argument("--exclusion", type=float, default=500.0,
                   help="distance à la zone, en mètres, en deçà de laquelle un polygone est écarté (-1 = ne rien écarter)")
    q.add_argument("--oso", default=None, help=f"carte OSO (défaut : {OSO_DEFAUT} si elle existe)")
    q.add_argument("--codes-exclus", default="", help="CODE_TFV à ne pas prendre comme classes, séparés par des virgules")
    q.add_argument("--retrait", type=float, default=20.0, help="retrait en mètres à l'intérieur des polygones")
    q.add_argument("--points-par-ha", type=float, default=1.0)
    q.add_argument("--max-par-polygone", type=int, default=15)
    q.add_argument("--max-par-classe", type=int, default=4000, help="plafond de points par classe (0 = tout)")
    q.add_argument("--min-polygones", type=int, default=20, help="en dessous, la classe est abandonnée")
    q.add_argument("--bloc", type=float, default=5.0, help="côté des blocs spatiaux de validation, en km")
    q.add_argument("--graine", type=int, default=42)
    q.add_argument("--sortie", default="etiquettes_bdforet.gpkg")
    q.set_defaults(f=cmd_etiquettes)

    r = sp.add_parser("predire", help="modèle + zone -> GeoTIFF des essences")
    commun(r)
    r.add_argument("--masque", default=None,
                   help="polygones forêt (sortie de bdforet) : seuls leurs pixels sont classés")
    r.add_argument("--codes-exclus", default=CODES_EXCLUS_DEFAUT,
                   help="CODE_TFV retirés du masque, séparés par des virgules (défaut : landes et formations herbacées)")
    r.add_argument("--modele", default="modele/modele_essences.joblib")
    r.add_argument("--zone", required=True, help="fichier vecteur de la zone (gpkg, shp, geojson)")
    r.add_argument("--annee", type=int, required=True)
    r.add_argument("--sortie", default="carte")
    r.set_defaults(f=cmd_predire)

    g = sp.add_parser("produits", help="cartes -> Lambert-93, carte lissée, polygones, synthèse par parcelle")
    g.add_argument("--cartes", default="carte", help="dossier des cartes de l'étape predire")
    g.add_argument("--zone", required=True, help="fichier vecteur de la zone (ses entités sont les parcelles)")
    g.add_argument("--annee", type=int, required=True)
    g.add_argument("--fenetre", type=int, default=3, help="côté du filtre majoritaire, en pixels (1 = pas de filtre)")
    g.add_argument("--surface-min", type=float, default=0.5,
                   help="surface minimale d'une tache de la carte lissée, en hectares (0 = pas de fusion)")
    g.add_argument("--sortie", default="livrables")
    g.set_defaults(f=cmd_produits)

    m = sp.add_parser("besoin-manifeste", help="écrit oui si l'index n'a pas de colonne de chemin")
    m.add_argument("--index", required=True)
    m.set_defaults(f=lambda a: print(
        "oui" if lire_index(a.index, BASE_DEFAUT)["fichier"].isna().all() else "non"))

    args = p.parse_args()
    args.f(args)


if __name__ == "__main__":
    main()
