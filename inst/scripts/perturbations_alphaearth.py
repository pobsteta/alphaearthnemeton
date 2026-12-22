#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
perturbations_alphaearth.py
===========================
Coupes rases et feux en forêt, par comparaison des embeddings AlphaEarth d'une année
à la suivante.

Principe : chaque pixel de 10 m porte un vecteur de 64 nombres par année. Tant que le
peuplement ne change pas, le vecteur bouge peu ; après une coupe rase ou un feu il se
déplace nettement. La distance cosinus entre deux années (0 = identique) sert de score.
Les taches de forêt dont le score dépasse un seuil sont mises en polygones, puis
rattachées à un feu connu (contours EFFIS de Copernicus, ou les vôtres) ou, à défaut,
classées en coupe rase probable ou en autre changement.

Sous-commandes :
  zone      fabrique une zone carrée autour d'un point (longitude, latitude)
  feux      télécharge les contours de feux EFFIS qui touchent la zone
  bdiff     relève dans la BDIFF les incendies déclarés dans les communes de la zone
  detecter  calcule les scores, les polygons et leur type
  rapport   met le tout en PDF (synthèse, puis une fiche par perturbation avec les
            orthophotos IGN)

Le lanceur enchaîne ces étapes : ./essences_alphaearth.sh perturbations

Limites à garder en tête :
  - AlphaEarth est annuel : un événement de l'année N se lit en comparant N-1 et N, et
    seulement une fois l'année N publiée par Google (en général au printemps N+1).
  - Un événement de fin d'été ne pèse que sur une partie de l'année N : le changement
    est souvent plus net entre N-1 et N+1.
  - Le score dit « ça a changé », pas pourquoi. Coupe rase, chablis, dépérissement
    brutal et feu se ressemblent ; seul le croisement avec des contours connus nomme
    un feu avec certitude.
"""
import argparse
import datetime
import hashlib
import json
import math
import re
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from essences_alphaearth import (ATTRIBUTION, BASE_DEFAUT, NODATA, PALETTE, WFS_DEFAUT, dequantifier, info,  # noqa: E402
                                 lire_index, lire_masque_foret, nom_colonne, resoudre_fichiers,
                                 style_qgis_vecteur, wfs_dalle)

EFFIS_DEFAUT = "https://maps.effis.emergency.copernicus.eu/effis"
EFFIS_COUCHE = "ms:modis.ba.poly"
EFFIS_SOURCE = "EFFIS, Copernicus Emergency Management Service"
TYPES = {0: "Feu", 1: "Coupe rase (référence)", 2: "Coupe rase probable", 3: "Autre changement",
         4: "Feu possible (BDIFF)"}
BDIFF_DEFAUT = "https://bdiff.agriculture.gouv.fr"
BDIFF_SOURCE = "BDIFF (ministère de l'Agriculture, IGN), localisation à la commune"
COUCHE_COMMUNES = "ADMINEXPRESS-COG-CARTO.LATEST:commune"
# Couleur de chaque nature de tache : rang dans la palette commune aux styles QGIS et au rapport.
RANG_NATURE = {"Feu": 7, "Feu possible (BDIFF)": 1, "Coupe rase (référence)": 6, "Coupe rase probable": 0,
               "Autre changement": 4}
# Milieux de la BD Forêt V2 : nom, couleur de base, part de blanc de la teinte sur la carte.
MILIEUX = [("Forêt fermée", (0, 138, 23), 0.45), ("Forêt ouverte", (0, 184, 148), 0.55), ("Lande", (242, 166, 0), 0.45),
           ("Formation herbacée", (138, 122, 0), 0.55), ("Coupes et sans couvert arboré", (138, 74, 22), 0.40),
           ("Peupleraie", (0, 105, 90), 0.45), ("Autre poste", (94, 94, 94), 0.55)]


def milieu_bdforet(tfv, code):
    """Rang dans MILIEUX d'un polygone de la BD Forêt, d'après son libellé à 11 postes ou son code."""
    t, c = str(tfv or "").lower(), str(code or "").upper()
    if "sans couvert" in t or c.startswith(("FF0", "FO0")):
        return 4
    if "ferm" in t or c.startswith("FF"):
        return 0
    if "ouverte" in t or c.startswith("FO"):
        return 1
    if "lande" in t or c.startswith("LA4"):
        return 2
    if "herbac" in t or c.startswith("LA6"):
        return 3
    if "peupl" in t or c.startswith("FP"):
        return 5
    return 6
PAS = 10.0
BLOC = 256


# --------------------------------------------------------------------------
# Zone et feux de référence
# --------------------------------------------------------------------------

def cmd_zone(args):
    import geopandas as gpd
    from pyproj import Transformer
    from shapely.geometry import box
    try:
        lon, lat = (float(v) for v in re.split(r"[,; ]+", args.centre.strip()))
    except ValueError:
        sys.exit("--centre attend « longitude,latitude » en degrés décimaux, par exemple 4.957,47.268")
    if not (-180 <= lon <= 180 and -90 <= lat <= 90):
        sys.exit("--centre : longitude puis latitude, en degrés décimaux.")
    x, y = Transformer.from_crs("EPSG:4326", "EPSG:2154", always_xy=True).transform(lon, lat)
    if not (0 <= x <= 1.4e6 and 6.0e6 <= y <= 7.2e6):
        info("Attention : ce point tombe hors de France métropolitaine. L'ordre attendu est longitude puis latitude.")
    r = args.rayon * 1000.0
    nom = Path(args.sortie).stem
    gpd.GeoDataFrame({"nom": [nom]}, geometry=[box(x - r, y - r, x + r, y + r)], crs="EPSG:2154").to_file(
        args.sortie, driver="GPKG")
    info(f"Zone écrite : {args.sortie} (carré de {2 * args.rayon:g} km de côté autour de {lon:g}, {lat:g})")


def annee_de(texte):
    m = re.match(r"\s*(\d{4})-(\d{2})-(\d{2})", str(texte))
    return int(m.group(1)) if m else None


def effis_feux(url, couche, emprise, essais=3, attente=3.0):
    """Contours de feux EFFIS sur une emprise Lambert-93. Renvoie un GeoDataFrame en Lambert-93.

    L'emprise est envoyée en EPSG:3857 avec son code : c'est la forme que le service accepte.
    Il répond en longitude, latitude quel que soit le système demandé."""
    import geopandas as gpd
    from pyproj import Transformer
    tr = Transformer.from_crs("EPSG:2154", "EPSG:3857", always_xy=True)
    xs, ys = tr.transform([emprise[0], emprise[2], emprise[0], emprise[2]],
                          [emprise[1], emprise[1], emprise[3], emprise[3]])
    params = {"service": "WFS", "version": "1.1.0", "request": "GetFeature", "typename": couche,
              "srsName": "EPSG:3857", "outputFormat": "geojson",
              "BBOX": f"{min(xs):.0f},{min(ys):.0f},{max(xs):.0f},{max(ys):.0f},EPSG:3857"}
    adresse = url + ("&" if "?" in url else "?") + urllib.parse.urlencode(params)
    erreur = None
    for k in range(essais):
        try:
            req = urllib.request.Request(adresse, headers={"User-Agent": "essences_alphaearth/1.0"})
            with urllib.request.urlopen(req, timeout=120) as rep:
                brut = rep.read()
            doc = json.loads(brut)
            if "features" not in doc:
                raise ValueError(f"réponse sans objets : {brut[:200]!r}")
            break
        except (urllib.error.URLError, TimeoutError, ValueError, OSError) as e:
            erreur = e
            time.sleep(attente * (k + 1))
    else:
        raise RuntimeError(f"EFFIS injoignable ou réponse invalide après {essais} essais : {erreur}")
    objets = [o for o in doc["features"] if o.get("geometry")]
    colonnes = ["id_feu", "debut", "fin", "commune", "departement", "surface_source_ha", "annee", "source", "geometry"]
    if not objets:
        return gpd.GeoDataFrame({c: [] for c in colonnes[:-1]}, geometry=[], crs="EPSG:2154")
    g = gpd.GeoDataFrame.from_features(objets)
    b = g.total_bounds
    g = g.set_crs("EPSG:4326" if max(abs(b[0]), abs(b[2])) <= 180 and max(abs(b[1]), abs(b[3])) <= 90 else "EPSG:3857")
    p = {c.upper(): c for c in g.columns}

    def col(nom):
        return g[p[nom]].astype(str) if nom in p else pd.Series([None] * len(g), index=g.index)
    out = gpd.GeoDataFrame({
        "id_feu": col("ID"), "debut": col("FIREDATE"), "fin": col("FINALDATE"), "commune": col("COMMUNE"),
        "departement": col("PROVINCE"),
        "surface_source_ha": pd.to_numeric(col("AREA_HA"), errors="coerce"),
        "annee": [annee_de(v) for v in col("FIREDATE")], "source": EFFIS_SOURCE,
    }, geometry=g.geometry.make_valid().values, crs=g.crs).to_crs("EPSG:2154")
    return out[colonnes]


def lire_zone(chemin):
    import geopandas as gpd
    z = gpd.read_file(chemin)
    if z.crs is None:
        sys.exit("La zone n'a pas de système de coordonnées.")
    z = z.to_crs("EPSG:2154")
    return z, (z.union_all() if hasattr(z, "union_all") else z.unary_union)


def cmd_feux(args):
    _, geom = lire_zone(args.zone)
    b = geom.buffer(args.tampon).bounds
    try:
        g = effis_feux(args.url, args.couche, b)
    except RuntimeError as e:
        sys.exit(str(e))
    g = g[g.intersects(geom.buffer(args.tampon))]
    sortie = Path(args.sortie)
    sortie.parent.mkdir(parents=True, exist_ok=True)
    if sortie.exists():
        sortie.unlink()
    if g.empty:
        info(f"EFFIS : aucun contour de feu à moins de {args.tampon:g} m de la zone. "
             "EFFIS ne suit que les feux d'environ 30 ha et plus.")
        return
    g.to_file(sortie, driver="GPKG", layer="feux")
    info(f"EFFIS : {len(g)} feu(x) autour de la zone, écrit(s) dans {sortie}")
    for r in g.sort_values("debut").itertuples():
        info(f"  {str(r.debut)[:16]}  {r.commune}  {r.surface_source_ha:g} ha  (identifiant {r.id_feu})")


# --------------------------------------------------------------------------
# BDIFF : incendies déclarés, localisés à la commune
# --------------------------------------------------------------------------

def bdiff_export(url, annee):
    """Export CSV de la BDIFF pour une année, France entière. Le portail n'a pas d'API : on rejoue la
    recherche du formulaire, puis son bouton « CSV », qui exporte la dernière recherche de la session."""
    import zipfile
    from http.cookiejar import CookieJar
    from io import BytesIO
    from urllib.request import HTTPCookieProcessor, build_opener
    ouvreur = build_opener(HTTPCookieProcessor(CookieJar()))
    ouvreur.addheaders = [("User-Agent", "essences_alphaearth/1.0")]
    criteres = {"if[fr]": 1, "if[periodeAnnees][anneeDeb]": annee, "if[periodeAnnees][anneeFin]": annee}
    ouvreur.open(f"{url}/incendies?{urllib.parse.urlencode(criteres)}", timeout=120).read()
    rep = ouvreur.open(f"{url}/incendies/zip", timeout=300)
    if "zip" not in rep.headers.get("Content-Type", ""):
        raise RuntimeError("export refusé (année non diffusée, ou plus de 30 000 lignes)")
    with zipfile.ZipFile(BytesIO(rep.read())) as z:
        nom = next((n for n in z.namelist() if n.lower().endswith(".csv")), None)
        if nom is None:
            raise RuntimeError("archive sans fichier CSV")
        return z.read(nom)


def lire_bdiff_csv(brut):
    """Tableau des incendies d'un export BDIFF : annee, numero, code_insee, commune, date, surfaces en ha, cause."""
    from io import StringIO
    try:
        texte = brut.decode("utf-8-sig")
    except UnicodeDecodeError:
        texte = brut.decode("latin-1")
    lignes = texte.splitlines()
    debut = next((i for i, l in enumerate(lignes) if "INSEE" in l.upper() and ";" in l), None)
    if debut is None:
        raise ValueError("en-tête introuvable (colonne « Code INSEE » attendue, séparateur point-virgule)")
    t = pd.read_csv(StringIO("\n".join(lignes[debut:])), sep=";", dtype=str)
    noms = {nom_colonne(c): c for c in t.columns}

    def col(*debuts):
        return next((noms[n] for d in debuts for n in noms if n.startswith(d)), None)

    def hectares(c):
        if c is None:
            return np.nan
        v = pd.to_numeric(t[c].str.replace(",", ".", regex=False).str.replace(" ", "", regex=False), errors="coerce")
        return v / 1e4 if "m2" in nom_colonne(c) else v
    c_date = col("date_de_premiere_alerte", "date")
    dates = t[c_date].astype(str) if c_date else pd.Series([""] * len(t))
    iso = dates.str.match(r"\d{4}-")
    d = pd.to_datetime(dates.where(iso), errors="coerce").fillna(
        pd.to_datetime(dates.where(~iso), dayfirst=True, errors="coerce"))
    return pd.DataFrame({
        "annee": pd.to_numeric(t[col("annee")], errors="coerce") if col("annee") else d.dt.year,
        "numero": t[col("numero")] if col("numero") else None,
        "code_insee": t[col("code_insee", "insee")].astype(str).str.strip().str.zfill(5),
        "commune": t[col("nom_de_la_commune", "commune")] if col("nom_de_la_commune", "commune") else None,
        "date": d.dt.strftime("%Y-%m-%d %H:%M"),
        "surface_ha": hectares(col("surface_parcourue", "surface_totale", "surface")),
        "surface_foret_ha": hectares(col("surface_foret")),
        "cause": t[col("nature")] if col("nature") else None})


def cmd_bdiff(args):
    import geopandas as gpd
    _, geom = lire_zone(args.zone)
    annees = sorted({int(a) for a in re.split(r"[,; ]+", args.annees.strip()) if a})
    emprise = geom.buffer(args.tampon) if args.tampon > 0 else geom
    try:
        objets, _ = wfs_dalle(args.wfs, args.couche_communes, list(emprise.bounds), 1000, essais=3)
    except RuntimeError as e:
        sys.exit(f"Communes de la zone non obtenues : {e}")
    if not objets:
        sys.exit("Aucune commune trouvée sur la zone.")
    com = gpd.GeoDataFrame.from_features(objets, crs="EPSG:2154")
    bas = {c.lower(): c for c in com.columns}
    c_insee = next((bas[k] for k in ("insee_com", "code_insee") if k in bas), None) or next(
        (v for k, v in bas.items() if "insee" in k and "arr" not in k), None)
    c_nom = next((bas[k] for k in ("nom_officiel", "nom", "nom_com") if k in bas), None)
    if c_insee is None:
        sys.exit(f"Colonne du code INSEE introuvable dans la couche des communes ({', '.join(bas)}).")
    com = com[com.intersects(emprise)]
    com = com.assign(code_insee=com[c_insee].astype(str).str.zfill(5), nom=com[c_nom] if c_nom else None)
    cache = Path(args.cache)
    cache.mkdir(parents=True, exist_ok=True)
    morceaux = []
    if args.fichier:
        for f in args.fichier:
            morceaux.append(lire_bdiff_csv(Path(f).read_bytes()))
    else:
        for a in annees:
            f = cache / f"bdiff_{a}.csv"
            if not f.exists():
                try:
                    f.write_bytes(bdiff_export(args.url, a))
                except (RuntimeError, urllib.error.URLError, OSError, ValueError) as e:
                    info(f"BDIFF {a} : non obtenue ({e}). La BDIFF ne diffuse pas l'année en cours de saisie ; "
                         "un export fait à la main sur le portail se donne par BDIFF_CSV=...")
                    continue
            morceaux.append(lire_bdiff_csv(f.read_bytes()))
    sortie = Path(args.sortie)
    if sortie.exists():
        sortie.unlink()
    if not morceaux:
        return
    t = pd.concat(morceaux, ignore_index=True)
    t = t[t["annee"].isin(annees) & t["code_insee"].isin(set(com["code_insee"]))].drop_duplicates(["annee", "numero"])
    if t.empty:
        info(f"BDIFF : aucun incendie déclaré en {annees[0]}-{annees[-1]} dans les {len(com)} commune(s) de la zone.")
        return
    geo = com.dissolve(by="code_insee").geometry
    g = gpd.GeoDataFrame(t.assign(source=BDIFF_SOURCE, annee=t["annee"].astype(int)),
                         geometry=[geo[c] for c in t["code_insee"]], crs="EPSG:2154")
    g["commune"] = g["commune"].fillna(g["code_insee"].map(com.drop_duplicates("code_insee").set_index("code_insee")["nom"]))
    sortie.parent.mkdir(parents=True, exist_ok=True)
    g.sort_values("date").to_file(sortie, driver="GPKG", layer="bdiff")
    info(f"BDIFF : {len(g)} incendie(s) déclaré(s) dans les communes de la zone, écrit(s) dans {sortie}")
    for x in g.sort_values("date").itertuples():
        info(f"  {x.date}  {x.commune}  {x.surface_ha:g} ha dont {x.surface_foret_ha:g} ha de forêt  (fiche {x.annee}-{x.numero})")


# --------------------------------------------------------------------------
# Lecture des embeddings sur une grille Lambert-93 commune à toutes les années
# --------------------------------------------------------------------------

def grille(emprise):
    from affine import Affine
    x0 = math.floor(emprise[0] / PAS) * PAS
    y1 = math.ceil(emprise[3] / PAS) * PAS
    larg = int(math.ceil((emprise[2] - x0) / PAS))
    haut = int(math.ceil((y1 - emprise[1]) / PAS))
    return Affine(PAS, 0, x0, 0, -PAS, y1), haut, larg


def echantillonner(annee, index, base, manifeste, cache, tr, haut, larg):
    """Embeddings de l'année au centre de chaque pixel de la grille : tableau (haut, larg, 64) en int8,
    gardé sur disque. Le pixel AlphaEarth pris est celui qui contient le centre : la même règle pour
    toutes les années, donc le même pixel d'origine d'une année à l'autre."""
    import rasterio
    from pyproj import Transformer
    from rasterio.windows import Window
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)
    signe = hashlib.md5(f"{tr.c}|{tr.f}|{haut}|{larg}|{annee}".encode()).hexdigest()[:10]
    f = cache / f"embeddings_{annee}_{signe}.npy"
    if f.exists():
        return np.load(f, mmap_mode="r")
    vers_geo = Transformer.from_crs("EPSG:2154", "EPSG:4326", always_xy=True)
    xs = [tr.c, tr.c + larg * PAS, tr.c, tr.c + larg * PAS]
    ys = [tr.f, tr.f, tr.f - haut * PAS, tr.f - haut * PAS]
    lon, lat = vers_geo.transform(xs, ys)
    cand = index[(index["annee"] == annee) & (index["wgs84_east"] >= min(lon)) & (index["wgs84_west"] <= max(lon)) &
                 (index["wgs84_north"] >= min(lat)) & (index["wgs84_south"] <= max(lat))]
    if cand.empty:
        return None
    index = resoudre_fichiers(index, list(cand.index), base, manifeste, cache)
    cand = index.loc[[i for i in cand.index if isinstance(index.at[i, "fichier"], str)]]
    # La zone UTM « naturelle » de la zone d'étude d'abord : les zones voisines se recouvrent.
    nat = int(math.floor((sum(lon) / 4 + 180.0) / 6.0) + 1)
    cand = cand.iloc[np.argsort([0 if z == nat else 1 for z in cand["zone"]], kind="stable")]
    tmp = f.with_suffix(".part.npy")
    mm = np.lib.format.open_memmap(tmp, mode="w+", dtype=np.int8, shape=(haut, larg, 64))
    mm[:] = NODATA
    xc = tr.c + (np.arange(larg) + 0.5) * PAS
    for _, t in cand.iterrows():
        vers = Transformer.from_crs("EPSG:2154", t["crs"], always_xy=True)
        with rasterio.open(t["fichier"]) as ds:
            inv = ~ds.transform
            nodata = NODATA if ds.nodata is None else ds.nodata
            for r0 in range(0, haut, BLOC):
                r1 = min(r0 + BLOC, haut)
                yc = tr.f - (np.arange(r0, r1) + 0.5) * PAS
                X, Y = np.meshgrid(xc, yc)
                x, y = vers.transform(X.ravel(), Y.ravel())
                col = np.floor(inv.a * x + inv.b * y + inv.c).astype(np.int64).reshape(X.shape)
                lig = np.floor(inv.d * x + inv.e * y + inv.f).astype(np.int64).reshape(X.shape)
                bon = (col >= 0) & (col < ds.width) & (lig >= 0) & (lig < ds.height) & (mm[r0:r1, :, 0] == NODATA)
                if not bon.any():
                    continue
                c0, c1, l0, l1 = col[bon].min(), col[bon].max(), lig[bon].min(), lig[bon].max()
                bloc = ds.read(window=Window(int(c0), int(l0), int(c1 - c0 + 1), int(l1 - l0 + 1)))
                v = bloc[:, lig[bon] - l0, col[bon] - c0].T                    # (n, 64)
                v[(v == nodata).any(axis=1)] = NODATA
                vue = mm[r0:r1]
                vue[bon] = v
    mm.flush()
    del mm
    tmp.replace(f)
    return np.load(f, mmap_mode="r")


def unitaires(bloc):
    """int8 -> vecteurs unitaires en float32 (la quantification laisse la norme à quelques millièmes de 1)."""
    e = dequantifier(bloc)
    n = np.linalg.norm(e, axis=1, keepdims=True)
    return e / np.maximum(n, 1e-6)


def distance_cosinus(a, b):
    """1 - cosinus entre deux années, pixel par pixel ; NaN sans donnée."""
    haut, larg = a.shape[:2]
    d = np.full((haut, larg), np.nan, np.float32)
    for r0 in range(0, haut, BLOC):
        ba, bb = np.asarray(a[r0:r0 + BLOC]), np.asarray(b[r0:r0 + BLOC])
        ok = (ba[..., 0] != NODATA) & (bb[..., 0] != NODATA)
        if ok.any():
            vue = d[r0:r0 + BLOC]
            vue[ok] = np.clip(1.0 - (unitaires(ba[ok]) * unitaires(bb[ok])).sum(axis=1), 0.0, 2.0)
    return d


def moyenne_vecteurs(tab, masque):
    """Moyenne des vecteurs unitaires des pixels du masque (None s'il n'y en a pas)."""
    s, n = np.zeros(64, np.float64), 0
    for r0 in range(0, tab.shape[0], BLOC):
        m = masque[r0:r0 + BLOC]
        if m.any():
            bloc = np.asarray(tab[r0:r0 + BLOC])[m]
            bloc = bloc[bloc[:, 0] != NODATA]
            s += unitaires(bloc).sum(axis=0, dtype=np.float64)
            n += len(bloc)
    return (s / n, n) if n else (None, 0)


def ecarts_par_tache(a, b, etiq, n):
    """Moyenne, par tache, du déplacement du vecteur entre les deux années : tableau (n + 1, 64)."""
    s = np.zeros((n + 1, 64), np.float64)
    for r0 in range(0, a.shape[0], BLOC):
        e = etiq[r0:r0 + BLOC]
        m = e > 0
        if m.any():
            dif = unitaires(np.asarray(b[r0:r0 + BLOC])[m]) - unitaires(np.asarray(a[r0:r0 + BLOC])[m])
            np.add.at(s, e[m], dif)
    return s


def cosinus(u, v):
    if u is None or v is None:
        return float("nan")
    nu, nv = np.linalg.norm(u), np.linalg.norm(v)
    return float(u @ v / (nu * nv)) if nu > 0 and nv > 0 else float("nan")


def seuil_sur_reference(d, positifs, negatifs):
    """Seuil qui sépare le mieux les pixels d'un feu de référence des autres pixels de forêt
    (maximum de : part du feu détectée - part du reste détectée à tort)."""
    p, n = d[positifs], d[negatifs]
    p, n = p[np.isfinite(p)], n[np.isfinite(n)]
    if len(p) < 30 or len(n) < 30:
        return None
    cand = np.unique(np.quantile(np.concatenate([p, n]), np.linspace(0.01, 0.99, 197)))
    vp = np.array([(p >= s).mean() for s in cand])
    fp = np.array([(n >= s).mean() for s in cand])
    k = int(np.argmax(vp - fp))
    return {"seuil": float(cand[k]), "part_feu_detectee": float(vp[k]), "part_reste_detectee": float(fp[k]),
            "separe": bool(vp[k] - fp[k] >= 0.3)}


def style_score(maxi):
    rampe = ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]
    lignes = ["<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'>",
              '<qgis version="3.28.0" styleCategories="Symbology">', " <pipe>",
              f'  <rasterrenderer type="singlebandpseudocolor" band="1" opacity="1" alphaBand="-1" '
              f'classificationMin="0" classificationMax="{maxi:.4f}">', "   <rastershader>",
              f'    <colorrampshader colorRampType="INTERPOLATED" classificationMode="1" clip="0" '
              f'minimumValue="0" maximumValue="{maxi:.4f}">']
    lignes += [f'     <item value="{maxi * i / 5:.4f}" color="{c}" alpha="255" label="{maxi * i / 5:.3f}"/>'
               for i, c in enumerate(rampe)]
    lignes += ["    </colorrampshader>", "   </rastershader>", "  </rasterrenderer>", " </pipe>", "</qgis>", ""]
    return "\n".join(lignes)


# --------------------------------------------------------------------------
# Détection
# --------------------------------------------------------------------------

def lire_references(chemins, emprise, source_defaut):
    """Réunit des couches de contours (feux ou coupes) en Lambert-93, limitées à l'emprise."""
    import geopandas as gpd
    from shapely.geometry import box
    morceaux = []
    for c in chemins:
        if not c or not Path(c).exists():
            continue
        g = gpd.read_file(c)
        if g.empty:
            continue
        g = (g.set_crs("EPSG:2154") if g.crs is None else g).to_crs("EPSG:2154")
        g = g[g.geometry.notna() & ~g.geometry.is_empty & g.intersects(box(*emprise))].copy()
        g["geometry"] = g.geometry.make_valid()
        bas = {str(k).lower(): k for k in g.columns}
        cd = next((bas[k] for k in ("debut", "firedate", "date", "date_feu", "date_coupe") if k in bas), None)
        if "annee" not in bas:
            g["annee"] = [annee_de(v) for v in g[cd]] if cd else None
        if "debut" not in g.columns and cd:
            g["debut"] = g[cd].astype(str)
        for nom in ("id_feu", "debut", "commune", "surface_source_ha", "source"):
            if nom not in g.columns:
                g[nom] = (source_defaut or Path(c).name) if nom == "source" else None
        morceaux.append(g[["id_feu", "debut", "commune", "surface_source_ha", "annee", "source", "geometry"]])
    if not morceaux:
        return None
    return gpd.GeoDataFrame(pd.concat(morceaux, ignore_index=True), geometry="geometry", crs="EPSG:2154")


def cmd_detecter(args):
    import geopandas as gpd
    import rasterio
    from rasterio import features
    from scipy import ndimage
    from shapely.geometry import shape
    annees = sorted({int(a) for a in re.split(r"[,; ]+", args.annees.strip()) if a})
    if len(annees) < 2:
        sys.exit("--annees attend au moins deux années, par exemple 2024,2025")
    index = lire_index(args.index, args.base, args.colonne_chemin)
    dispo = sorted(int(a) for a in index["annee"].unique())
    manque = [a for a in annees if a not in dispo]
    if manque:
        sys.exit(f"AlphaEarth n'a pas (encore) l'année {', '.join(map(str, manque))} dans cet index "
                 f"(années présentes : {dispo[0]} à {dispo[-1]}). Une année est publiée après sa fin, en général "
                 "au printemps suivant : supprimez alors l'index téléchargé et relancez.")
    zone, geom = lire_zone(args.zone)
    tr, haut, larg = grille(geom.bounds)
    emprise = (tr.c, tr.f - haut * PAS, tr.c + larg * PAS, tr.f)
    sortie = Path(args.sortie)
    sortie.mkdir(parents=True, exist_ok=True)
    info(f"Grille Lambert-93 de {larg} x {haut} pixels de 10 m ; années {annees}")

    dans_zone = ~features.geometry_mask([geom], out_shape=(haut, larg), transform=tr)
    if args.masque:
        foret = lire_masque_foret(args.masque, args.codes_exclus).to_crs("EPSG:2154")
        if foret.empty:
            sys.exit("Le masque forêt est vide.")
        en_foret = ~features.geometry_mask(list(foret.geometry), out_shape=(haut, larg), transform=tr)
    else:
        info("Pas de masque forêt : toute la zone est analysée, cultures et vignes comprises.")
        en_foret = np.ones((haut, larg), bool)
    etude = dans_zone & en_foret
    if not etude.any():
        sys.exit("Aucun pixel de forêt dans la zone.")

    emb = {}
    for a in annees:
        info(f"Lecture des embeddings {a}")
        emb[a] = echantillonner(a, index, args.base, args.manifeste, sortie / "cache", tr, haut, larg)
        if emb[a] is None:
            sys.exit(f"Aucune tuile AlphaEarth {a} sur la zone.")

    feux = lire_references([args.feux] + list(args.feux_perso or []), emprise, None)
    coupes = lire_references(list(args.coupes or []), emprise, "référence de coupes")
    bdiff = None
    if args.bdiff and Path(args.bdiff).exists():
        bdiff = gpd.read_file(args.bdiff).to_crs("EPSG:2154")
    ras_coupes = None
    if coupes is not None and len(coupes):
        ras_coupes = features.rasterize(((g, 1) for g in coupes.geometry), out_shape=(haut, larg), transform=tr,
                                        fill=0, dtype="uint8").astype(bool)

    profil = dict(driver="GTiff", height=haut, width=larg, count=1, dtype="float32", crs="EPSG:2154",
                  transform=tr, compress="deflate", tiled=True, nodata=-1.0)
    px_min = max(1, int(math.ceil(args.surface_min * 1e4 / (PAS * PAS))))
    resume = {"annees": annees, "zone": Path(args.zone).name, "date_calcul": datetime.date.today().isoformat(),
              "surface_foret_ha": round(float(etude.sum()) * PAS * PAS / 1e4, 2), "masque_foret": bool(args.masque),
              "masque": str(Path(args.masque).resolve()) if args.masque else None, "codes_exclus": args.codes_exclus,
              "surface_min_ha": args.surface_min, "seuil_demande": args.seuil, "seuil_z": args.seuil_z,
              "seuil_axe": args.seuil_axe, "paires": []}
    tous = []
    for i in range(len(annees) - 1):
        a, b = annees[i], annees[i + 1]
        d = distance_cosinus(emb[a], emb[b])
        valide = etude & np.isfinite(d)
        if not valide.any():
            info(f"{a} -> {b} : aucun pixel valide.")
            continue
        med = float(np.median(d[valide]))
        mad = float(np.median(np.abs(d[valide] - med))) * 1.4826
        mad = max(mad, 1e-6)
        seuil_z = med + args.seuil_z * mad

        # Feux de référence de la paire : ceux de l'année d'arrivée (visibles tout de suite) et ceux de
        # l'année de départ (un feu de fin d'année pèse surtout sur l'année suivante).
        ras_feux, feux_p = np.zeros((haut, larg), np.int32), None
        if feux is not None:
            feux_p = feux[feux["annee"].isin([a, b]) | feux["annee"].isna()].reset_index(drop=True)
            if len(feux_p):
                ras_feux = features.rasterize(((g, k + 1) for k, g in enumerate(feux_p.geometry)),
                                              out_shape=(haut, larg), transform=tr, fill=0, dtype="int32")
        bdiff_p = bdiff[bdiff["annee"].isin([a, b])].reset_index(drop=True) if bdiff is not None else None
        cal = None
        if feux_p is not None and len(feux_p):
            du_b = np.isin(ras_feux, 1 + np.flatnonzero((feux_p["annee"] == b).to_numpy()))
            loin = ndimage.binary_dilation(ras_feux > 0, iterations=10)
            cal = seuil_sur_reference(d, valide & du_b, valide & ~loin)
        if args.seuil == "z":
            seuil, origine = seuil_z, f"médiane + {args.seuil_z:g} écarts robustes des pixels de forêt"
        elif args.seuil == "feu":
            if cal is None or not cal["separe"]:
                seuil, origine = seuil_z, (f"médiane + {args.seuil_z:g} écarts robustes (" + (
                    f"pas de feu de référence en {b} pour régler le seuil)" if cal is None else
                    f"le feu de référence de {b} ne se distingue pas assez du reste pour régler le seuil)"))
            else:
                seuil, origine = cal["seuil"], f"réglé sur le feu de référence de {b}"
        else:
            seuil, origine = float(args.seuil), "fixé à la main"

        # Repère de direction : du vecteur moyen de la forêt vers celui des surfaces non forestières.
        m_foret, _ = moyenne_vecteurs(emb[a], etude)
        m_hors, n_hors = moyenne_vecteurs(emb[a], ~en_foret)
        axe = (m_hors - m_foret) if (m_hors is not None and n_hors >= 200 and args.masque) else None
        detecte = valide & (d >= seuil)
        etiq, n = ndimage.label(detecte, structure=np.ones((3, 3), int))
        if n:
            tailles = np.bincount(etiq.ravel(), minlength=n + 1)
            garde = tailles >= px_min
            garde[0] = False
            etiq = np.where(garde[etiq], etiq, 0)
            _, inv = np.unique(etiq, return_inverse=True)
            etiq = inv.reshape(etiq.shape).astype(np.int32)
            n = int(etiq.max())
        if axe is None:
            info(f"  {a} -> {b} : trop peu de pixels hors forêt dans l'emprise pour repérer la direction « non-forêt » : "
                 "les taches hors feu sont classées « autre changement ». Élargissez la zone pour y inclure des "
                 "cultures ou des prés.")
        info(f"{a} -> {b} : distance médiane en forêt {med:.4f}, écart robuste {mad:.4f}, seuil {seuil:.4f} "
             f"({origine}) ; {n} tache(s) d'au moins {args.surface_min:g} ha, "
             f"{(etiq > 0).sum() * PAS * PAS / 1e4:.1f} ha")

        nom_tif = f"changement_{a}_{b}_l93.tif"
        with rasterio.open(sortie / nom_tif, "w", **profil) as dst:
            dst.write(np.where(np.isfinite(d), d, -1.0).astype(np.float32), 1)
            dst.update_tags(ATTRIBUTION=ATTRIBUTION, CONTENU=f"distance cosinus des embeddings AlphaEarth {a} et {b}",
                            SEUIL=f"{seuil:.5f}", DATE_CALCUL=resume["date_calcul"])
        (sortie / nom_tif).with_suffix(".qml").write_text(style_score(max(2 * seuil, 0.05)), encoding="utf-8")

        # Second repère : le déplacement moyen des pixels du feu de référence.
        sign_feu = None
        if cal is not None and cal["separe"]:
            du_b = np.isin(ras_feux, 1 + np.flatnonzero((feux_p["annee"] == b).to_numpy()))
            mb, nb = moyenne_vecteurs(emb[b], valide & du_b & (d >= seuil))
            ma, _ = moyenne_vecteurs(emb[a], valide & du_b & (d >= seuil))
            sign_feu = (mb - ma) if nb >= 30 else None

        # Persistance : la même tache reste-t-elle changée l'année d'après ?
        z_suite, d2 = None, None
        if i + 2 < len(annees):
            d2 = distance_cosinus(emb[a], emb[annees[i + 2]])
            v2 = etude & np.isfinite(d2)
            if v2.any():
                m2 = float(np.median(d2[v2]))
                s2 = max(float(np.median(np.abs(d2[v2] - m2))) * 1.4826, 1e-6)
                z_suite = (d2 - m2) / s2

        lignes = []
        if n:
            ecarts = ecarts_par_tache(emb[a], emb[b], etiq, n)
            compte = np.bincount(etiq.ravel(), minlength=n + 1).astype(float)
            s_d = np.bincount(etiq.ravel(), weights=np.nan_to_num(d).ravel(), minlength=n + 1)
            for geo, val in features.shapes(etiq, mask=etiq > 0, connectivity=8, transform=tr):
                k = int(val)
                lignes.append({"tache": k, "geometry": shape(geo)})
            poly = gpd.GeoDataFrame(lignes, geometry="geometry", crs="EPSG:2154").dissolve(by="tache").reset_index()
            rec = []
            for k in poly["tache"]:
                m = etiq == k
                dans = np.bincount(ras_feux[m], minlength=(len(feux_p) if feux_p is not None else 0) + 1)
                part_feu, kf = (0.0, None)
                if dans[1:].sum() > 0:
                    kf = int(dans[1:].argmax())
                    part_feu = float(dans[1:].sum() / m.sum())
                part_coupe = float(ras_coupes[m].mean()) if ras_coupes is not None else float("nan")
                vers = cosinus(ecarts[k], axe)
                comme_feu = cosinus(ecarts[k], sign_feu)
                if part_feu >= 0.5:
                    t = 0
                elif ras_coupes is not None and part_coupe >= 0.5:
                    t = 1
                elif axe is not None and vers >= args.seuil_axe:
                    t = 2
                else:
                    t = 3                 # sans repère de direction, rien ne permet de parler de coupe
                dm = s_d[k] / compte[k]
                r = {"annee_avant": a, "annee_apres": b, "nature": TYPES[t], "surface_ha": round(compte[k] * PAS * PAS / 1e4, 2),
                     "distance_moyenne": round(float(dm), 4), "ecart_z": round(float((dm - med) / mad), 1),
                     "vers_non_foret": None if math.isnan(vers) else round(vers, 2),
                     "ressemblance_feu": None if math.isnan(comme_feu) else round(comme_feu, 2),
                     "part_dans_feu_pct": round(100 * part_feu), "part_dans_coupe_ref_pct":
                         None if math.isnan(part_coupe) else round(100 * part_coupe),
                     "persistant": None if z_suite is None else bool(np.nanmean(z_suite[m]) >= args.seuil_z),
                     "id_feu": None, "date_feu": None, "commune_feu": None, "source_feu": None}
                if kf is not None and part_feu >= 0.5:
                    fr_ = feux_p.iloc[kf]
                    r.update(id_feu=None if pd.isna(fr_["id_feu"]) else str(fr_["id_feu"]),
                             date_feu=None if pd.isna(fr_["debut"]) else str(fr_["debut"])[:16],
                             commune_feu=None if pd.isna(fr_["commune"]) else str(fr_["commune"]),
                             source_feu=str(fr_["source"]))
                rec.append(r)
            poly = gpd.GeoDataFrame(pd.DataFrame(rec), geometry=list(poly.geometry), crs="EPSG:2154")
            poly = poly.sort_values("surface_ha", ascending=False).reset_index(drop=True)
            poly.insert(0, "numero", [f"{b}-{j + 1:03d}" for j in range(len(poly))])
            # BDIFF : un incendie déclaré n'est localisé qu'à la commune. Les taches de la commune, hors feu
            # et hors coupe connus, lui sont rattachées quand leur surface s'accorde avec la surface déclarée.
            poly["bdiff_commune"] = None
            if bdiff_p is not None and len(bdiff_p):
                libre = ~poly["nature"].isin([TYPES[0], TYPES[1]])
                for x in bdiff_p.sort_values("surface_ha", ascending=False).itertuples():
                    dans = poly.intersects(x.geometry).to_numpy()
                    texte = f"{x.date} : {x.surface_ha:g} ha (fiche {x.annee}-{x.numero})"
                    for j in np.flatnonzero(dans):
                        poly.at[j, "bdiff_commune"] = "; ".join(v for v in (poly.at[j, "bdiff_commune"], texte) if v)
                    cand = np.flatnonzero(dans & libre.to_numpy())
                    if not len(cand) or not x.surface_ha or x.surface_ha < args.surface_min:
                        continue
                    # La tache dont la surface est la plus proche de la surface déclarée, puis ses voisines
                    # (à moins de 300 m) tant que leur ajout rapproche le total de cette surface.
                    ecart = lambda v: abs(math.log(max(v, 1e-9) / x.surface_ha))  # noqa: E731
                    ordre = sorted(cand, key=lambda j: ecart(poly.at[j, "surface_ha"]))
                    choix, total = [], 0.0
                    if ecart(poly.at[ordre[0], "surface_ha"]) <= math.log(3):
                        choix, total = [ordre[0]], float(poly.at[ordre[0], "surface_ha"])
                        ensemble = poly.geometry.iloc[ordre[0]]
                        for j in sorted(ordre[1:], key=lambda j: -poly.at[j, "surface_ha"]):
                            if (poly.geometry.iloc[j].distance(ensemble) <= 300.0
                                    and ecart(total + poly.at[j, "surface_ha"]) < ecart(total)):
                                choix.append(j)
                                total += float(poly.at[j, "surface_ha"])
                                ensemble = ensemble.union(poly.geometry.iloc[j])
                    for j in choix:
                        poly.at[j, "nature"] = TYPES[4]
                        poly.at[j, "date_feu"], poly.at[j, "commune_feu"] = x.date, x.commune
                        poly.at[j, "id_feu"], poly.at[j, "source_feu"] = f"{x.annee}-{x.numero}", BDIFF_SOURCE
                        libre.iloc[j] = False
            f_gpkg = sortie / f"perturbations_{a}_{b}.gpkg"
            if f_gpkg.exists():
                f_gpkg.unlink()
            poly.to_file(f_gpkg, driver="GPKG", layer="perturbations")
            f_gpkg.with_suffix(".qml").write_text(style_qgis_vecteur({v: k for k, v in RANG_NATURE.items()}, "nature"), encoding="utf-8")
            tous.append(poly)

        # Bilan sur chaque feu de référence de la paire.
        bilan_feux = []
        if feux_p is not None:
            for k, fr_ in feux_p.iterrows():
                m_tout = (ras_feux == k + 1) & dans_zone & np.isfinite(d)
                m = m_tout & etude
                if not m_tout.any():
                    continue
                if m.sum() < 0.5 * m_tout.sum():
                    info(f"  feu {fr_['commune'] or fr_['id_feu']} : {100 * m.sum() / m_tout.sum():.0f} % seulement du contour "
                         "est dans le masque forêt (landes, pelouses ou cultures pour le reste). Pour tout analyser : "
                         "CODES_EXCLUS=AUCUN, ou MASQUE_FORET=non.")
                if not m.any():
                    continue
                q = np.quantile(d[m], [0.25, 0.5, 0.75])
                suite = {}
                if d2 is not None and np.isfinite(d2[m]).any():
                    suite = {"annee_suivante": annees[i + 2],
                             "distance_mediane_annee_suivante": round(float(np.nanmedian(d2[m])), 4),
                             "part_changee_annee_suivante": round(float(np.nanmean(z_suite[m] >= args.seuil_z)), 3)}
                bilan_feux.append({
                    "contour_dans_zone_ha": round(float(m_tout.sum()) * PAS * PAS / 1e4, 2),
                    "quartiles_dans_contour": [round(float(v), 4) for v in q],
                    "part_au_dessus_du_seuil": round(float((d[m] >= seuil).mean()), 3), **suite,
                    "id_feu": None if pd.isna(fr_["id_feu"]) else str(fr_["id_feu"]),
                    "debut": None if pd.isna(fr_["debut"]) else str(fr_["debut"])[:16],
                    "commune": None if pd.isna(fr_["commune"]) else str(fr_["commune"]),
                    "annee": None if pd.isna(fr_["annee"]) else int(fr_["annee"]), "source": str(fr_["source"]),
                    "surface_source_ha": None if pd.isna(fr_["surface_source_ha"]) else float(fr_["surface_source_ha"]),
                    "foret_dans_contour_ha": round(float(m.sum()) * PAS * PAS / 1e4, 2),
                    "detecte_dans_contour_ha": round(float((m & (etiq > 0)).sum()) * PAS * PAS / 1e4, 2),
                    "distance_mediane_dans_contour": round(float(np.median(d[m])), 4)})
        bilan_bdiff = []
        if bdiff_p is not None:
            for x in bdiff_p.sort_values("date").itertuples():
                lies = (list(poly.loc[poly["id_feu"] == f"{x.annee}-{x.numero}", "numero"]) if n else [])
                eff = (list(poly.loc[(poly["nature"] == TYPES[0]) & poly.intersects(x.geometry)
                                     & (poly["date_feu"].astype(str).str[:4] == str(x.annee)), "numero"]) if n else [])
                bilan_bdiff.append({"fiche": f"{x.annee}-{x.numero}", "date": x.date, "commune": x.commune,
                                    "surface_ha": None if pd.isna(x.surface_ha) else float(x.surface_ha),
                                    "surface_foret_ha": None if pd.isna(x.surface_foret_ha) else float(x.surface_foret_ha),
                                    "taches_rattachees": lies, "taches_feu_avec_contour": eff})
                info(f"  BDIFF {x.date} {x.commune} ({x.surface_ha:g} ha déclarés) : " + (
                    f"tache(s) rattachée(s) {', '.join(lies)}" if lies else
                    f"déjà couvert par un contour de feu ({', '.join(eff)})" if eff else
                    "aucune tache de la commune ne s'accorde avec la surface déclarée"))
        par_type = {}
        if n:
            par_type = {t: {"nombre": int((poly["nature"] == t).sum()),
                            "surface_ha": round(float(poly.loc[poly["nature"] == t, "surface_ha"].sum()), 2)}
                        for t in TYPES.values() if (poly["nature"] == t).any()}
        hors = valide & ~ndimage.binary_dilation(ras_feux > 0, iterations=10) if (ras_feux > 0).any() else valide
        cent = [round(float(v), 4) for v in np.quantile(d[hors], [0.5, 0.9, 0.95, 0.99])] if hors.any() else None
        resume["paires"].append({
            "avant": a, "apres": b, "distance_mediane_foret": round(med, 5), "ecart_robuste": round(mad, 5),
            "centiles_hors_feux_50_90_95_99": cent,
            "seuil": round(float(seuil), 5), "origine_seuil": origine, "seuil_z_equivalent": round(float(seuil_z), 5),
            "reglage_sur_feu": cal, "taches": n, "surface_detectee_ha": round(float((etiq > 0).sum()) * PAS * PAS / 1e4, 2),
            "par_type": par_type, "feux": bilan_feux, "bdiff": bilan_bdiff, "axe_non_foret": axe is not None,
            "signature_feu": sign_feu is not None, "raster": nom_tif,
            "polygones": f"perturbations_{a}_{b}.gpkg" if n else None})
        if cent:
            info(f"  forêt hors contours de feux : médiane {cent[0]:.4f}, 90e centile {cent[1]:.4f}, "
                 f"95e {cent[2]:.4f}, 99e {cent[3]:.4f}")
        for bf in bilan_feux:
            qd = bf["quartiles_dans_contour"]
            info(f"  feu {bf['commune'] or bf['id_feu']} ({bf['debut']}) : {bf['detecte_dans_contour_ha']:g} ha détectés "
                 f"sur {bf['foret_dans_contour_ha']:g} ha analysés dans le contour ; distance dans le contour : "
                 f"médiane {qd[1]:.4f} (quartiles {qd[0]:.4f} à {qd[2]:.4f}), "
                 f"{100 * bf['part_au_dessus_du_seuil']:.0f} % des pixels au-dessus du seuil")
            if "annee_suivante" in bf:
                info(f"    en comparant {a} à {bf['annee_suivante']} : distance médiane {bf['distance_mediane_annee_suivante']:.4f}, "
                     f"{100 * bf['part_changee_annee_suivante']:.0f} % des pixels encore changés")
        if cal and cal["separe"]:
            info(f"  seuil qui sépare le mieux le feu de {b} du reste : {cal['seuil']:.4f} "
                 f"({100 * cal['part_feu_detectee']:.0f} % du feu, {100 * cal['part_reste_detectee']:.1f} % du reste)")
        elif cal:
            info(f"  le feu de {b} ne se distingue pas du reste de la forêt entre {a} et {b} : aucun seuil ne le sépare "
                 f"(au mieux {100 * cal['part_feu_detectee']:.0f} % du feu pour {100 * cal['part_reste_detectee']:.0f} % du reste).")
    if feux is not None and len(feux):
        f_feux = sortie / "feux_reference.gpkg"
        if f_feux.exists():
            f_feux.unlink()
        feux.to_file(f_feux, driver="GPKG", layer="feux")
    (sortie / "perturbations.json").write_text(json.dumps(resume, ensure_ascii=False, indent=2), encoding="utf-8")
    info(f"Écrit dans {sortie} : rasters changement_*_l93.tif, polygones perturbations_*.gpkg, perturbations.json")


# --------------------------------------------------------------------------
# Rapport PDF
# --------------------------------------------------------------------------

def cmd_rapport(args):
    import geopandas as gpd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import rasterio
    from reportlab.platypus import PageBreak, Paragraph, Spacer
    import rapport_ugf as U
    from rapport_pdf import ENCRE, RAMPE, ST, fr, polices
    from xml.sax.saxutils import escape
    polices()
    dossier = Path(args.dossier)
    f_json = dossier / "perturbations.json"
    if not f_json.exists():
        sys.exit(f"{f_json} absent : lancez d'abord la détection.")
    res = json.loads(f_json.read_text(encoding="utf-8"))
    zone, geom_zone = lire_zone(args.zone)
    f_feux = dossier / "feux_reference.gpkg"
    feux = gpd.read_file(f_feux) if f_feux.exists() else None
    ORANGE = "#f47230"
    tmp = Path(tempfile.mkdtemp(prefix="perturbations_"))
    cache = Path(args.cache) if args.cache else dossier / "cache_ign"
    cache.mkdir(parents=True, exist_ok=True)

    def jour_fr(iso):
        m = re.match(r"(\d{4})-(\d{2})-(\d{2})", str(iso))
        return f"{m.group(3)}/{m.group(2)}/{m.group(1)}" if m else str(iso)

    def tracer_feux(ax, annees_utiles, lw=1.1):
        if feux is not None and len(feux):
            sel = feux[feux["annee"].isin(annees_utiles) | feux["annee"].isna()]
            if len(sel):
                sel.boundary.plot(ax=ax, color="white", linewidth=lw + 1.2)
                sel.boundary.plot(ax=ax, color=ORANGE, linewidth=lw, linestyle=(0, (4, 2)))

    # ---- Vue d'ensemble par paire d'années ---------------------------------------
    histoire = [Paragraph(f"Perturbations en forêt - {escape(Path(args.zone).stem)}, "
                          f"{res['annees'][0]} à {res['annees'][-1]}", ST["titre"]),
                Paragraph("Coupes rases et feux repérés par le déplacement des embeddings AlphaEarth d'une année "
                          "à la suivante.", ST["sous"])]
    params = [("Zone", f"{escape(res['zone'])} · {fr(res['surface_foret_ha'], 1)} ha "
                       + ("de forêt analysés (masque BD Forêt V2)" if res["masque_foret"] else "analysés, sans masque forêt")),
              ("Années comparées", " ; ".join(f"{p['avant']} → {p['apres']}" for p in res["paires"]) or "aucune"),
              ("Score", "distance cosinus entre les vecteurs AlphaEarth de deux années (0 = inchangé)"),
              ("Surface minimale", f"{fr(res['surface_min_ha'], 2)} ha"),
              ("Feux de référence", (f"{len(feux)} contour(s) : " + escape(", ".join(sorted(set(feux['source'].astype(str))))))
               if feux is not None and len(feux) else "aucun contour sur la zone"),
              ("Calcul du", jour_fr(res["date_calcul"]))]
    histoire += [U.table_cles(params, U.LARG * 0.74, part=0.24), Spacer(1, 8), Paragraph("Bilan par paire d'années", ST["h1"])]
    lignes = []
    for p in res["paires"]:
        t = p["par_type"]
        lignes.append([f"{p['avant']} → {p['apres']}", fr(p["distance_mediane_foret"], 3), fr(p["seuil"], 3),
                       str(p["taches"]), fr(p["surface_detectee_ha"], 1)]
                      + [fr(t[k]["surface_ha"], 1) if k in t else "-" for k in TYPES.values()])
    histoire.append(U.table(["Années", "Distance médiane en forêt", "Seuil", "Taches", "Surface (ha)"]
                            + [f"{k} (ha)" for k in TYPES.values()], lignes,
                            [U.LARG * v for v in (0.10, 0.12, 0.07, 0.07, 0.09)] + [U.LARG * 0.55 / len(TYPES)] * len(TYPES)))
    lf = []
    for p in res["paires"]:
        for f_ in p["feux"]:
            part = 100 * f_["detecte_dans_contour_ha"] / f_["foret_dans_contour_ha"] if f_["foret_dans_contour_ha"] else float("nan")
            lf.append([f"{f_['commune'] or f_['id_feu'] or '-'}", jour_fr(f_["debut"]) if f_["debut"] else "-",
                       fr(f_["surface_source_ha"], 0) if f_["surface_source_ha"] is not None else "-",
                       f"{p['avant']} → {p['apres']}", fr(f_["foret_dans_contour_ha"], 1),
                       fr(f_["detecte_dans_contour_ha"], 1), f"{fr(part, 0)}\u00a0%", fr(f_["distance_mediane_dans_contour"], 3),
                       (f"{fr(f_['distance_mediane_annee_suivante'], 3)} ({fr(100 * f_['part_changee_annee_suivante'], 0)}\u00a0%)"
                        if "annee_suivante" in f_ else "-")])
    if lf:
        histoire += [Paragraph("Feux de référence", ST["h1"]),
                     U.table(["Feu", "Début", "Surface du contour (ha)", "Années", "Analysé dans le contour (ha)",
                              "Détecté (ha)", "Part", "Distance médiane", "Avec l'année d'après"], lf,
                             [U.LARG * v for v in (0.16, 0.09, 0.11, 0.10, 0.13, 0.09, 0.07, 0.10, 0.15)], gauche=(0, 1, 3)),
                     Paragraph("« Avec l'année d'après » : distance médiane dans le contour entre l'année d'avant le feu "
                               "et l'année qui le suit, et part des pixels encore changés. C'est la mesure de ce qui "
                               "reste du feu une fois l'année entière passée.", ST["note"])]
    lb = []
    for p in res["paires"]:
        for x in p.get("bdiff", []):
            lb.append([x["fiche"], jour_fr(x["date"]) + " " + str(x["date"])[11:16], x["commune"] or "-",
                       fr(x["surface_ha"], 1) if x["surface_ha"] is not None else "-",
                       fr(x["surface_foret_ha"], 1) if x["surface_foret_ha"] is not None else "-",
                       f"{p['avant']} → {p['apres']}",
                       ", ".join(x["taches_rattachees"]) or ("contour : " + ", ".join(x["taches_feu_avec_contour"])
                                                             if x["taches_feu_avec_contour"] else "aucune")])
    if lb:
        histoire += [Paragraph("Incendies déclarés dans la BDIFF", ST["h1"]),
                     U.table(["Fiche", "Alerte", "Commune", "Surface déclarée (ha)", "dont forêt (ha)", "Années",
                              "Taches rattachées"], lb,
                             [U.LARG * v for v in (0.10, 0.14, 0.20, 0.13, 0.11, 0.11, 0.21)], gauche=(0, 1, 2, 5, 6)),
                     Paragraph("La BDIFF ne localise un incendie qu'à la commune. Une tache lui est rattachée quand "
                               "elle est dans la commune, hors contour de feu et hors coupe connus, et que sa surface, "
                               "avec celle de ses voisines à moins de 300 m, s'accorde avec la surface déclarée (du tiers "
                               "au triple). C'est un indice, pas une "
                               "localisation : une coupe de même taille dans la même commune serait rattachée de la "
                               "même façon. L'année en cours de saisie n'est pas diffusée par la BDIFF.",
                               ST["note"])]
    notes = ["Un contour de feu est une surface parcourue : il contient des îlots non brûlés, et la part détectée "
             "n'atteint pas 100 %. Un feu d'été ne pèse que sur une partie de l'année : il ressort souvent mieux "
             "en comparant l'année d'avant à l'année d'après."]
    for p in res["paires"]:
        if p["reglage_sur_feu"] and not p["reglage_sur_feu"].get("separe", True):
            notes.append(f"{p['avant']} → {p['apres']} : le feu de référence ne se distingue pas du reste de la forêt "
                         "sur cette paire d'années ; voir la colonne « Avec l'année d'après ».")
        elif p["reglage_sur_feu"]:
            c = p["reglage_sur_feu"]
            notes.append(f"{p['avant']} → {p['apres']} : le seuil qui sépare le mieux le feu de référence du reste de la "
                         f"forêt est {fr(c['seuil'], 3)} ({fr(100 * c['part_feu_detectee'], 0)} % du feu, "
                         f"{fr(100 * c['part_reste_detectee'], 1)} % du reste) ; seuil appliqué : {fr(p['seuil'], 3)} "
                         f"({escape(p['origine_seuil'])}).")
    notes.append("« Coupe rase probable » : tache hors feu connu dont le vecteur s'est déplacé vers celui des surfaces "
                 "non forestières voisines. Ce classement n'est pas une preuve : chablis et dépérissement brutal "
                 "donnent le même signal.")
    histoire += [Spacer(1, 6)] + [Paragraph(t, ST["note"]) for t in notes]

    # ---- État de la forêt : milieux de la BD Forêt, contours de feu, taches de toutes les paires -------
    f_masque = res.get("masque")
    if f_masque and Path(f_masque).exists():
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch
        from rasterio import features
        from reportlab.platypus import Image as ImagePdf
        bd = gpd.read_file(f_masque)
        bd = (bd.set_crs("EPSG:2154") if bd.crs is None else bd).to_crs("EPSG:2154")
        bd = bd[bd.geometry.notna() & bd.intersects(geom_zone)].copy()
        bas = {c.lower(): c for c in bd.columns}
        bd["milieu"] = [milieu_bdforet(x.get(bas.get("tfv_g11", "_"), ""), x.get(bas.get("code_tfv", "_"), ""))
                        for _, x in bd.iterrows()]
        morceaux = [gpd.read_file(dossier / p["polygones"]) for p in res["paires"] if p["polygones"]]
        pert = pd.concat(morceaux, ignore_index=True) if morceaux else None
        natures = [k for k in ("Autre changement", "Coupe rase probable", "Coupe rase (référence)",
                               "Feu possible (BDIFF)", "Feu") if pert is not None and (pert["nature"] == k).any()]
        teinte = lambda rgb, blanc: tuple((c / 255) * (1 - blanc) + blanc for c in rgb)  # noqa: E731
        plein = lambda k: tuple(c / 255 for c in PALETTE[RANG_NATURE[k]])  # noqa: E731
        cadre = U.cadre_carre(geom_zone, marge=0.02)
        x0, y0, cote = cadre
        photo = None
        if not args.sans_ign:
            photo, _ = U.image_wms(args.wms, args.couche_ortho, cadre, 1000, cache, args.rafraichir)
        fig, axes = plt.subplots(1, 2 if photo else 1, figsize=(9.8, 5.3) if photo else (5.6, 5.6), squeeze=False)
        ax = axes[0, 0]
        ax.add_patch(plt.Rectangle((x0, y0), cote, cote, facecolor="#f4f4f4", edgecolor="none"))
        presents = [m for m in range(len(MILIEUX)) if (bd["milieu"] == m).any()]
        for m in presents:
            bd[bd["milieu"] == m].plot(ax=ax, facecolor=teinte(MILIEUX[m][1], MILIEUX[m][2]), edgecolor="white", linewidth=0.2)
        ax.set_title("Milieux (BD Forêt V2) et perturbations détectées", fontsize=8.5, color=ENCRE, loc="left")
        if photo:
            from PIL import Image as Img
            axes[0, 1].imshow(np.asarray(Img.open(photo).convert("RGB")), extent=(x0, x0 + cote, y0, y0 + cote))
            axes[0, 1].set_title("Orthophoto IGN, mêmes contours", fontsize=8.5, color=ENCRE, loc="left")
        for j, a_ in enumerate(axes[0]):
            for k in natures:
                sel = pert[pert["nature"] == k]
                if j == 0:
                    sel.plot(ax=a_, facecolor=plein(k), edgecolor=ENCRE, linewidth=0.4)
                else:
                    sel.boundary.plot(ax=a_, color="white", linewidth=1.6)
                    sel.boundary.plot(ax=a_, color=plein(k), linewidth=0.9)
            tracer_feux(a_, res["annees"], lw=1.2)
            zone.boundary.plot(ax=a_, color=ENCRE, linewidth=0.6)
            a_.set_xlim(x0, x0 + cote)
            a_.set_ylim(y0, y0 + cote)
            a_.set_aspect("equal")
            a_.axis("off")
        pas_barre = min([100, 200, 500, 1000, 2000, 5000], key=lambda v: abs(v - cote / 5))
        ax.plot([x0 + 0.03 * cote, x0 + 0.03 * cote + pas_barre], [y0 + 0.03 * cote] * 2, color=ENCRE, lw=1.6,
                solid_capstyle="butt")
        ax.text(x0 + 0.03 * cote, y0 + 0.045 * cote, f"{pas_barre / 1000:g} km" if pas_barre >= 1000 else f"{pas_barre} m",
                fontsize=7, color=ENCRE, va="bottom")
        pieces = [Patch(facecolor=teinte(MILIEUX[m][1], MILIEUX[m][2]), edgecolor="none", label=MILIEUX[m][0]) for m in presents]
        pieces.append(Patch(facecolor="#f4f4f4", edgecolor="#c2c2c2", linewidth=0.5, label="Hors BD Forêt (cultures, bâti...)"))
        pieces += [Patch(facecolor=plein(k), edgecolor=ENCRE, linewidth=0.4, label=k) for k in reversed(natures)]
        if feux is not None and len(feux):
            pieces.append(Line2D([0], [0], color=ORANGE, lw=1.2, linestyle=(0, (4, 2)), label="Contour de feu de référence"))
        fig.legend(handles=pieces, loc="lower center", ncol=4, frameon=False, fontsize=7.5, handlelength=1.4,
                   bbox_to_anchor=(0.5, 0.0))
        fig.subplots_adjust(left=0.01, right=0.99, top=0.94, bottom=0.14, wspace=0.03)
        f_img = tmp / "etat_foret.png"
        fig.savefig(f_img, dpi=190, facecolor="white")
        plt.close(fig)
        hh, ww = plt.imread(f_img).shape[:2]
        l_img = min(U.LARG, (U.HAUT - 60) * ww / hh)

        # Tableau : surface de chaque milieu, part dans un contour de feu, taches par nature (pixels de 10 m).
        tr_g, h_g, w_g = grille(geom_zone.bounds)
        dedans = ~features.geometry_mask([geom_zone], out_shape=(h_g, w_g), transform=tr_g)
        ras_m = features.rasterize(((g, m + 1) for g, m in zip(bd.geometry, bd["milieu"])), out_shape=(h_g, w_g),
                                   transform=tr_g, fill=0, dtype="int32")
        ras_f = np.zeros((h_g, w_g), bool)
        feux_etude = feux[feux["annee"].isin(res["annees"]) | feux["annee"].isna()] if feux is not None else None
        if feux_etude is not None and len(feux_etude):
            ras_f = features.rasterize(((g, 1) for g in feux_etude.geometry), out_shape=(h_g, w_g), transform=tr_g,
                                       fill=0, dtype="uint8").astype(bool)
        ras_n = np.zeros((h_g, w_g), np.int32)
        for i_n, k in enumerate(natures):                      # l'ordre de la liste donne la priorité au feu
            ras_n = features.rasterize(((g, i_n + 1) for g in pert.loc[pert["nature"] == k].geometry), out=ras_n,
                                       transform=tr_g)
        ha = lambda m: float(m.sum()) * PAS * PAS / 1e4  # noqa: E731
        col_nat = list(reversed(natures))
        lignes_m = []
        for m in presents + [-1]:
            sel = dedans & ((ras_m == m + 1) if m >= 0 else (ras_m == 0))
            if not sel.any():
                continue
            lignes_m.append([MILIEUX[m][0] if m >= 0 else "Hors BD Forêt", fr(ha(sel), 1), fr(ha(sel & ras_f), 1)]
                            + [fr(ha(sel & (ras_n == natures.index(k) + 1)), 1) for k in col_nat])
        lignes_m.append(["Zone entière", fr(ha(dedans), 1), fr(ha(dedans & ras_f), 1)]
                        + [fr(ha(dedans & (ras_n == natures.index(k) + 1)), 1) for k in col_nat])
        reste = 0.76 / (2 + len(col_nat))
        exclus = [c for c in str(res.get("codes_exclus") or "").split(",") if c.strip() and c.strip().upper() != "AUCUN"]
        histoire += [PageBreak(), Paragraph(f"État de la forêt et perturbations, {res['annees'][0]} à {res['annees'][-1]}", ST["h1"]),
                     ImagePdf(str(f_img), width=l_img, height=l_img * hh / ww),
                     PageBreak(), Paragraph("Surfaces par milieu", ST["h1"]),
                     U.table(["Milieu (BD Forêt V2)", "Surface (ha)", "dont dans un contour de feu (ha)"]
                             + [f"dont {k.lower()} (ha)" for k in col_nat], lignes_m,
                             [U.LARG * 0.24] + [U.LARG * reste] * (2 + len(col_nat)), total=True),
                     Spacer(1, 6),
                     Paragraph("Les milieux viennent de la BD Forêt V2 de l'IGN, qui date de la photo-interprétation et non "
                               "des années étudiées : forêt ouverte, lande et formation herbacée y sont les zones ouvertes "
                               "déjà connues. Les taches sont celles de toutes les paires d'années, comptées une fois ; "
                               "quand deux natures se recouvrent, le feu l'emporte. Surfaces comptées en pixels de 10 m."
                               + (f" Postes exclus de l'analyse : {escape(', '.join(exclus))}." if exclus else ""),
                               ST["note"])]

    # ---- Cartes d'ensemble et fiches ---------------------------------------------
    evenements = []
    for p in res["paires"]:
        with rasterio.open(dossier / p["raster"]) as src:
            d, tr = src.read(1), src.transform
        d = np.where(d < 0, np.nan, d)
        haut, larg = d.shape
        etendue = (tr.c, tr.c + larg * PAS, tr.f - haut * PAS, tr.f)
        poly = gpd.read_file(dossier / p["polygones"]) if p["polygones"] else None
        vmax = max(2 * p["seuil"], 0.05)
        fig, ax = plt.subplots(figsize=(9.6, min(5.6, max(3.0, 9.6 * 0.62 * haut / larg))))
        ax.imshow(d, extent=etendue, cmap=RAMPE, vmin=0, vmax=vmax, interpolation="nearest")
        zone.boundary.plot(ax=ax, color=ENCRE, linewidth=0.5)
        if poly is not None:
            poly.boundary.plot(ax=ax, color=ENCRE, linewidth=0.7)
        tracer_feux(ax, [p["avant"], p["apres"]])
        ax.set_xlim(etendue[0], etendue[1])
        ax.set_ylim(etendue[2], etendue[3])
        ax.set_aspect("equal")
        ax.axis("off")
        f_img = tmp / f"ensemble_{p['avant']}_{p['apres']}.png"
        fig.savefig(f_img, dpi=170, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        from reportlab.platypus import Image
        hh, ww = plt.imread(f_img).shape[:2]
        l_img = min(U.LARG, (U.HAUT - 70) * ww / hh)
        histoire += [PageBreak(), Paragraph(f"Score de changement {p['avant']} → {p['apres']}", ST["h1"]),
                     Image(str(f_img), width=l_img, height=l_img * hh / ww),
                     Paragraph("Du blanc (inchangé) au bleu foncé (changement fort, au-delà de deux fois le seuil). "
                               "Trait noir : taches retenues. Tirets orange : contours de feux de référence.",
                               ST["note"])]
        if poly is not None:
            for r in poly.itertuples():
                evenements.append((p, r, d, tr))

    # Feux d'abord, puis par surface ; au-delà de la limite, seules les plus grandes taches ont leur fiche.
    evenements.sort(key=lambda e: (0 if e[1].nature in (TYPES[0], TYPES[4]) else 1, -e[1].surface_ha))
    retenus = evenements[:args.max_fiches]
    graphe, raison_dates, releve = None, None, None
    images = {}
    if retenus and not args.sans_ign:
        b = gpd.GeoSeries([e[1].geometry for e in retenus]).total_bounds
        graphe, raison_dates, releve = U.graphe_mosaiquage(args.wfs, args.graphe, [float(v) for v in b], cache, args.rafraichir)
        premier = None
        for k, (p, r, d, tr) in enumerate(retenus):
            cadre = U.cadre_carre(r.geometry, marge=0.25, mini=300.0)
            px = int(min(1000, max(256, round(cadre[2] / 0.2))))
            for nom, couche in (("ortho", args.couche_ortho), ("irc", args.couche_irc)):
                if premier is not None and premier[0] is None and "injoignable" in premier[1]:
                    images[(k, nom)] = premier
                    continue
                images[(k, nom)] = U.image_wms(args.wms, couche, cadre, px, cache, args.rafraichir)
                premier = premier or images[(k, nom)]
    for k, (p, r, d, tr) in enumerate(retenus):
        geom = r.geometry
        cadre = U.cadre_carre(geom, marge=0.25, mini=300.0)
        x0, y0, cote = cadre
        haut, larg = d.shape
        fig, ax = U.nouvelle_vignette(cadre)
        ax.imshow(d, extent=(tr.c, tr.c + larg * PAS, tr.f - haut * PAS, tr.f), cmap=RAMPE, vmin=0,
                  vmax=max(2 * p["seuil"], 0.05), interpolation="nearest")
        tracer_feux(ax, [p["avant"], p["apres"]], lw=1.4)
        U.habiller(ax, cadre, geom, [])
        f1 = tmp / f"score_{k}.png"
        fig.savefig(f1, dpi=250, facecolor="white")
        plt.close(fig)
        vols, _ = U.vols_de(geom, graphe)
        txt_vol = U.texte_vols(vols) if vols else ("non demandée" if args.sans_ign else "non disponible")
        photos, legendes = [], []
        for nom in ("ortho", "irc"):
            src_img, raison = images.get((k, nom), (None, "images IGN non demandées"))
            photos.append(U.vignette_photo(tmp / f"{nom}_{k}.jpg", cadre, geom, [], src_img, raison))
            legendes.append(f"Prise de vue : {U.texte_vols(vols, court=True) if vols else txt_vol}" if src_img is not None
                            else "Photo non obtenue.")
        # La photo montre-t-elle l'état d'avant ou d'après ?
        position = ""
        if vols:
            dv = vols[0][0]
            m = re.match(r"(\d{4})-(\d{2})-(\d{2})", str(r.date_feu or ""))
            if m:
                df = datetime.date(int(m.group(1)), int(m.group(2)), int(m.group(3)))
                apres = sum(p_ for d_, p_ in vols if d_ > df) / sum(p_ for _, p_ in vols)
                if apres >= 0.95:
                    ans = (dv - df).days / 365.25
                    position = ("La photo aérienne est postérieure au feu : elle montre la surface brûlée."
                                if ans < 1 else f"La photo aérienne est postérieure au feu de {ans:.0f} an(s) : elle "
                                "montre l'état d'après, repousse comprise.")
                elif apres <= 0.05:
                    position = "La photo aérienne est antérieure au feu : elle montre le peuplement d'avant."
                else:
                    position = (f"La photo aérienne est postérieure au feu sur {round(100 * apres)} % de la tache "
                                "et antérieure sur le reste.")
            elif dv.year < p["apres"]:
                position = (f"La photo aérienne ({dv.year}) est antérieure à l'année {p['apres']} : elle montre "
                            "l'état d'avant le changement.")
            elif dv.year > p["apres"]:
                position = f"La photo aérienne ({dv.year}) est postérieure : elle doit montrer le changement."
            else:
                position = (f"La photo aérienne est de {dv.year}, l'année du changement : selon la date du vol, elle "
                            "montre l'état d'avant ou d'après.")
        val = lambda v, d_=2: "-" if v is None or (isinstance(v, float) and math.isnan(v)) else fr(float(v), d_)  # noqa: E731
        mesures = [["", "Nature", r.nature], ["", "Surface", f"{fr(r.surface_ha, 2)} ha"],
                   ["", "Distance moyenne", f"{fr(r.distance_moyenne, 3)} (seuil {fr(p['seuil'], 3)})"],
                   ["", "Écart à la forêt stable", f"{val(r.ecart_z, 1)} écarts robustes"],
                   ["", "Déplacement vers le non-forêt", f"{val(r.vers_non_foret)} (de -1 à 1)"],
                   ["", "Ressemblance au feu de référence", f"{val(r.ressemblance_feu)} (de -1 à 1)"],
                   ["", "Part dans un contour de feu", f"{val(r.part_dans_feu_pct, 0)}\u00a0%"]]
        if r.persistant is not None and not (isinstance(r.persistant, float) and math.isnan(r.persistant)):
            mesures.append(["", "Encore changé l'année suivante", "oui" if r.persistant else "non"])
        dates = [("Années comparées", f"{p['avant']} → {p['apres']} (synthèses annuelles AlphaEarth)")]
        if getattr(r, "bdiff_commune", None) and isinstance(r.bdiff_commune, str):
            dates.append(("BDIFF, dans la commune", escape(r.bdiff_commune)))
        if r.date_feu:
            dates.append(("Feu de référence", escape(f"{jour_fr(r.date_feu)} · {r.commune_feu or ''} · {r.source_feu or ''}")))
        dates += [("Prise de vue aérienne IGN", escape(txt_vol)), ("Calcul du", jour_fr(res["date_calcul"]))]
        cx, cy = geom.representative_point().coords[0]
        histoire += [PageBreak(), U.Fiche({
            "ancre": f"p{k}", "titre": f"{r.nature} {r.numero}", "mot": "UGF",
            "sous": f"{fr(r.surface_ha, 2)} ha · {p['avant']} → {p['apres']} · Lambert-93 : {cx:.0f}, {cy:.0f}",
            "repere": f"{Path(args.zone).stem} · {k + 1}/{len(retenus)}",
            "cartes": [("Score de changement AlphaEarth", f1,
                        "Du blanc (inchangé) au bleu foncé (changement fort). Tirets orange : contour de feu de référence."),
                       ("Orthophoto IGN, couleurs naturelles", photos[0], legendes[0]),
                       ("Orthophoto IGN, infrarouge couleur", photos[1], legendes[1])],
            "titre_tableau": "Mesures", "entetes": ["", "Mesure", "Valeur"], "largeurs": [12, 0.50, 0.50],
            "gauche": (0, 1, 2), "total": False, "lignes": mesures, "pastilles": [None] * len(mesures),
            "note_tableau": "Déplacement vers le non-forêt : proche de 1 quand le vecteur du pixel s'est rapproché de "
                            "celui des surfaces non forestières de la zone.",
            "titre_droite": "Dates", "dates": dates,
            "note_dates": (position + " " if position else "") +
                          "Infrarouge couleur : végétation active en rouge, sols nus, coupes et surfaces brûlées en "
                          "gris-bleu à noir."})]
    if len(evenements) > len(retenus):
        histoire.insert(len(histoire) - 2 * len(retenus), Paragraph(
            f"{len(evenements)} taches au total ; les {len(retenus)} premières (feux, puis les plus grandes) ont une "
            "fiche. Les autres sont dans les fichiers de polygones.", ST["note"]))
    sortie = Path(args.sortie)
    sortie.parent.mkdir(parents=True, exist_ok=True)
    doc = U.document(sortie, f"Perturbations en forêt - {Path(args.zone).stem}",
                     "Orthophotographies : IGN, BD ORTHO (licence ouverte Etalab 2.0). Contours de feux : "
                     f"{EFFIS_SOURCE}. Score : embeddings AlphaEarth.", ATTRIBUTION)
    doc.build(histoire)
    import shutil
    shutil.rmtree(tmp, ignore_errors=True)
    info(f"Rapport écrit : {sortie} ({doc.page} pages, {len(retenus)} fiche(s))")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="commande", required=True)
    z = sp.add_parser("zone", help="zone carrée autour d'un point")
    z.add_argument("--centre", required=True, help="longitude,latitude en degrés décimaux")
    z.add_argument("--rayon", type=float, default=3.0, help="demi-côté du carré, en km")
    z.add_argument("--sortie", required=True)
    z.set_defaults(fonction=cmd_zone)
    f = sp.add_parser("feux", help="contours de feux EFFIS autour de la zone")
    f.add_argument("--zone", required=True)
    f.add_argument("--tampon", type=float, default=500.0, help="marge autour de la zone, en mètres")
    f.add_argument("--url", default=EFFIS_DEFAUT)
    f.add_argument("--couche", default=EFFIS_COUCHE)
    f.add_argument("--sortie", required=True)
    f.set_defaults(fonction=cmd_feux)
    bd = sp.add_parser("bdiff", help="incendies déclarés dans la BDIFF pour les communes de la zone")
    bd.add_argument("--zone", required=True)
    bd.add_argument("--annees", required=True)
    bd.add_argument("--tampon", type=float, default=0.0)
    bd.add_argument("--url", default=BDIFF_DEFAUT)
    bd.add_argument("--fichier", action="append", help="export CSV fait à la main sur le portail, à la place du téléchargement")
    bd.add_argument("--wfs", default=WFS_DEFAUT)
    bd.add_argument("--couche-communes", default=COUCHE_COMMUNES)
    bd.add_argument("--cache", required=True, help="dossier où garder les exports annuels")
    bd.add_argument("--sortie", required=True)
    bd.set_defaults(fonction=cmd_bdiff)
    d = sp.add_parser("detecter", help="scores de changement, polygones et types")
    d.add_argument("--index", required=True)
    d.add_argument("--base", default=BASE_DEFAUT)
    d.add_argument("--manifeste", default=None)
    d.add_argument("--colonne-chemin", default=None)
    d.add_argument("--zone", required=True)
    d.add_argument("--annees", required=True, help="années à comparer deux à deux, par exemple 2024,2025,2026")
    d.add_argument("--masque", default=None, help="masque forêt (BD Forêt V2 de l'étape bdforet)")
    d.add_argument("--codes-exclus", default="LA4,LA6")
    d.add_argument("--feux", default=None, help="contours EFFIS (sous-commande feux)")
    d.add_argument("--feux-perso", action="append", help="autre couche de contours de feux (colonne annee ou date)")
    d.add_argument("--coupes", action="append", help="couche de coupes rases connues, pour nommer les taches")
    d.add_argument("--bdiff", default=None, help="incendies de la BDIFF par commune (sous-commande bdiff)")
    d.add_argument("--seuil", default="z", help="z (défaut), feu (réglé sur le feu de référence) ou une distance")
    d.add_argument("--seuil-z", type=float, default=5.0, help="nombre d'écarts robustes au-dessus de la médiane")
    d.add_argument("--seuil-axe", type=float, default=0.25, help="déplacement vers le non-forêt d'une coupe probable")
    d.add_argument("--surface-min", type=float, default=0.5, help="surface minimale d'une tache, en hectares")
    d.add_argument("--sortie", required=True)
    d.set_defaults(fonction=cmd_detecter)
    r = sp.add_parser("rapport", help="rapport PDF")
    r.add_argument("--dossier", required=True, help="dossier de la détection")
    r.add_argument("--zone", required=True)
    r.add_argument("--wms", default="https://data.geopf.fr/wms-r/wms")
    r.add_argument("--couche-ortho", default="ORTHOIMAGERY.ORTHOPHOTOS")
    r.add_argument("--couche-irc", default="ORTHOIMAGERY.ORTHOPHOTOS.IRC")
    r.add_argument("--wfs", default="https://data.geopf.fr/wfs/ows")
    r.add_argument("--graphe", default="ORTHOIMAGERY.ORTHOPHOTOS.GRAPHE-MOSAIQUAGE:graphe_bdortho")
    r.add_argument("--cache", default=None)
    r.add_argument("--rafraichir", action="store_true")
    r.add_argument("--sans-ign", action="store_true")
    r.add_argument("--max-fiches", type=int, default=30)
    r.add_argument("--sortie", required=True)
    r.set_defaults(fonction=cmd_rapport)
    args = p.parse_args()
    if args.commande == "detecter" and args.seuil not in ("z", "feu"):
        try:
            float(args.seuil)
        except ValueError:
            sys.exit("--seuil : z, feu ou un nombre (distance cosinus).")
    args.fonction(args)


if __name__ == "__main__":
    main()
