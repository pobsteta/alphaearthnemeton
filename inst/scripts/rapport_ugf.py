#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rapport_ugf.py
==============
Fiches par UGF (unité de gestion forestière) : une page par UGF avec trois cartes
au même cadrage - la carte des essences telle que prédite (non lissée), l'orthophoto
IGN en couleurs naturelles et l'orthophoto IGN en infrarouge couleur - le tableau des
essences de l'UGF, la date de prise de vue des photos et la date de prédiction.

Le lanceur l'appelle à l'étape « fiches ». Appel direct :

  essences_aef/venv/bin/python rapport_ugf.py --livrables essences_aef/livrables_... \\
      --zone parcels.gpkg --annee 2024 --sortie fiches_ugf.pdf

Où sont prises les UGF, dans l'ordre :
  1. le fichier donné par --ugf ;
  2. sinon tenements.gpkg à côté de la zone (projet nemeton), s'il a une colonne d'UGF ;
  3. sinon la zone elle-même.
Les entités sont réunies par la colonne d'UGF (--colonne-ugf, sinon ug_id, ugf_id,
id_ugf, ugf ou ug). Sans colonne d'UGF, chaque entité de la couche donne une fiche.
Le fichier ugs.json placé à côté apporte les libellés (label, onf_parcelle, onf_foret_nom).

Sources IGN (Géoplateforme, sans clé) :
  images : service WMS, couches ORTHOIMAGERY.ORTHOPHOTOS et ORTHOIMAGERY.ORTHOPHOTOS.IRC ;
  dates  : graphe de mosaïquage de la BD ORTHO (service WFS, attribut date_vol).
Images et dates sont gardées dans un cache ; --rafraichir les redemande.

Dépendances en plus de celles du script principal : matplotlib, reportlab.
"""
import argparse
import datetime
import hashlib
import io
import json
import math
import re
import shutil
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from xml.sax.saxutils import escape

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4, landscape
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import cm
from reportlab.pdfbase.pdfmetrics import stringWidth
from reportlab.platypus import (BaseDocTemplate, Flowable, Frame, PageBreak, PageTemplate, Paragraph,
                                Spacer, Table, TableStyle)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from essences_alphaearth import (ATTRIBUTION, WFS_DEFAUT, nom_colonne, style_qgis_vecteur,  # noqa: E402
                                 wfs_dalle)
from rapport_pdf import AXE, ENCRE, FILET, GRIS, ST, couleur, fr, polices  # noqa: E402

WMS_DEFAUT = "https://data.geopf.fr/wms-r/wms"
COUCHE_ORTHO = "ORTHOIMAGERY.ORTHOPHOTOS"
COUCHE_IRC = "ORTHOIMAGERY.ORTHOPHOTOS.IRC"
GRAPHE = "ORTHOIMAGERY.ORTHOPHOTOS.GRAPHE-MOSAIQUAGE:graphe_bdortho"
COLONNES_UGF = ("ug_id", "ugf_id", "id_ugf", "ugf", "ug")
COLONNES_NOM = ("libelle", "label", "nom", "name", "id", "idu")
MOIS = ["janvier", "février", "mars", "avril", "mai", "juin", "juillet", "août", "septembre",
        "octobre", "novembre", "décembre"]

PAGE = landscape(A4)
MARGE_G, MARGE_H, MARGE_B = 1.4 * cm, 1.1 * cm, 1.35 * cm
LARG = PAGE[0] - 2 * MARGE_G
HAUT = PAGE[1] - MARGE_H - MARGE_B
ESPACE = 12                                    # entre deux cartes, en points

ST_UGF = {
    "cel": ParagraphStyle("u_cel", parent=ST["cel"], fontSize=8, leading=10),
    "celd": ParagraphStyle("u_celd", parent=ST["celd"], fontSize=8, leading=10),
    "tete": ParagraphStyle("u_tete", parent=ST["tete"], fontSize=8, leading=10),
    "teted": ParagraphStyle("u_teted", parent=ST["teted"], fontSize=8, leading=10),
    "cle": ParagraphStyle("u_cle", parent=ST["cel"], fontSize=7.5, leading=10, textColor=colors.HexColor(GRIS)),
    "val": ParagraphStyle("u_val", parent=ST["cel"], fontSize=8, leading=10.5),
    "legende": ParagraphStyle("u_leg", parent=ST["note"], fontSize=7.2, leading=9.4, spaceAfter=0),
    "note": ParagraphStyle("u_note", parent=ST["note"], fontSize=7.2, leading=9.6, spaceAfter=0),
}


# --------------------------------------------------------------------------
# Dates
# --------------------------------------------------------------------------

def jour(d):
    return d.strftime("%d/%m/%Y")


def lire_date(v):
    """Date du graphe de mosaïquage : « 2026-04-18Z », « 2026-04-18 », « 2026-04-18T00:00:00Z »."""
    m = re.match(r"\s*(\d{4})-(\d{2})-(\d{2})", str(v))
    if not m:
        return None
    try:
        return datetime.date(int(m.group(1)), int(m.group(2)), int(m.group(3)))
    except ValueError:
        return None


def date_prediction(livrables, f_essences):
    """Date de calcul de la carte : produits.json, sinon étiquette du GeoTIFF, sinon date du fichier."""
    import rasterio
    f = Path(livrables) / "produits.json"
    if f.exists():
        try:
            j = json.loads(f.read_text(encoding="utf-8"))
            if j.get("date_prediction"):
                return datetime.date.fromisoformat(j["date_prediction"]), j.get("date_prediction_source", "carte")
        except (ValueError, OSError):
            pass
    with rasterio.open(f_essences) as src:
        t = src.tags().get("DATE_PREDICTION")
    if t:
        try:
            return datetime.date.fromisoformat(t), "carte"
        except ValueError:
            pass
    return datetime.date.fromtimestamp(Path(f_essences).stat().st_mtime), "fichier"


def texte_vols(parts, court=False):
    """Dates de prise de vue d'une UGF. `parts` : liste (date, part de la surface), la plus étendue d'abord."""
    if not parts:
        return None
    if len(parts) == 1:
        return jour(parts[0][0])
    if len(parts) == 2 or not court:
        return " ; ".join(f"{jour(d)} ({round(100 * p):d}\u00a0%)" for d, p in parts)
    ds = sorted(d for d, _ in parts)
    return f"du {jour(ds[0])} au {jour(ds[-1])} ({len(ds)} vols)"


# --------------------------------------------------------------------------
# Unités de gestion
# --------------------------------------------------------------------------

def colonne_parmi(colonnes, candidates):
    bas = {str(c).lower(): c for c in colonnes}
    for c in candidates:
        if c.lower() in bas:
            return bas[c.lower()]
    return None


def lire_ugs_json(f):
    """Attributs des UGF d'un projet nemeton : tableau de lignes, colonnes, ou enveloppe {"ugs": ...}."""
    try:
        j = json.loads(Path(f).read_text(encoding="utf-8"))
        if isinstance(j, dict) and "ugs" in j:
            j = j["ugs"]
        t = pd.DataFrame(j)
    except (ValueError, OSError, TypeError) as e:
        print(f"ugs.json illisible ({e}) : libellés des UGF ignorés.")
        return None
    if "ug_id" not in t.columns:
        return None
    t["ug_id"] = t["ug_id"].astype(str)
    return t.drop_duplicates("ug_id").set_index("ug_id")


def ordre_naturel(texte):
    return [int(p) if p.isdigit() else p.lower() for p in re.split(r"(\d+)", str(texte))]


def lire_ugf(zone, fichier=None, colonne=None):
    """Couche des UGF en Lambert-93 : colonnes cle, titre, detail, geometry. Renvoie aussi sa description."""
    import geopandas as gpd
    zone = Path(zone)
    candidats = [Path(fichier)] if fichier else [zone.parent / "tenements.gpkg", zone]
    choisi = None
    for f in candidats:
        if not f.exists():
            if fichier:
                sys.exit(f"Couche des UGF introuvable : {f}")
            continue
        g = gpd.read_file(f)
        if g.crs is None or not len(g):
            if f == candidats[-1]:
                sys.exit(f"{f} : couche vide ou sans système de coordonnées.")
            continue
        col = colonne_parmi(g.columns, [colonne] if colonne else COLONNES_UGF)
        if colonne and col is None and f == candidats[-1]:
            sys.exit(f"Colonne « {colonne} » absente de {f}. Colonnes : {', '.join(c for c in g.columns if c != 'geometry')}")
        if col is not None or f == candidats[-1]:
            choisi = (f, g, col)
            break
    if choisi is None:
        sys.exit("Aucune couche d'UGF lisible.")
    f, g, col = choisi
    g = g[g.geometry.notna() & ~g.geometry.is_empty].to_crs("EPSG:2154")
    g["geometry"] = g.geometry.make_valid()
    sans = 0
    if col is not None:
        sans = int(g[col].isna().sum())
        g = g[g[col].notna()].copy()
        g["cle"] = g[col].astype(str)
        # Une valeur entière lue comme un flottant (« 12.0 ») reprend son écriture entière.
        g["cle"] = g["cle"].str.replace(r"^(-?\d+)\.0$", r"\1", regex=True)
        attr = {c: g.groupby("cle")[c].first() for c in g.columns if c not in ("geometry", "cle")}
        u = g[["cle", "geometry"]].dissolve(by="cle").reset_index()
        for c, s in attr.items():
            u[c] = u["cle"].map(s)
    else:
        u = g.copy().reset_index(drop=True)
        cnom = colonne_parmi(u.columns, COLONNES_NOM)
        nomme = cnom is not None and cnom.lower() in ("libelle", "label", "nom", "name")
        u["cle"] = u[cnom].astype(str) if cnom else [str(i + 1) for i in range(len(u))]
        if u["cle"].duplicated().any():
            u["cle"] = [f"{c} ({i + 1})" for i, c in enumerate(u["cle"])]
    if not len(u):
        sys.exit(f"{f} : aucune entité avec une valeur de « {col} ».")

    # Libellés : ugs.json du projet nemeton, sinon colonnes de la couche.
    ugs = lire_ugs_json(f.parent / "ugs.json") if (f.parent / "ugs.json").exists() and col is not None else None

    def valeur(cle, noms_json, noms_couche):
        if ugs is not None and cle in ugs.index:
            for n in noms_json:
                if n in ugs.columns and pd.notna(ugs.at[cle, n]) and str(ugs.at[cle, n]).strip():
                    return str(ugs.at[cle, n]).strip()
        c = colonne_parmi(u.columns, noms_couche)
        if c is not None:
            v = u.loc[u["cle"] == cle, c].iloc[0]
            if pd.notna(v) and str(v).strip():
                return str(v).strip()
        return None

    titres, details, rangs = [], [], []
    mot = "UGF" if col is not None else "Entité"
    for cle in u["cle"]:
        lib = valeur(cle, ("label", "libelle"), ("libelle", "label") if col is not None else ())
        foret = valeur(cle, ("onf_foret_nom", "foret"), ("foret", "onf_foret_nom"))
        parc = valeur(cle, ("onf_parcelle", "parcelle_onf"), ("parcelle_onf", "onf_parcelle"))
        groupe = valeur(cle, ("groupe",), ("groupe",))
        nom = lib or cle
        # Pas de préfixe devant un nom qui en porte déjà un, ni devant le nom propre d'une entité.
        nu = re.match(r"(?i)\s*(ugf|ug|unité)\b", nom) or (col is None and nomme)
        titres.append(nom if nu else f"{mot} {nom}")
        d = [x for x in (foret, f"parcelle ONF {parc}" if parc else None, f"groupe {groupe}" if groupe else None,
                         f"identifiant {cle}" if lib and lib != cle else None) if x]
        details.append(" · ".join(d))
        num = pd.to_numeric(parc, errors="coerce") if parc else np.nan
        rangs.append((0 if pd.notna(num) else 1, float(num) if pd.notna(num) else 0.0, ordre_naturel(nom)))
    u["titre"], u["detail"] = titres, details
    u = u.iloc[sorted(range(len(u)), key=lambda i: rangs[i])].reset_index(drop=True)
    info = {"fichier": str(f), "colonne": col, "sans_ugf": sans, "mot": mot,
            "ugs_json": ugs is not None}
    return u[["cle", "titre", "detail", "geometry"]], info


# --------------------------------------------------------------------------
# Statistiques par UGF
# --------------------------------------------------------------------------

def statistiques(ugf, classe, conf, transform):
    """Hectares par essence et confiance moyenne, pour chaque UGF (règle du centre du pixel)."""
    from rasterio import features
    num = features.rasterize(((g, i + 1) for i, g in enumerate(ugf.geometry)), out_shape=classe.shape,
                             transform=transform, fill=0, dtype="int32")
    pas = abs(transform.a)
    n = len(ugf)
    dans = (num > 0) & (classe != 255)
    cle = num[dans].astype(np.int64) * 256 + classe[dans]
    croise = np.bincount(cle, minlength=(n + 1) * 256).reshape(n + 1, 256)[1:]
    s_conf = np.bincount(cle, weights=conf[dans].astype(float), minlength=(n + 1) * 256).reshape(n + 1, 256)[1:]
    return num, croise * (pas * pas / 1e4), s_conf / np.maximum(croise, 1)


# --------------------------------------------------------------------------
# Services IGN
# --------------------------------------------------------------------------

def cadre_carre(geom, marge=0.08, mini=120.0):
    """Cadre carré centré sur l'UGF, en mètres entiers : (x0, y0, côté)."""
    x0, y0, x1, y1 = geom.bounds
    cote = max(max(x1 - x0, y1 - y0) * (1 + 2 * marge), mini)
    cote = int(math.ceil(cote / 10.0) * 10)
    return int(math.floor((x0 + x1) / 2 - cote / 2)), int(math.floor((y0 + y1) / 2 - cote / 2)), cote


def message_service(brut):
    """Message lisible d'une réponse d'erreur XML ou texte."""
    t = brut.decode("utf-8", "replace") if isinstance(brut, bytes) else str(brut)
    m = re.search(r"<ServiceException(?:\s[^>]*)?>(.*?)</ServiceException>", t, re.S)
    t = m.group(1) if m else re.sub(r"<[^>]+>", " ", t)
    return re.sub(r"\s+", " ", t).strip()[:160] or "réponse vide"


def image_wms(url, couche, cadre, px, cache, rafraichir=False, essais=3, attente=2.0):
    """Image d'une couche WMS sur le cadre. Renvoie (fichier, None) ou (None, raison)."""
    from PIL import Image as Img
    x0, y0, cote = cadre
    f = Path(cache) / f"{re.sub(r'[^A-Za-z0-9]+', '_', couche)}_{x0}_{y0}_{cote}_{px}.jpg"
    if f.exists() and f.stat().st_size > 0 and not rafraichir:
        return f, None
    params = {"SERVICE": "WMS", "VERSION": "1.3.0", "REQUEST": "GetMap", "LAYERS": couche, "STYLES": "",
              "CRS": "EPSG:2154", "BBOX": f"{x0},{y0},{x0 + cote},{y0 + cote}", "WIDTH": str(px),
              "HEIGHT": str(px), "FORMAT": "image/jpeg"}
    adresse = url + ("&" if "?" in url else "?") + urllib.parse.urlencode(params)
    raison = "aucune réponse"
    for k in range(essais):
        try:
            req = urllib.request.Request(adresse, headers={"User-Agent": "essences_alphaearth/1.0"})
            with urllib.request.urlopen(req, timeout=90) as rep:
                brut = rep.read()
                genre = rep.headers.get("Content-Type", "")
            if not genre.lower().startswith("image/"):
                return None, f"le service a répondu : {message_service(brut)}"
            img = Img.open(io.BytesIO(brut))
            img.load()
            if img.size != (px, px):
                return None, f"image de {img.size[0]} x {img.size[1]} pixels au lieu de {px} x {px}"
            tmp = f.with_suffix(".part")
            tmp.write_bytes(brut)
            tmp.replace(f)
            return f, None
        except urllib.error.HTTPError as e:
            raison = f"erreur {e.code} : {message_service(e.read())}"
            if e.code < 500 and e.code != 429:
                return None, raison                 # couche inconnue, requête refusée : inutile d'insister
        except (urllib.error.URLError, TimeoutError, OSError, ValueError) as e:
            raison = f"service injoignable ({e})"
        time.sleep(attente * (k + 1))
    return None, raison


def graphe_mosaiquage(url, couche, emprise, cache, rafraichir=False):
    """Emprises des prises de vue qui recoupent l'emprise. Renvoie (GeoDataFrame ou None, raison, date du relevé)."""
    import geopandas as gpd
    from shapely.geometry import shape
    cle = hashlib.md5(f"{couche}|{'|'.join(f'{v:.0f}' for v in emprise)}".encode()).hexdigest()[:10]
    f = Path(cache) / f"graphe_mosaiquage_{cle}.json"
    if f.exists() and not rafraichir:
        objets = json.loads(f.read_text(encoding="utf-8"))
    else:
        try:
            objets, tronquee = wfs_dalle(url, couche, emprise, 1000, essais=3, attente=2.0)
        except RuntimeError as e:
            return None, str(e), None
        if tronquee:
            print("Graphe de mosaïquage : réponse tronquée par le service, les dates peuvent être incomplètes.")
        f.write_text(json.dumps(objets), encoding="utf-8")
    releve = datetime.date.fromtimestamp(f.stat().st_mtime)
    lignes = []
    for o in objets:
        if not o.get("geometry"):
            continue                                # emprise remplacée par une campagne plus récente
        p = o.get("properties") or {}
        col = "date_vol" if "date_vol" in p else next((c for c in p if "date" in c.lower()), None)
        d = lire_date(p.get(col)) if col else None
        if d is None:
            continue
        lignes.append({"date": d, "dep": p.get("dep"), "res": p.get("res"), "pva": p.get("pva"),
                       "geometry": shape(o["geometry"])})
    if not lignes:
        raison = ("aucune emprise datée du graphe de mosaïquage ne couvre la zone" if objets
                  else "le graphe de mosaïquage ne renvoie aucune emprise sur la zone")
        return None, raison, releve
    g = gpd.GeoDataFrame(lignes, geometry="geometry", crs="EPSG:2154")
    g["geometry"] = g.geometry.make_valid()
    return g, None, releve


def vols_de(geom, graphe):
    """Dates de prise de vue d'une UGF et part de sa surface : [(date, part)], la plus étendue d'abord."""
    if graphe is None or not len(graphe) or geom.area <= 0:
        return [], None
    parts, res = {}, {}
    for r in graphe[graphe.intersects(geom)].itertuples():
        p = r.geometry.intersection(geom).area / geom.area
        if p >= 0.005:
            parts[r.date] = parts.get(r.date, 0.0) + p
            res[r.date] = r.res
    tri = sorted(parts.items(), key=lambda kv: (-kv[1], kv[0]))
    return tri, (res[tri[0][0]] if tri else None)


# --------------------------------------------------------------------------
# Vignettes
# --------------------------------------------------------------------------

def nouvelle_vignette(cadre):
    x0, y0, cote = cadre
    fig = plt.figure(figsize=(3.42, 3.42))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(x0, x0 + cote)
    ax.set_ylim(y0, y0 + cote)
    ax.set_aspect("equal")
    ax.axis("off")
    return fig, ax


def habiller(ax, cadre, geom, voisines):
    """Contours des UGF et barre d'échelle. Le contour est blanc sur filet sombre, lisible sur tous les fonds."""
    import geopandas as gpd
    x0, y0, cote = cadre
    if len(voisines):
        gpd.GeoSeries(voisines).boundary.plot(ax=ax, color=ENCRE, linewidth=1.3, alpha=0.45)
        gpd.GeoSeries(voisines).boundary.plot(ax=ax, color="white", linewidth=0.55, alpha=0.9)
    gpd.GeoSeries([geom]).boundary.plot(ax=ax, color=ENCRE, linewidth=2.8)
    gpd.GeoSeries([geom]).boundary.plot(ax=ax, color="white", linewidth=1.3)
    pas = min([10, 20, 50, 100, 200, 500, 1000, 2000, 5000], key=lambda v: abs(v - cote / 4.5))
    bx, by = x0 + 0.04 * cote, y0 + 0.045 * cote
    ax.add_patch(plt.Rectangle((bx - 0.015 * cote, by - 0.022 * cote), pas + 0.03 * cote, 0.085 * cote,
                               facecolor="white", edgecolor="none", alpha=0.82, zorder=5))
    ax.plot([bx, bx + pas], [by, by], color=ENCRE, lw=1.6, solid_capstyle="butt", zorder=6)
    ax.text(bx + pas / 2, by + 0.012 * cote, f"{pas / 1000:g} km" if pas >= 1000 else f"{pas:g} m",
            ha="center", va="bottom", fontsize=6.5, color=ENCRE, zorder=6)
    ax.set_xlim(x0, x0 + cote)
    ax.set_ylim(y0, y0 + cote)


def vignette_essences(f, cadre, geom, voisines, classe, num, rang, transform, presentes):
    """Carte prédite, pixel par pixel ; les pixels hors de l'UGF sont estompés."""
    x0, y0, cote = cadre
    pas = abs(transform.a)
    h, w = classe.shape
    c0 = int(math.floor((x0 - transform.c) / pas))
    c1 = int(math.ceil((x0 + cote - transform.c) / pas))
    l0 = int(math.floor((transform.f - (y0 + cote)) / pas))
    l1 = int(math.ceil((transform.f - y0) / pas))
    img = np.ones((max(l1 - l0, 1), max(c1 - c0, 1), 4))
    img[..., 3] = 0
    a0, a1, b0, b1 = max(l0, 0), min(l1, h), max(c0, 0), min(c1, w)
    if a1 > a0 and b1 > b0:
        bloc = classe[a0:a1, b0:b1]
        dedans = num[a0:a1, b0:b1] == rang
        vue = img[a0 - l0:a1 - l0, b0 - c0:b1 - c0]
        for k in presentes:
            m = bloc == k
            if m.any():
                vue[m & dedans] = couleur(k) + (1.0,)
                vue[m & ~dedans] = couleur(k) + (0.30,)
    fig, ax = nouvelle_vignette(cadre)
    fig.patch.set_facecolor("white")
    ax.imshow(img, extent=(transform.c + c0 * pas, transform.c + c1 * pas, transform.f - l1 * pas,
                           transform.f - l0 * pas), interpolation="nearest")
    habiller(ax, cadre, geom, voisines)
    fig.savefig(f, dpi=250, facecolor="white")
    plt.close(fig)
    return f


def vignette_photo(f, cadre, geom, voisines, source, raison):
    """Orthophoto IGN, ou cadre gris portant la raison de son absence."""
    from PIL import Image as Img
    x0, y0, cote = cadre
    fig, ax = nouvelle_vignette(cadre)
    if source is not None:
        ax.imshow(np.asarray(Img.open(source).convert("RGB")), extent=(x0, x0 + cote, y0, y0 + cote),
                  interpolation="bilinear")
    else:
        ax.add_patch(plt.Rectangle((x0, y0), cote, cote, facecolor="#f0f0f0", edgecolor="none"))
        import textwrap
        ax.text(x0 + cote / 2, y0 + cote * 0.60, "Image indisponible", ha="center", va="center",
                fontsize=10, color=ENCRE, fontweight="bold")
        ax.text(x0 + cote / 2, y0 + cote * 0.47, "\n".join(textwrap.wrap(raison or "", 44)[:5]),
                ha="center", va="top", fontsize=7, color=GRIS)
    habiller(ax, cadre, geom, voisines)
    fig.savefig(f, dpi=250, facecolor="white", pil_kwargs={"quality": 88})
    plt.close(fig)
    return f


# --------------------------------------------------------------------------
# Mise en page
# --------------------------------------------------------------------------

def table(entetes, lignes, largeurs, gauche=(0,), total=False, pastilles=None):
    """Tableau sobre. `pastilles` : couleur de la première cellule de chaque ligne de données."""
    data = [[Paragraph(escape(str(h)), ST_UGF["tete" if i in gauche else "teted"]) for i, h in enumerate(entetes)]]
    for lg in lignes:
        data.append([Paragraph(escape(str(c)), ST_UGF["cel" if i in gauche else "celd"]) for i, c in enumerate(lg)])
    t = Table(data, colWidths=largeurs, repeatRows=1)
    style = [("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
             ("LINEBELOW", (0, 0), (-1, 0), 0.8, colors.HexColor(AXE)),
             ("LINEBELOW", (0, 1), (-1, -1), 0.3, colors.HexColor(FILET)),
             ("TOPPADDING", (0, 0), (-1, -1), 2.2), ("BOTTOMPADDING", (0, 0), (-1, -1), 2.2),
             ("LEFTPADDING", (0, 0), (-1, -1), 3), ("RIGHTPADDING", (0, 0), (-1, -1), 3)]
    if total and len(data) > 2:
        style += [("LINEABOVE", (0, -1), (-1, -1), 0.8, colors.HexColor(AXE)),
                  ("FONTNAME", (0, -1), (-1, -1), "Texte-Gras")]
    for i, c in enumerate(pastilles or []):
        if c is not None:
            style.append(("BACKGROUND", (0, i + 1), (0, i + 1), colors.Color(*c)))
    t.setStyle(TableStyle(style))
    return t


def table_cles(paires, largeur, part=0.36):
    data = [[Paragraph(escape(k), ST_UGF["cle"]), Paragraph(v, ST_UGF["val"])] for k, v in paires]
    t = Table(data, colWidths=[largeur * part, largeur * (1 - part)])
    t.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "TOP"),
                           ("LINEBELOW", (0, 0), (-1, -2), 0.3, colors.HexColor(FILET)),
                           ("TOPPADDING", (0, 0), (-1, -1), 2.2), ("BOTTOMPADDING", (0, 0), (-1, -1), 2.2),
                           ("LEFTPADDING", (0, 0), (-1, -1), 0), ("RIGHTPADDING", (0, 0), (-1, -1), 4)]))
    return t


def couper(texte, police, taille, largeur):
    if stringWidth(texte, police, taille) <= largeur:
        return texte
    while texte and stringWidth(texte + "…", police, taille) > largeur:
        texte = texte[:-1]
    return texte + "…"


class Fiche(Flowable):
    """Une page : titre, trois cartes au même cadrage, tableau des essences, dates."""

    def __init__(self, d):
        super().__init__()
        self.d = d
        self.width, self.height = LARG, HAUT - 2

    def wrap(self, *_):
        return self.width, self.height

    def draw(self):
        c, d, W, H = self.canv, self.d, self.width, self.height
        c.bookmarkPage(d["ancre"])
        c.addOutlineEntry(d["titre"], d["ancre"], level=0)
        c.setFillColor(colors.HexColor(ENCRE))
        c.setFont("Texte-Gras", 16)
        c.drawString(0, H - 16, couper(d["titre"], "Texte-Gras", 16, W - 170))
        c.setFillColor(colors.HexColor(GRIS))
        c.setFont("Texte", 8)
        c.drawRightString(W, H - 13, d["repere"])
        c.setFont("Texte", 9)
        c.drawString(0, H - 31, couper(d["sous"], "Texte", 9, W))
        c.setStrokeColor(colors.HexColor(AXE))
        c.setLineWidth(0.6)
        c.line(0, H - 40, W, H - 40)

        s = (W - 2 * ESPACE) / 3
        bas_cartes = H - 61 - s
        bas_legendes = bas_cartes
        for k, (titre, fichier, legende) in enumerate(d["cartes"]):
            x = k * (s + ESPACE)
            c.setFillColor(colors.HexColor(ENCRE))
            c.setFont("Texte-Gras", 8.5)
            c.drawString(x, H - 55, titre)
            c.drawImage(str(fichier), x, bas_cartes, s, s)
            c.setLineWidth(0.5)
            c.rect(x, bas_cartes, s, s, stroke=1, fill=0)
            p = Paragraph(legende, ST_UGF["legende"])
            _, hp = p.wrap(s, 60)
            p.drawOn(c, x, bas_cartes - 4 - hp)
            bas_legendes = min(bas_legendes, bas_cartes - 4 - hp)

        haut_bande = bas_legendes - 12
        l_tab = 1.62 * s
        x_droite = l_tab + 2 * ESPACE
        l_droite = W - x_droite
        c.setFillColor(colors.HexColor(ENCRE))
        c.setFont("Texte-Gras", 9)
        c.drawString(0, haut_bande - 9, d.get("titre_tableau") or (
            "Essences prédites dans l'UGF" if d["mot"] == "UGF" else "Essences prédites dans l'entité"))
        c.drawString(x_droite, haut_bande - 9, d.get("titre_droite", "Dates"))
        y = haut_bande - 15
        if d["lignes"]:
            # Largeurs données en parts du tableau (hors pastille) quand la fiche vient d'un autre rapport.
            largeurs = ([12] + [(l_tab - 12) * v for v in d["largeurs"][1:]] if d.get("largeurs")
                        else [12, l_tab - 12 - 3 * 68, 68, 68, 68])
            t = table(d.get("entetes", ["", "Essence", "Surface (ha)", "Part", "Confiance"]), d["lignes"], largeurs,
                      gauche=d.get("gauche", (0, 1)), total=d.get("total", True), pastilles=d["pastilles"])
            _, ht = t.wrapOn(c, l_tab, y)
            t.drawOn(c, 0, y - ht)
            p = Paragraph(d["note_tableau"], ST_UGF["note"])
            _, hp = p.wrap(l_tab, 40)
            if y - ht - 5 - hp >= 0:
                p.drawOn(c, 0, y - ht - 5 - hp)
        else:
            p = Paragraph("Aucun pixel classé dans cette unité : elle est hors du masque forêt, ou sans donnée "
                          "AlphaEarth.", ST_UGF["val"])
            _, hp = p.wrap(l_tab, 60)
            p.drawOn(c, 0, y - 4 - hp)
        t = table_cles(d["dates"], l_droite)
        _, ht = t.wrapOn(c, l_droite, y)
        t.drawOn(c, x_droite, y - ht)
        p = Paragraph(d["note_dates"], ST_UGF["note"])
        _, hp = p.wrap(l_droite, 80)
        if y - ht - 6 - hp >= 0:
            p.drawOn(c, x_droite, y - ht - 6 - hp)


def pied(canvas, doc):
    canvas.saveState()
    canvas.setFont("Texte", 6.8)
    canvas.setFillColor(colors.HexColor(GRIS))
    canvas.drawString(MARGE_G, 0.78 * cm, doc.sources)
    canvas.drawString(MARGE_G, 0.46 * cm, doc.sources2)
    canvas.drawRightString(PAGE[0] - MARGE_G, 0.78 * cm, f"Page {doc.page}")
    canvas.restoreState()


def document(sortie, titre, sources, sources2):
    doc = BaseDocTemplate(str(sortie), pagesize=PAGE, leftMargin=MARGE_G, rightMargin=MARGE_G,
                          topMargin=MARGE_H, bottomMargin=MARGE_B, title=titre, author="essences_alphaearth")
    doc.sources, doc.sources2 = sources, sources2
    doc.addPageTemplates([PageTemplate(id="page", onPage=pied, frames=[
        Frame(MARGE_G, MARGE_B, LARG, HAUT, leftPadding=0, rightPadding=0, topPadding=0, bottomPadding=0)])])
    return doc


# --------------------------------------------------------------------------
# Assemblage
# --------------------------------------------------------------------------

def construire(args):
    import rasterio
    polices()
    livr = Path(args.livrables)
    f_ess = livr / f"essences_{args.annee}_l93.tif"
    f_conf = livr / f"confiance_{args.annee}_l93.tif"
    if not f_ess.exists():
        sys.exit(f"{f_ess} absent : lancez d'abord l'étape produits.")
    with rasterio.open(f_ess) as src:
        classe, transform, tags = src.read(1), src.transform, src.tags()
    classes = {int(k): v for k, v in json.loads(tags.get("CLASSES", "{}")).items()}
    if f_conf.exists():
        with rasterio.open(f_conf) as src:
            conf = src.read(1)
    else:
        conf = np.zeros_like(classe)
    d_pred, source_pred = date_prediction(livr, f_ess)

    ugf, info = lire_ugf(args.zone, args.ugf, args.colonne_ugf)
    mot = info["mot"]
    print(f"{len(ugf)} {'UGF' if mot == 'UGF' else 'entités'} lues dans {info['fichier']}"
          + (f" (réunies par « {info['colonne']} »)" if info["colonne"] else
             " (aucune colonne d'UGF : une fiche par entité ; voir --ugf et --colonne-ugf)"))
    if info["sans_ugf"]:
        print(f"  {info['sans_ugf']} entité(s) sans valeur de « {info['colonne']} » laissée(s) de côté.")
    num, ha, conf_moy = statistiques(ugf, classe, conf, transform)
    pas = abs(transform.a)
    n = len(ugf)

    # ---- Services IGN : dates puis images ------------------------------------
    cache = Path(args.cache) if args.cache else livr / "cache_ign"
    cache.mkdir(parents=True, exist_ok=True)
    graphe, raison_dates, releve = None, "dates non demandées (--sans-ign)", None
    cadres = [cadre_carre(g) for g in ugf.geometry]
    images = {}
    if not args.sans_ign:
        b = ugf.total_bounds
        graphe, raison_dates, releve = graphe_mosaiquage(args.wfs, args.graphe, [float(v) for v in b], cache,
                                                         args.rafraichir)
        if raison_dates:
            print(f"Dates de prise de vue indisponibles : {raison_dates}")
        taches = []
        for i, cadre in enumerate(cadres):
            px = int(min(args.largeur_px, max(256, round(cadre[2] / args.pixel_min))))
            for nom, couche in (("ortho", args.couche_ortho), ("irc", args.couche_irc)):
                taches.append((i, nom, couche, cadre, px))
        print(f"Orthophotos IGN : {len(taches)} images ({args.couche_ortho} et {args.couche_irc})")
        # La première image seule : si le service est injoignable, inutile d'attendre pour chacune des autres.
        premiere = image_wms(args.wms, taches[0][2], taches[0][3], taches[0][4], cache, args.rafraichir)
        images[(taches[0][0], taches[0][1])] = premiere
        if premiere[0] is None and "injoignable" in premiere[1]:
            for t in taches[1:]:
                images[(t[0], t[1])] = premiere
        else:
            with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
                res = ex.map(lambda t: image_wms(args.wms, t[2], t[3], t[4], cache, args.rafraichir), taches[1:])
                for t, r in zip(taches[1:], res):
                    images[(t[0], t[1])] = r
        rates = [(t, r[1]) for t, r in ((t, images[(t[0], t[1])]) for t in taches) if r[0] is None]
        if rates:
            print(f"  {len(rates)} image(s) non obtenue(s) : les fiches portent un cadre gris à leur place. "
                  f"Première raison : {rates[0][1]}")
        obtenues = [images[k][0] for k in images if images[k][0] is not None]
        if obtenues:
            releve_img = datetime.date.fromtimestamp(min(f.stat().st_mtime for f in obtenues))
            releve = min(releve, releve_img) if releve else releve_img

    # ---- Fiches -----------------------------------------------------------------
    zone_nom = Path(args.zone).stem
    periode = f"1er janvier au 31 décembre {args.annee}"
    txt_pred = jour(d_pred) + (" (date du fichier de carte)" if source_pred == "fichier" else "")
    tmp = Path(tempfile.mkdtemp(prefix="fiches_ugf_"))
    fiches, synthese, lignes_gpkg = [], [], []
    for i, u in enumerate(ugf.itertuples()):
        geom, cadre = u.geometry, cadres[i]
        x0, y0, cote = cadre
        from shapely.geometry import box
        fen = box(x0, y0, x0 + cote, y0 + cote)
        voisines = [g for j, g in enumerate(ugf.geometry) if j != i and g.intersects(fen)]
        s_ugf = geom.area / 1e4
        s_cl = float(ha[i].sum())
        pres = [k for k in sorted(classes, key=lambda k: -ha[i, k]) if ha[i, k] > 0]
        dans_cadre = set(np.unique(classe[max(int((transform.f - y0 - cote) // pas), 0):
                                          max(int(math.ceil((transform.f - y0) / pas)), 0),
                                          max(int((x0 - transform.c) // pas), 0):
                                          max(int(math.ceil((x0 + cote - transform.c) / pas)), 0)]).tolist())
        visibles = [k for k in sorted(classes) if k in dans_cadre]

        # Tableau : au-delà de huit essences, les moins étendues sont réunies.
        lignes, pastilles = [], []
        garde, reste = pres[:8], pres[8:]
        for k in garde:
            lignes.append(["", classes[k], fr(ha[i, k], 2), f"{fr(100 * ha[i, k] / s_cl, 0)}\u00a0%",
                           fr(conf_moy[i, k], 0)])
            pastilles.append(couleur(k))
        if reste:
            s_r = float(ha[i, reste].sum())
            lignes.append(["", f"Autres essences ({len(reste)})", fr(s_r, 2), f"{fr(100 * s_r / s_cl, 0)}\u00a0%", "-"])
            pastilles.append(None)
        c_moy = float((conf_moy[i] * ha[i]).sum() / s_cl) if s_cl > 0 else float("nan")
        if lignes:
            lignes.append(["", "Surface cartographiée", fr(s_cl, 2), "100\u00a0%", fr(c_moy, 0)])
            pastilles.append(None)
        hors = [classes[k] for k in visibles if k not in garde]
        note_tab = ("Surfaces comptées en pixels de 10 m dont le centre est dans l'unité. Confiance : probabilité "
                    "moyenne de l'essence retenue, de 0 à 100.")
        if hors:
            note_tab += " Sur la carte, hors de l'unité ou réunies ci-dessus : " + ", ".join(
                f'<font color="{matplotlib.colors.to_hex(couleur(k))}">■</font> {escape(classes[k])}'
                for k in visibles if k not in garde) + "."

        vols, res_cm = vols_de(geom, graphe)
        if vols:
            txt_vol, txt_vol_court = texte_vols(vols), texte_vols(vols, court=True)
            if sum(p for _, p in vols) > 1.05:
                txt_vol += " - emprises superposées, la photo affichée vient de l'une d'elles"
        elif args.sans_ign:
            txt_vol = txt_vol_court = "non demandée"
        elif graphe is None:
            txt_vol = txt_vol_court = "non disponible"
        else:
            txt_vol = txt_vol_court = "non renseignée par le graphe de mosaïquage"
        leg_photo = f"Prise de vue : {txt_vol_court}" + (f" · résolution d'origine {res_cm:g} cm"
                                                         if vols and res_cm else "")

        f1 = vignette_essences(tmp / f"e_{i}.png", cadre, geom, voisines, classe, num, i + 1, transform, visibles)
        photos, legendes = [], []
        for nom in ("ortho", "irc"):
            src_img, raison = images.get((i, nom), (None, "images IGN non demandées (--sans-ign)"))
            photos.append(vignette_photo(tmp / f"{nom}_{i}.jpg", cadre, geom, voisines, src_img, raison))
            legendes.append(leg_photo if src_img is not None else "Photo non obtenue.")
        cartes = [
            ("Essences prédites, carte non lissée", f1,
             f"Images satellite {args.annee} (AlphaEarth, pixel de 10 m) · prédiction du {txt_pred}. "
             "Couleurs estompées hors de l'unité ; blanc : non classé."),
            ("Orthophoto IGN, couleurs naturelles", photos[0], legendes[0]),
            ("Orthophoto IGN, infrarouge couleur", photos[1], legendes[1]),
        ]
        dates = [("Prise de vue aérienne IGN", escape(txt_vol)),
                 ("Images satellite de la carte", f"{periode} (synthèse annuelle AlphaEarth)"),
                 ("Prédiction de la carte", escape(txt_pred))]
        if releve:
            dates.append(("Photos et dates relevées le", jour(releve)))
        note = ("Infrarouge couleur : la végétation active ressort en rouge, d'autant plus vif qu'elle est "
                "vigoureuse ; les résineux sont plus sombres que les feuillus ; sols nus et coupes tirent vers "
                "le gris-bleu.")
        if vols:
            ecart = vols[0][0].year - int(args.annee)
            if ecart != 0:
                note = (f"La photo aérienne date de {vols[0][0].year}, les images de la carte de {args.annee} : "
                        f"une coupe ou un dépérissement survenu {'entre-temps' if ecart > 0 else 'depuis la photo'} "
                        f"se voit sur {'la photo, pas sur la carte' if ecart > 0 else 'la carte, pas sur la photo'}. "
                        ) + note
        sous = " · ".join(x for x in (u.detail, f"{fr(s_ugf, 2)} ha", f"dont {fr(s_cl, 2)} ha cartographiés"
                                      + (f" ({fr(100 * min(s_cl / s_ugf, 1), 0)}\u00a0%)" if s_ugf > 0 else "")) if x)
        fiches.append({"ancre": f"ugf{i}", "titre": u.titre, "sous": sous, "mot": mot,
                       "repere": f"{zone_nom} · carte {args.annee} · {i + 1}/{n}", "cartes": cartes,
                       "lignes": lignes, "pastilles": pastilles, "note_tableau": note_tab, "dates": dates,
                       "note_dates": note, "cle": u.cle})
        dom = pres[0] if pres else None
        sec = pres[1] if len(pres) > 1 else None
        synthese.append([u.titre, fr(s_ugf, 2), fr(s_cl, 2),
                         classes[dom] if dom is not None else "-",
                         f"{fr(100 * ha[i, dom] / s_cl, 0)}\u00a0%" if dom is not None else "-",
                         classes[sec] if sec is not None else "-",
                         f"{fr(100 * ha[i, sec] / s_cl, 0)}\u00a0%" if sec is not None else "-",
                         fr(c_moy, 0) if pres else "-", txt_vol_court])
        ligne = {"ugf": u.cle, "libelle": u.titre, "surface_ha": round(s_ugf, 2), "surface_classee_ha": round(s_cl, 2),
                 "essence_dominante": classes[dom] if dom is not None else None,
                 "part_dominante_pct": round(100 * ha[i, dom] / s_cl) if dom is not None else None,
                 "confiance_moyenne": round(c_moy) if pres else None,
                 "date_prise_de_vue": vols[0][0].isoformat() if vols else None,
                 "dates_prise_de_vue": txt_vol if vols else None,
                 "annee_images_carte": int(args.annee), "date_prediction": d_pred.isoformat()}
        for k in sorted(classes):
            if ha[:, k].sum() > 0:
                ligne[f"ha_{nom_colonne(classes[k])}"] = round(float(ha[i, k]), 2)
        lignes_gpkg.append(ligne)

    # ---- Page de synthèse ---------------------------------------------------------
    sources = ("Orthophotographies et dates de prise de vue : IGN, BD ORTHO (Géoplateforme, licence ouverte "
               "Etalab 2.0). Carte des essences : modèle entraîné sur les embeddings AlphaEarth.")
    titre_doc = f"Fiches par {'UGF' if mot == 'UGF' else 'entité'} - essences prédites, {zone_nom}, {args.annee}"
    toutes = sorted({d for g in ugf.geometry for d, _ in vols_de(g, graphe)[0]})
    if toutes:
        txt_zone = jour(toutes[0]) if len(toutes) == 1 else (
            f"du {jour(toutes[0])} au {jour(toutes[-1])} ({len(toutes)} jours de vol)")
    else:
        txt_zone = f"non disponible ({raison_dates})" if raison_dates else "non renseignée"
    params = [("Zone", escape(Path(args.zone).name)),
              ("Unités", f"{n} {'UGF' if mot == 'UGF' else 'entités'}, {fr(float(ugf.geometry.area.sum()) / 1e4, 1)} ha · "
                         + escape(Path(info["fichier"]).name)
                         + (f", réunies par la colonne « {escape(str(info['colonne']))} »" if info["colonne"]
                            else ", une fiche par entité (aucune colonne d'UGF)")
                         + (" · libellés de ugs.json" if info["ugs_json"] else "")),
              ("Carte des essences", f"{escape(f_ess.name)} : carte non lissée, pixel de 10 m, Lambert-93"),
              ("Images satellite de la carte", f"{periode} (synthèse annuelle AlphaEarth)"),
              ("Prédiction de la carte", escape(txt_pred)),
              ("Prise de vue aérienne IGN", escape(txt_zone)),
              ("Couches IGN", f"{escape(args.couche_ortho)} (couleurs naturelles) · {escape(args.couche_irc)} "
                              "(infrarouge couleur)")]
    if releve:
        params.append(("Photos et dates relevées le", jour(releve)))
    if info["sans_ugf"]:
        params.append(("Entités sans UGF", f"{info['sans_ugf']} entité(s) sans valeur de « {escape(str(info['colonne']))} », "
                                           "sans fiche"))
    histoire = [Paragraph(escape(titre_doc), ST["titre"]),
                Paragraph("Une page par unité : carte prédite non lissée, orthophoto IGN en couleurs naturelles "
                          "et en infrarouge couleur, au même cadrage, nord en haut.", ST["sous"]),
                table_cles(params, LARG * 0.74, part=0.27), Spacer(1, 10),
                Paragraph("Vue d'ensemble", ST["h1"]),
                table(["Unité", "Surface (ha)", "Cartographié (ha)", "Essence dominante", "Part", "Deuxième essence",
                       "Part", "Confiance", "Prise de vue IGN"], synthese,
                      [LARG * v for v in (0.17, 0.08, 0.10, 0.16, 0.055, 0.16, 0.055, 0.075, 0.145)],
                      gauche=(0, 3, 5, 8)),
                Spacer(1, 8),
                Paragraph("La date de prise de vue est celle du vol, lue dans le graphe de mosaïquage de la BD ORTHO ; "
                          "elle vaut pour les deux orthophotos, tirées du même vol. Les photos sont celles que le "
                          "service de l'IGN diffusait le jour du relevé : si l'IGN a mis en ligne un vol plus récent "
                          "sans mettre à jour son graphe, ou l'inverse, la date peut ne pas correspondre à l'image. "
                          "La carte des essences est une prédiction ; son exactitude est décrite dans le rapport "
                          "principal.", ST["note"])]
    for d in fiches:
        histoire += [PageBreak(), Fiche(d)]
    sortie = Path(args.sortie)
    sortie.parent.mkdir(parents=True, exist_ok=True)
    doc = document(sortie, titre_doc, sources, ATTRIBUTION)
    doc.build(histoire)
    print(f"Fiches écrites : {sortie} ({doc.page} pages, {n} fiche{'s' if n > 1 else ''})")

    if args.separees:
        dossier = sortie.with_suffix("")
        dossier.mkdir(parents=True, exist_ok=True)
        for d in fiches:
            nom = re.sub(r"[^\w.-]+", "_", f"{d['titre']}").strip("_") or d["ancre"]
            document(dossier / f"{nom}.pdf", d["titre"], sources, ATTRIBUTION).build([Fiche(d)])
        print(f"Une fiche par fichier : {dossier}")

    import geopandas as gpd
    table_ugf = gpd.GeoDataFrame(lignes_gpkg, geometry=list(ugf.geometry), crs="EPSG:2154")
    f_gpkg = livr / f"ugf_essences_{args.annee}.gpkg"
    if f_gpkg.exists():
        f_gpkg.unlink()
    table_ugf.to_file(f_gpkg, driver="GPKG", layer="ugf")
    f_gpkg.with_suffix(".qml").write_text(style_qgis_vecteur(classes, "essence_dominante"), encoding="utf-8")
    shutil.rmtree(tmp, ignore_errors=True)
    print(f"Synthèse par unité : {f_gpkg}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--livrables", required=True, help="dossier de l'étape produits (essences_<année>_l93.tif)")
    p.add_argument("--zone", required=True, help="zone cartographiée (parcels.gpkg d'un projet nemeton)")
    p.add_argument("--annee", type=int, required=True)
    p.add_argument("--ugf", default=None, help="couche des UGF si elle n'est ni tenements.gpkg ni la zone")
    p.add_argument("--colonne-ugf", default=None, help="colonne qui réunit les entités en UGF (défaut : ug_id...)")
    p.add_argument("--wms", default=WMS_DEFAUT)
    p.add_argument("--couche-ortho", default=COUCHE_ORTHO)
    p.add_argument("--couche-irc", default=COUCHE_IRC)
    p.add_argument("--wfs", default=WFS_DEFAUT)
    p.add_argument("--graphe", default=GRAPHE, help="couche WFS du graphe de mosaïquage (dates de prise de vue)")
    p.add_argument("--cache", default=None, help="dossier des images et dates IGN (défaut : <livrables>/cache_ign)")
    p.add_argument("--rafraichir", action="store_true", help="redemander images et dates à l'IGN")
    p.add_argument("--sans-ign", action="store_true", help="ne rien demander à l'IGN (fiches sans photo)")
    p.add_argument("--largeur-px", type=int, default=1000, help="côté maximal des photos demandées, en pixels")
    p.add_argument("--pixel-min", type=float, default=0.2, help="pixel le plus fin demandé, en mètres")
    p.add_argument("--jobs", type=int, default=4, help="téléchargements simultanés")
    p.add_argument("--separees", action="store_true", help="écrire aussi un PDF par UGF")
    p.add_argument("--sortie", required=True, help="fichier PDF à écrire")
    construire(p.parse_args())


if __name__ == "__main__":
    main()
