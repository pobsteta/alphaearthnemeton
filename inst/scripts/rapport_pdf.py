#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
rapport_pdf.py
==============
Rapport PDF de la carte des essences : méthode, étiquettes, validation,
dimensions AlphaEarth, cartes, synthèse par parcelle et contrôles.

Le lanceur l'appelle à l'étape « rapport ». Appel direct :

  essences_aef/venv/bin/python rapport_pdf.py --travail essences_aef \\
      --modele essences_aef/modele_bdforet_parcels_30km_2024 \\
      --cartes essences_aef/carte_bdforet --livrables essences_aef/livrables_... \\
      --embeddings essences_aef/embeddings_bdforet_parcels_30km_2024.parquet \\
      --zone parcels.gpkg --annee 2024 --source bdforet --sortie rapport.pdf

Chaque partie est sautée, avec une mention, si ses fichiers manquent. Les tableaux
de contrôle (BD Forêt, OSO) viennent de verifier_carte.py ; les cartes et la synthèse
par parcelle viennent de l'étape « produits ».

Dépendances en plus de celles du script principal : matplotlib, reportlab.
"""
import argparse
import datetime
import json
import re
import sys
import tempfile
from pathlib import Path
from xml.sax.saxutils import escape

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT, TA_RIGHT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import cm
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (Image, KeepTogether, PageBreak, Paragraph, SimpleDocTemplate,
                                Spacer, Table, TableStyle)

sys.path.insert(0, str(Path(__file__).resolve().parent))
from essences_alphaearth import APOSTROPHES, ATTRIBUTION, PALETTE, nettoyer_nom  # noqa: E402

# Encres et teintes : texte principal, texte secondaire, filets, dégradé d'une seule teinte.
ENCRE, GRIS, FILET, AXE = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLEUS = ["#ffffff", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]
RAMPE = LinearSegmentedColormap.from_list("bleus", BLEUS)
RAMPE_CONF = LinearSegmentedColormap.from_list("confiance", BLEUS[1:])
GRIS_AUTRES = (0.62, 0.62, 0.62)
SEUIL_CONF = 50
LARGEUR = A4[0] - 3.6 * cm

# Correspondance des postes BD Forêt avec les classes PureForest (noms anglais du jeu d'origine).
PUREFOREST = {"chênes décidus": ["Deciduous oak"], "chênes sempervirents": ["Evergreen oak"],
              "hêtre": ["Beech"], "châtaignier": ["Chestnut"], "robinier": ["Black locust"],
              "pin maritime": ["Maritime pine"], "pin sylvestre": ["Scotch pine"],
              "pin laricio ou pin noir": ["Black pine"], "pin d'alep": ["Aleppo pine"],
              "sapin ou épicéa": ["Fir", "Spruce"], "mélèze": ["Larch"], "douglas": ["Douglas"]}


# --------------------------------------------------------------------------
# Mise en forme
# --------------------------------------------------------------------------

def polices():
    d = Path(matplotlib.get_data_path()) / "fonts" / "ttf"
    pdfmetrics.registerFont(TTFont("Texte", str(d / "DejaVuSans.ttf")))
    pdfmetrics.registerFont(TTFont("Texte-Gras", str(d / "DejaVuSans-Bold.ttf")))
    pdfmetrics.registerFontFamily("Texte", normal="Texte", bold="Texte-Gras", italic="Texte", boldItalic="Texte-Gras")
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "text.color": ENCRE,
                         "axes.edgecolor": AXE, "axes.labelcolor": GRIS, "xtick.color": GRIS,
                         "ytick.color": GRIS, "axes.linewidth": 0.6, "figure.dpi": 100})


ST = {
    "titre": ParagraphStyle("titre", fontName="Texte-Gras", fontSize=19, leading=23, textColor=ENCRE, spaceAfter=4),
    "sous": ParagraphStyle("sous", fontName="Texte", fontSize=10, leading=14, textColor=GRIS, spaceAfter=10),
    "h1": ParagraphStyle("h1", fontName="Texte-Gras", fontSize=13, leading=17, textColor=ENCRE, spaceBefore=14, spaceAfter=6),
    "h2": ParagraphStyle("h2", fontName="Texte-Gras", fontSize=10, leading=13, textColor=ENCRE, spaceBefore=8, spaceAfter=4),
    "p": ParagraphStyle("p", fontName="Texte", fontSize=9, leading=13, textColor=ENCRE, spaceAfter=5),
    "puce": ParagraphStyle("puce", fontName="Texte", fontSize=9, leading=13, textColor=ENCRE, leftIndent=12,
                           bulletIndent=2, spaceAfter=2),
    "note": ParagraphStyle("note", fontName="Texte", fontSize=7.5, leading=10.5, textColor=GRIS, spaceAfter=6),
    "cel": ParagraphStyle("cel", fontName="Texte", fontSize=7.5, leading=9.5, textColor=ENCRE, alignment=TA_LEFT),
    "celd": ParagraphStyle("celd", fontName="Texte", fontSize=7.5, leading=9.5, textColor=ENCRE, alignment=TA_RIGHT),
    "tete": ParagraphStyle("tete", fontName="Texte-Gras", fontSize=7.5, leading=9.5, textColor=ENCRE, alignment=TA_LEFT),
    "teted": ParagraphStyle("teted", fontName="Texte-Gras", fontSize=7.5, leading=9.5, textColor=ENCRE, alignment=TA_RIGHT),
    "tetep": ParagraphStyle("tetep", fontName="Texte-Gras", fontSize=6.8, leading=8.5, textColor=ENCRE,
                            alignment=TA_RIGHT, splitLongWords=0),
    "cle": ParagraphStyle("cle", fontName="Texte-Gras", fontSize=15, leading=18, textColor=ENCRE),
    "clel": ParagraphStyle("clel", fontName="Texte", fontSize=7.5, leading=10, textColor=GRIS),
}


def P(texte, style="p"):
    return Paragraph(texte, ST[style])


def puces(lignes):
    return [Paragraph(t, ST["puce"], bulletText="\u2022") for t in lignes]


def fr(v, d=1, vide="-"):
    """Nombre à la française : virgule décimale, espace fine pour les milliers."""
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return vide
    s = f"{v:,.{d}f}".replace(",", "\u202f").replace(".", ",")
    return s


def nombre(texte):
    """Réglage numérique reçu en texte (« 0.5 », « 30 ») rendu à la française."""
    try:
        return f"{float(texte):g}".replace(".", ",")
    except (TypeError, ValueError):
        return str(texte)


def pct(v, d=0):
    return "-" if v is None or not np.isfinite(v) else fr(100 * v, d) + "\u00a0%"


def tableau(entetes, lignes, largeurs=None, gauche=(0,), total=False, serre=False):
    """Tableau sobre : en-tête en gras, filets fins, nombres alignés à droite."""
    n = len(entetes)
    if largeurs is None:
        largeurs = [LARGEUR / n] * n
    else:
        f = LARGEUR / sum(largeurs)
        largeurs = [x * f for x in largeurs]
    data = [[Paragraph(escape(str(h)), ST["tete" if i in gauche else ("tetep" if serre else "teted")])
             for i, h in enumerate(entetes)]]
    for lg in lignes:
        data.append([Paragraph(escape(str(c)), ST["cel" if i in gauche else "celd"]) for i, c in enumerate(lg)])
    t = Table(data, colWidths=largeurs, repeatRows=1)
    style = [("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
             ("LINEBELOW", (0, 0), (-1, 0), 0.8, colors.HexColor(AXE)),
             ("LINEBELOW", (0, 1), (-1, -1), 0.3, colors.HexColor(FILET)),
             ("TOPPADDING", (0, 0), (-1, -1), 2.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
             ("LEFTPADDING", (0, 0), (-1, -1), 3), ("RIGHTPADDING", (0, 0), (-1, -1), 3)]
    if total and len(data) > 2:
        style += [("LINEABOVE", (0, -1), (-1, -1), 0.8, colors.HexColor(AXE)),
                  ("FONTNAME", (0, -1), (-1, -1), "Texte-Gras")]
    t.setStyle(TableStyle(style))
    return t


def image(fig, dossier, nom, largeur=None):
    """Enregistre la figure et la renvoie comme image du rapport, à la largeur demandée."""
    f = Path(dossier) / f"{nom}.png"
    fig.savefig(f, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    h, w = plt.imread(f).shape[:2]
    largeur = largeur or LARGEUR
    return Image(str(f), width=largeur, height=largeur * h / w)


def couleur(k):
    c = PALETTE[int(k) % len(PALETTE)]
    return (c[0] / 255, c[1] / 255, c[2] / 255)


def echelle(ax, etendue_m):
    """Barre d'échelle discrète en bas à gauche."""
    cible = etendue_m / 5
    pas = min([100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000], key=lambda v: abs(v - cible))
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    by = y0 - 0.035 * (y1 - y0)                 # sous le cadre, pour ne rien recouvrir
    ax.plot([x0, x0 + pas], [by, by], color=ENCRE, lw=1.5, solid_capstyle="butt", clip_on=False)
    ax.text(x0 + pas + 0.012 * (x1 - x0), by, f"{pas / 1000:g} km" if pas >= 1000 else f"{pas:g} m",
            ha="left", va="center", fontsize=7, color=ENCRE, clip_on=False)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)


def carte_nue(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("")
    ax.set_ylabel("")
    for s in ax.spines.values():
        s.set_color(AXE)
        s.set_linewidth(0.6)
    ax.set_aspect("equal")


# --------------------------------------------------------------------------
# Lecture des résultats
# --------------------------------------------------------------------------

def lire_confusions(dossier):
    """{titre: matrice} ; lignes = essences de référence, colonnes = essences prédites."""
    sortie = {}
    for nom, titre in (("confusion_blocs.csv", "Validation croisée par blocs spatiaux"),
                       ("confusion_val.csv", "Lot de validation"), ("confusion_test.csv", "Lot de test")):
        f = Path(dossier) / nom
        if f.exists():
            cm = pd.read_csv(f, index_col=0)
            cm.index = [nettoyer_nom(re.sub(r"^vrai_", "", str(i))) for i in cm.index]
            cm.columns = [nettoyer_nom(re.sub(r"^predit_", "", str(c))) for c in cm.columns]
            sortie[titre] = cm
    return sortie


def metriques(cm):
    """Mesures globales et par essence tirées d'une matrice de confusion."""
    m = cm.to_numpy(dtype=float)
    vrai, pred, juste = m.sum(axis=1), m.sum(axis=0), np.diag(m)
    with np.errstate(divide="ignore", invalid="ignore"):
        rappel = np.where(vrai > 0, juste / vrai, np.nan)
        precision = np.where(pred > 0, juste / pred, 0.0)
        f1 = np.where(precision + rappel > 0, 2 * precision * rappel / (precision + rappel), 0.0)
    present = vrai > 0
    par = pd.DataFrame({"precision": precision, "rappel": rappel, "f1": f1, "effectif": vrai}, index=cm.index)
    glob = {"precision_globale": juste.sum() / m.sum(), "precision_equilibree": np.nanmean(rappel[present]),
            "f1_macro": f1[present].mean(), "f1_pondere": (f1[present] * vrai[present]).sum() / vrai[present].sum(),
            "lignes": int(m.sum())}
    return glob, par[present]


def lire_rapport_txt(dossier):
    f = Path(dossier) / "rapport.txt"
    tete, regroupements = "", []
    if f.exists():
        lignes = f.read_text(encoding="utf-8").splitlines()
        tete = lignes[0] if lignes else ""
        regroupements = [x.split(":", 1)[1].strip() for x in lignes[:12] if x.startswith("Regroupement")]
    return tete, regroupements


def fusions(regroupements):
    """{nom d'origine en minuscules: nom de la classe fusionnée}."""
    d = {}
    for r in regroupements:
        m = re.match(r"classes fusionnées\s*:\s*(.+?)\s*->\s*(.+?)\s*\(", r)
        if m:
            for a in m.group(1).split(" + "):
                d[a.strip().lower()] = m.group(2).strip()
    return d


def tuiles_de_la_zone(dossier, annee, zone):
    """Cartes de l'année qui recoupent la zone : le dossier peut en contenir d'autres zones."""
    import rasterio
    from rasterio.warp import transform_bounds
    from shapely.geometry import box
    emprise = box(*zone.total_bounds)
    garde = []
    for f in sorted(Path(dossier).glob(f"essences_{annee}_*.tif")):
        with rasterio.open(f) as ds:
            if box(*transform_bounds(ds.crs, "EPSG:2154", *ds.bounds)).intersects(emprise):
                garde.append(f)
    return garde


def somme_csv(tuiles, suffixe):
    """Somme, sur les tuiles de la zone, d'un tableau croisé écrit par verifier_carte.py."""
    total = None
    for f in [t.with_name(t.stem + suffixe) for t in tuiles]:
        if not f.exists():
            continue
        t = pd.read_csv(f, index_col=0)
        t = t.apply(pd.to_numeric, errors="coerce") if suffixe != "_accord_oso.csv" else t[["surface_ha"]]
        total = t if total is None else total.add(t, fill_value=0)
    return total


def type_pur(tfv):
    """Nom d'essence d'un poste mono-essence de la BD Forêt, sinon None."""
    s = APOSTROPHES.sub("'", str(tfv)).strip()
    if not re.match(r"^For[êe]t\s+ferm[ée]e", s, flags=re.I) or re.search(r"m[ée]lange", s, flags=re.I):
        return None
    if not re.search(r"\bpurs?\b", s, flags=re.I):
        return None
    s = re.sub(r"^For[êe]t\s+ferm[ée]e\s+(?:de\s+|d'\s*|à\s+)?", "", s, flags=re.I)
    return nettoyer_nom(re.sub(r"\bpurs?\b", "", s, flags=re.I))


def accord_types_purs(croise, fus, du_modele):
    """Pour chaque poste mono-essence : surface, surface classée dans la bonne essence.
    `du_modele` : noms des classes que le modèle sait prédire, en minuscules."""
    if croise is None:
        return None
    cols = {c.lower(): c for c in croise.columns if c != "TOTAL"}
    lignes = []
    for tfv, row in croise.drop(index="TOTAL", errors="ignore").iterrows():
        nom = type_pur(tfv)
        if nom is None:
            continue
        attendus = {nom.lower(), fus.get(nom.lower(), "").lower()} | {x.lower() for x in PUREFOREST.get(nom.lower(), [])}
        attendus.discard("")
        cibles = [cols[x] for x in attendus if x in cols]          # colonnes présentes = essences prédites sur la zone
        connu = bool(attendus & du_modele)
        tot = float(row.drop(labels="TOTAL", errors="ignore").sum())
        lignes.append({"type": tfv, "essence": nom, "surface": tot,
                       "juste": float(row[list(dict.fromkeys(cibles))].sum()) if cibles else 0.0, "connu": connu})
    return pd.DataFrame(lignes) if lignes else None


def reduire_colonnes(t, maxi=5):
    """Garde les `maxi` colonnes les plus étendues, regroupe les autres."""
    corps = t.drop(columns="TOTAL", errors="ignore")
    if corps.shape[1] <= maxi:
        return t
    ordre = corps.drop(index="TOTAL", errors="ignore").sum().sort_values(ascending=False).index
    garde = list(ordre[:maxi])
    out = corps[garde].copy()
    out["Autres essences"] = corps[list(ordre[maxi:])].sum(axis=1)
    out["TOTAL"] = corps.sum(axis=1)
    return out


# --------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------

def figure_etiquettes(etiq, zone, tmp):
    classes = etiq.drop_duplicates("class_index").set_index("class_index")["class_name"].sort_index()
    fig, ax = plt.subplots(figsize=(6.3, 4.6))
    for k, nom in classes.items():
        d = etiq[etiq["class_index"] == k]
        ax.scatter(d.geometry.x, d.geometry.y, s=2.2, color=couleur(k), linewidths=0, label=nettoyer_nom(nom))
    zone.boundary.plot(ax=ax, color=ENCRE, linewidth=0.9)
    carte_nue(ax)
    ax.margins(0.03)
    echelle(ax, ax.get_xlim()[1] - ax.get_xlim()[0])
    leg = ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=7.5, markerscale=4,
                    handletextpad=0.3, title="Essence de l'étiquette", title_fontsize=7.5)
    leg.get_title().set_color(GRIS)
    return image(fig, tmp, "etiquettes", LARGEUR)


def figure_confusion(mat, tmp, nom):
    m = mat.to_numpy(dtype=float)
    garde = m.sum(axis=1) > 0
    lignes = mat.index[garde]
    cols = [c for c in mat.columns if c in set(lignes) or mat[c].sum() > 0]
    part = mat.loc[lignes, cols].to_numpy(dtype=float)
    part = part / part.sum(axis=1, keepdims=True)
    n, k = part.shape
    fig, ax = plt.subplots(figsize=(min(6.6, 1.9 + 0.42 * k), min(6.0, 1.3 + 0.36 * n)))
    ax.imshow(part, cmap=RAMPE, vmin=0, vmax=1, aspect="auto")
    for i in range(n):
        for j in range(k):
            if part[i, j] >= 0.005:
                ax.text(j, i, f"{100 * part[i, j]:.0f}", ha="center", va="center", fontsize=6.5,
                        color="#ffffff" if part[i, j] > 0.55 else ENCRE)
    ax.set_xticks(range(k), cols, rotation=40, ha="right", fontsize=7)
    ax.set_yticks(range(n), lignes, fontsize=7)
    ax.set_xlabel("Essence prédite")
    ax.set_ylabel("Essence de référence")
    ax.set_xticks(np.arange(-0.5, k), minor=True)
    ax.set_yticks(np.arange(-0.5, n), minor=True)
    ax.grid(which="minor", color="#ffffff", linewidth=1.2)
    ax.tick_params(which="both", length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    return image(fig, tmp, nom, min(LARGEUR, (1.9 + 0.42 * k) / 6.6 * LARGEUR + 2 * cm))


def figure_importance(t, tmp):
    foret = "foret_aleatoire" in t.columns
    col = "foret_aleatoire" if foret else "perte_globale"
    d = t[col].sort_values(ascending=False).head(15)[::-1]
    fig, ax = plt.subplots(figsize=(5.2, 3.3))
    ax.barh(d.index, d.to_numpy(), height=0.55, color=couleur(0))
    for y, v in enumerate(d.to_numpy()):
        ax.text(v, y, " " + fr(100 * v, 1) + (" %" if foret else ""), va="center", ha="left", fontsize=6.5, color=ENCRE)
    ax.set_xlim(0, d.max() * 1.18)
    ax.set_xticks([])
    ax.tick_params(axis="y", length=0, labelsize=7)
    for s in ("top", "right", "bottom"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("Part de l'importance dans la forêt aléatoire" if foret else "Perte de précision équilibrée au mélange (points)")
    return image(fig, tmp, "importance", LARGEUR * 0.72)


def rgba(carte, classes, replier=None):
    img = np.ones(carte.shape + (4,))
    img[..., 3] = 0
    for k in classes:
        m = carte == k
        if m.any():
            img[m] = (GRIS_AUTRES if replier and k in replier else couleur(k)) + (1,)
    return img


def figure_carte(carte, etendue, zone, classes, surfaces, tmp, nom, titre_legende):
    present = [k for k in sorted(classes) if surfaces.get(k, 0) > 0]
    # Au-delà de huit essences, les moins étendues sont regroupées en gris sur la figure.
    replier = set(sorted(present, key=lambda k: -surfaces[k])[8:]) if len(present) > 8 else set()
    h, w = carte.shape
    fig, ax = plt.subplots(figsize=(6.3, min(6.6, max(2.6, 6.3 * 0.72 * h / w))))
    ax.imshow(rgba(carte, classes, replier), extent=etendue, interpolation="nearest")
    zone.boundary.plot(ax=ax, color=ENCRE, linewidth=0.5)
    ax.set_xlim(etendue[0], etendue[1])
    ax.set_ylim(etendue[2], etendue[3])
    carte_nue(ax)
    echelle(ax, etendue[1] - etendue[0])
    pieces = [Patch(facecolor=couleur(k), edgecolor="none",
                    label=f"{classes[k]}  ({fr(surfaces[k], 1)} ha)") for k in present if k not in replier]
    if replier:
        pieces.append(Patch(facecolor=GRIS_AUTRES, edgecolor="none",
                            label=f"Autres essences  ({fr(sum(surfaces[k] for k in replier), 1)} ha)"))
    leg = ax.legend(handles=pieces, loc="center left", bbox_to_anchor=(1.01, 0.5), frameon=False, fontsize=7.5,
                    handlelength=1.1, handleheight=1.1, title=titre_legende, title_fontsize=7.5)
    leg.get_title().set_color(GRIS)
    return image(fig, tmp, nom, LARGEUR)


def figure_brute_confiance(brute, conf, etendue, zone, classes, tmp):
    h, w = brute.shape
    fig, axes = plt.subplots(1, 2, figsize=(6.6, min(4.6, max(2.2, 3.1 * h / w + 0.5))))
    axes[0].imshow(rgba(brute, classes), extent=etendue, interpolation="nearest")
    axes[0].set_title("Carte avant lissage", fontsize=8, color=ENCRE, loc="left")
    c = np.ma.masked_where(brute == 255, conf)
    im = axes[1].imshow(c, extent=etendue, cmap=RAMPE_CONF, vmin=0, vmax=100, interpolation="nearest")
    axes[1].set_title("Confiance du modèle (0 à 100)", fontsize=8, color=ENCRE, loc="left")
    for ax in axes:
        zone.boundary.plot(ax=ax, color=ENCRE, linewidth=0.4)
        ax.set_xlim(etendue[0], etendue[1])
        ax.set_ylim(etendue[2], etendue[3])
        carte_nue(ax)
    # Échelle de couleur dans un cadre à part, pour que les deux cartes gardent la même taille.
    cb = fig.colorbar(im, cax=axes[1].inset_axes([1.03, 0.0, 0.035, 1.0]))
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7, length=0)
    fig.subplots_adjust(wspace=0.08, right=0.93)
    return image(fig, tmp, "brute_confiance", LARGEUR)


# --------------------------------------------------------------------------
# Rapport
# --------------------------------------------------------------------------

def pied(canvas, doc):
    canvas.saveState()
    canvas.setFont("Texte", 7.5)
    canvas.setFillColor(colors.HexColor(GRIS))
    canvas.drawString(1.8 * cm, 1.1 * cm, doc.titre_court)
    canvas.drawRightString(A4[0] - 1.8 * cm, 1.1 * cm, f"Page {doc.page}")
    canvas.restoreState()


def construire(args):
    import geopandas as gpd
    import rasterio
    polices()
    tmp = tempfile.mkdtemp(prefix="rapport_essences_")
    modele, cartes, livr = Path(args.modele), Path(args.cartes), Path(args.livrables)
    bdf_mode = args.source == "bdforet"
    nom_zone = Path(args.zone).stem
    zone = gpd.read_file(args.zone).to_crs("EPSG:2154")
    tete, regroupements = lire_rapport_txt(modele)
    fus = fusions(regroupements)
    confusions = lire_confusions(modele)
    emb = pd.read_parquet(args.embeddings) if args.embeddings and Path(args.embeddings).exists() else None
    if emb is not None:
        emb["class_name"] = emb["class_name"].map(nettoyer_nom)
    manque = []

    # --- cartes Lambert-93 de l'étape produits -----------------------------
    prod = json.loads((livr / "produits.json").read_text(encoding="utf-8")) if (livr / "produits.json").exists() else None
    carte = lisse = conf = etendue = None
    classes, surf_brut, surf_lisse = {}, {}, {}
    if prod:
        with rasterio.open(livr / prod["fichiers"]["essences"]) as ds:
            carte = ds.read(1)
            b = ds.bounds
            etendue = (b.left, b.right, b.bottom, b.top)
            classes = {int(k): v for k, v in json.loads(ds.tags().get("CLASSES", "{}")).items()}
            ha = abs(ds.transform.a * ds.transform.e) / 1e4
        lisse = rasterio.open(livr / prod["fichiers"]["essences_lissee"]).read(1)
        conf = rasterio.open(livr / prod["fichiers"]["confiance"]).read(1)
        surf_brut = {k: float((carte == k).sum()) * ha for k in classes}
        surf_lisse = {k: float((lisse == k).sum()) * ha for k in classes}
    else:
        manque.append("les produits cartographiques (étape produits)")

    # --- contrôles de verifier_carte.py -------------------------------------
    tuiles = tuiles_de_la_zone(cartes, args.annee, zone)
    x_bdf = somme_csv(tuiles, "_vs_bdforet.csv")
    x_oso = somme_csv(tuiles, "_vs_oso.csv")
    a_oso = somme_csv(tuiles, "_accord_oso.csv")
    f_cl = modele / "classes.json"
    du_modele = ({nettoyer_nom(v).lower() for v in json.loads(f_cl.read_text(encoding="utf-8")).values()}
                 if f_cl.exists() else {c.lower() for c in (x_bdf.columns if x_bdf is not None else [])})
    purs = accord_types_purs(x_bdf, fus, du_modele)

    # --- chiffres clés --------------------------------------------------------
    cm_ref = next(iter(confusions.values()), None)
    glob, par_classe = metriques(cm_ref) if cm_ref is not None else (None, None)
    cles = []
    if prod:
        cles.append((fr(prod["surface_classee_ha"], 0) + " ha", "surface classée"))
        cles.append((str(sum(1 for v in surf_brut.values() if v > 0)), "essences sur la carte"))
    if glob:
        cles.append((pct(glob["precision_globale"]), "précision globale en validation"))
        cles.append((fr(glob["f1_macro"], 2), "F1 macro en validation"))
    if purs is not None and purs.loc[purs["connu"], "surface"].sum() > 0:
        c = purs[purs["connu"]]
        cles.append((pct(c["juste"].sum() / c["surface"].sum()), "accord avec les peuplements purs de la BD Forêt, sur la zone"))

    H = []
    H.append(P("Carte des essences forestières à 10 m", "titre"))
    H.append(P(f"Zone « {escape(nom_zone)} » · embeddings AlphaEarth {args.annee} · étiquettes "
               f"{'BD Forêt V2 régionale' if bdf_mode else 'PureForest'} · rapport du "
               f"{datetime.date.today().strftime('%d/%m/%Y')}", "sous"))
    if cles:
        t = Table([[Paragraph(v, ST["cle"]) for v, _ in cles], [Paragraph(escape(lab), ST["clel"]) for _, lab in cles]],
                  colWidths=[LARGEUR / len(cles)] * len(cles))
        t.setStyle(TableStyle([("VALIGN", (0, 0), (-1, -1), "TOP"), ("LEFTPADDING", (0, 0), (-1, -1), 0),
                               ("LINEABOVE", (0, 0), (-1, 0), 0.8, colors.HexColor(AXE)),
                               ("LINEBELOW", (0, 1), (-1, 1), 0.8, colors.HexColor(AXE)),
                               ("TOPPADDING", (0, 0), (-1, 0), 8), ("BOTTOMPADDING", (0, 1), (-1, 1), 8)]))
        H += [t, Spacer(1, 8)]

    # 1. Méthode ---------------------------------------------------------------
    H.append(P("1. Méthode", "h1"))
    if bdf_mode:
        H += puces([
            f"<b>Étiquettes.</b> Points tirés dans les polygones mono-essence de la BD Forêt V2, dans un rayon de "
            f"{nombre(args.rayon)} km autour de la zone, à plus de 20 m du bord des polygones.",
            "<b>Filtre OSO.</b> Les points dont le type OSO (feuillus ou conifères) contredit la BD Forêt sont retirés.",
            f"<b>Zone tenue à l'écart.</b> Les polygones à moins de {nombre(args.exclusion)} m de la zone ne servent pas "
            "à l'apprentissage : le contrôle final sur la zone est indépendant dans l'espace.",
            f"<b>Variables.</b> Pour chaque point, les 64 valeurs de l'embedding annuel AlphaEarth {args.annee} du pixel de 10 m.",
            f"<b>Modèle.</b> Forêt aléatoire, validée par validation croisée sur des blocs spatiaux de {nombre(args.bloc)} km.",
            "<b>Carte.</b> Le modèle classe chaque pixel de la zone situé dans le masque forêt de la BD Forêt V2."])
    else:
        H += puces([
            "<b>Étiquettes.</b> Placettes mono-essence du jeu PureForest de l'IGN (50 m de côté), toute la France.",
            f"<b>Variables.</b> Pour chaque placette, la moyenne des embeddings annuels AlphaEarth {args.annee_etiquettes or args.annee} "
            "de ses pixels intérieurs (64 valeurs).",
            "<b>Modèle.</b> Forêt aléatoire, évaluée sur les lots de validation et de test de PureForest, découpés par forêt.",
            "<b>Carte.</b> Le modèle classe chaque pixel de la zone situé dans le masque forêt de la BD Forêt V2."])
    H.append(Spacer(1, 4))
    params = [("Source des étiquettes", "BD Forêt V2 régionale, filtrée par OSO" if bdf_mode else "PureForest (IGN)"),
              ("Année des embeddings de la carte", str(args.annee)),
              ("Modèle et validation", tete.replace("Modèle : ", "") or "non renseigné")]
    if bdf_mode:
        params += [("Rayon des étiquettes", f"{nombre(args.rayon)} km"), ("Blocs de validation", f"{nombre(args.bloc)} km")]
    params += [(f"Regroupement {i + 1}", r) for i, r in enumerate(regroupements)]
    if prod and prod.get("date_prediction"):
        j = datetime.date.fromisoformat(prod["date_prediction"])
        params.append(("Date de prédiction", j.strftime("%d/%m/%Y")
                       + (" (date du fichier de carte)" if prod.get("date_prediction_source") == "fichier" else "")))
    params += [("Masque forêt", f"BD Forêt V2, postes exclus : {args.codes_exclus}" if args.masque == "oui" else "aucun")]
    if prod:
        params.append(("Lissage de la carte", f"filtre majoritaire {prod['fenetre']} x {prod['fenetre']} pixels, "
                                              f"taches de moins de {fr(prod['surface_min_ha'], 2)} ha fusionnées"))
    H.append(tableau(["Réglage", "Valeur"], params, [1.2, 2.6], gauche=(0, 1)))

    # 2. Étiquettes -------------------------------------------------------------
    H.append(P("2. Étiquettes d'apprentissage", "h1"))
    if emb is not None:
        agg = {"points": ("patch_id", "size")}
        if "id_polygone" in emb.columns:
            agg["polygones"] = ("id_polygone", "nunique")
        if "bloc" in emb.columns:
            agg["blocs"] = ("bloc", "nunique")
        eff = emb.groupby("class_name").agg(**agg).sort_values("points", ascending=False)
        if "split" in emb.columns and emb["split"].nunique() > 1:
            lots = emb.groupby(["class_name", "split"]).size().unstack(fill_value=0)
            eff = lots.reindex(columns=[c for c in ("train", "val", "test") if c in lots.columns])
            eff.columns = [{"train": "apprentissage", "val": "validation", "test": "test"}[c] for c in eff.columns]
            eff = eff.sort_values(eff.columns[0], ascending=False)
        if "groupe" in emb.columns:
            eff.insert(0, "groupe", emb.drop_duplicates("class_name").set_index("class_name")["groupe"]
                       .map({"feuillus": "feuillus", "coniferes": "conifères"}))
        lignes = [[n] + [fr(v, 0) if isinstance(v, (int, float, np.integer, np.floating)) else v for v in r]
                  for n, r in zip(eff.index, eff.to_numpy().tolist())]
        H.append(P(f"{fr(len(emb), 0)} {'points' if bdf_mode else 'placettes'} et {emb['class_name'].nunique()} essences "
                   "entrent dans le modèle."))
        H.append(tableau(["Essence"] + list(eff.columns), lignes, [2.2] + [1] * len(eff.columns),
                         gauche=(0, 1) if "groupe" in eff.columns else (0,)))
    else:
        manque.append("le tableau d'embeddings")
    f_suivi = Path(str(args.etiquettes).replace(".gpkg", "_classes.csv")) if args.etiquettes else None
    if f_suivi and f_suivi.exists():
        s = pd.read_csv(f_suivi, index_col=0)
        s.index = [nettoyer_nom(i) for i in s.index]
        H.append(P("Détail du tirage", "h2"))
        H.append(tableau(["Essence", "Polygones", "Points tirés", "Après filtre OSO", "Blocs", "Retenue"],
                         [[n, fr(r.polygones, 0), fr(r.points_tires, 0), fr(r.points_apres_oso, 0), fr(r.blocs, 0), r.retenue]
                          for n, r in s.iterrows()], [2.2, 1, 1, 1.2, 0.8, 0.8], gauche=(0, 5)))
        H.append(P("Une essence est abandonnée si elle compte trop peu de polygones ou un seul bloc spatial.", "note"))
    if args.etiquettes and Path(args.etiquettes).exists():
        etiq = gpd.read_file(args.etiquettes).to_crs("EPSG:2154")
        if etiq.geom_type.isin(["Point"]).all() and len(etiq):
            H.append(KeepTogether([figure_etiquettes(etiq, zone, tmp),
                                   P("Répartition des points d'apprentissage. Le contour noir est la zone à "
                                     "cartographier, tenue à l'écart de l'apprentissage.", "note")]))

    # 3. Validation --------------------------------------------------------------
    H.append(P("3. Validation du modèle", "h1"))
    if confusions:
        for i, (titre, mat) in enumerate(confusions.items()):
            g, par = metriques(mat)
            H.append(P(escape(titre), "h2"))
            H.append(tableau(["Lignes évaluées", "Précision globale", "Précision équilibrée", "F1 macro", "F1 pondéré"],
                             [[fr(g["lignes"], 0), pct(g["precision_globale"], 1), pct(g["precision_equilibree"], 1),
                               fr(g["f1_macro"], 3), fr(g["f1_pondere"], 3)]], gauche=()))
            H.append(Spacer(1, 4))
            H.append(tableau(["Essence", "Précision", "Rappel", "F1", "Effectif"],
                             [[n, fr(r.precision, 2), fr(r.rappel, 2), fr(r.f1, 2), fr(r.effectif, 0)]
                              for n, r in par.sort_values("effectif", ascending=False).iterrows()], [2.4, 1, 1, 1, 1]))
            H.append(KeepTogether([Spacer(1, 6), figure_confusion(mat, tmp, f"confusion_{i}"),
                                   P("Matrice de confusion, en pourcentage de chaque essence de référence (lignes). "
                                     "La diagonale donne le rappel.", "note")]))
        faibles = par_classe[par_classe["rappel"] < 0.5].index.tolist() if par_classe is not None else []
        if faibles:
            H.append(P("<b>Essences mal reconnues</b> (rappel inférieur à 0,5) : " + escape(", ".join(faibles)) +
                       ". Leur absence sur la carte ne prouve pas leur absence sur le terrain."))
        if bdf_mode:
            H.append(P("La validation mesure l'accord avec la BD Forêt sur des blocs que le modèle n'a pas appris. "
                       "Elle ne mesure pas l'accord avec le terrain.", "note"))
    else:
        manque.append("les matrices de confusion")

    # 4. Dimensions ---------------------------------------------------------------
    f_imp = modele / "importance_dimensions.csv"
    if f_imp.exists():
        t = pd.read_csv(f_imp, index_col=0)
        H.append(P("4. Dimensions AlphaEarth les plus utiles", "h1"))
        H.append(P("Les 64 dimensions n'ont pas de signification physique publiée. Ce classement dit seulement "
                   "lesquelles servent au modèle : part dans la forêt aléatoire, perte de précision quand la dimension "
                   "est mélangée, et écart entre une essence et les autres, en écarts-types."))
        H.append(figure_importance(t, tmp))
        if "foret_aleatoire" in t.columns:
            cumul = t["foret_aleatoire"].sort_values(ascending=False).cumsum().to_numpy()
            H.append(P(f"{int((cumul < 0.5).sum()) + 1} dimensions portent la moitié de l'importance du modèle et "
                       f"{int((cumul < 0.9).sum()) + 1} en portent 90 %. Mélanger une seule dimension coûte plus de "
                       f"0,5 point de précision équilibrée pour {int((t['perte_globale'] > 0.005).sum())} d'entre elles.", "note"))
        ess = [c[6:] for c in t.columns if c.startswith("ecart_")]
        lignes = []
        for n in ess:
            e = t[f"ecart_{n}"]
            tete3 = e.reindex(e.abs().sort_values(ascending=False).index).head(4)
            pr = t[f"perte_{n}"].sort_values(ascending=False).head(3)
            pr = pr[pr >= 0.005]
            lignes.append([nettoyer_nom(n), ", ".join(f"{d} ({v:+.1f})".replace(".", ",") for d, v in tete3.items()),
                           ", ".join(f"{d} ({fr(v, 2)})" for d, v in pr.items()) or "aucune à elle seule"])
        H.append(tableau(["Essence", "Dimensions les plus distinctives (écart en écarts-types)",
                          "Perte de rappel au mélange"], lignes, [1.5, 2.6, 1.9], gauche=(0, 1, 2)))

    # 5. Carte ----------------------------------------------------------------------
    H.append(PageBreak())
    H.append(P("5. Carte des essences", "h1"))
    if prod:
        H.append(figure_carte(lisse, etendue, zone, classes, surf_lisse, tmp, "carte_lissee", "Essence (carte lissée)"))
        H.append(P(f"Carte lissée, en Lambert-93. Le lissage a changé l'essence de "
                   f"{pct(prod['part_pixels_modifies_par_lissage'], 1)} des pixels classés. Les zones blanches sont hors "
                   "du masque forêt ou hors de la zone.", "note"))
        H.append(figure_brute_confiance(carte, conf, etendue, zone, classes, tmp))
        tot = sum(surf_brut.values())
        lignes = []
        for k in sorted(classes, key=lambda k: -surf_brut[k]):
            if surf_brut[k] <= 0 and surf_lisse[k] <= 0:
                continue
            c = conf[carte == k]
            lignes.append([classes[k], fr(surf_brut[k], 1), pct(surf_brut[k] / tot, 1), fr(surf_lisse[k], 1),
                           fr(float(c.mean()), 0) if len(c) else "-", pct(float((c < SEUIL_CONF).mean()), 0) if len(c) else "-"])
        c = conf[carte != 255]
        lignes.append(["Total", fr(tot, 1), "100\u00a0%", fr(sum(surf_lisse.values()), 1), fr(float(c.mean()), 0),
                       pct(float((c < SEUIL_CONF).mean()), 0)])
        H.append(KeepTogether([P("Surfaces et confiance par essence", "h2"),
                               tableau(["Essence", "Surface (ha)", "Part", "Surface lissée (ha)", "Confiance moyenne",
                                        f"Pixels peu sûrs (confiance < {SEUIL_CONF})"], lignes,
                                       [2.2, 1, 0.8, 1.2, 1.1, 1.5], total=True)]))

        # 6. Parcelles ---------------------------------------------------------------
        fp = livr / prod["fichiers"]["parcelles"]
        if fp.exists():
            parc = gpd.read_file(fp)
            dom = "essence_dominante_aef" if "essence_dominante_aef" in parc.columns else "essence_dominante"
            ident = next((c for c in parc.columns if c.lower() in ("id", "identifiant", "nom", "name", "numero", "num",
                                                                    "code", "parcelle", "idu", "ug", "ugf", "label")), None)
            parc["_id"] = parc[ident].astype(str) if ident else [str(i + 1) for i in range(len(parc))]
            tri = parc.sort_values("surface_classee_ha", ascending=False)
            H.append(P("6. Synthèse par parcelle", "h1"))
            n_for = int((parc['surface_classee_ha'] > 0).sum())
            H.append(P(f"{len(parc)} parcelle{'s' if len(parc) > 1 else ''}, dont {n_for} avec de la forêt classée. "
                       "Les surfaces sont calculées sur la carte non lissée."
                       + (f" Le tableau montre les {min(30, len(parc))} plus étendues ; le fichier "
                          f"{escape(fp.name)} les contient toutes, avec la surface par essence." if len(parc) > 30 else
                          f" Le fichier {escape(fp.name)} ajoute la surface par essence.")))
            H.append(tableau(["Parcelle", "Surface (ha)", "Classée (ha)", "Essence dominante", "Part", "Feuillus", "Confiance"],
                             [[r["_id"], fr(r["surface_parcelle_ha"], 2), fr(r["surface_classee_ha"], 2),
                               r[dom] if isinstance(r[dom], str) else "-",
                               "-" if pd.isna(r["part_dominante_pct"]) else fr(r["part_dominante_pct"], 0) + "\u00a0%",
                               "-" if pd.isna(r["part_feuillus_pct"]) else fr(r["part_feuillus_pct"], 0) + "\u00a0%",
                               "-" if pd.isna(r["confiance_moyenne"]) else fr(r["confiance_moyenne"], 0)]
                              for _, r in tri.head(30).iterrows()], [1.6, 1, 1, 2, 0.7, 0.8, 0.9], gauche=(0, 3)))
    else:
        H.append(P("Les produits cartographiques sont absents : lancez l'étape « produits ».", "note"))

    # 7. Contrôles -----------------------------------------------------------------
    H.append(P("7. Contrôles sur la zone", "h1"))
    if purs is not None:
        c = purs[purs["connu"]]
        if len(c):
            lignes = [[r["type"], fr(r["surface"], 1), fr(r["juste"], 1), pct(r["juste"] / r["surface"] if r["surface"] else np.nan)]
                      for _, r in c.sort_values("surface", ascending=False).iterrows()]
            lignes.append(["Ensemble", fr(c["surface"].sum(), 1), fr(c["juste"].sum(), 1), pct(c["juste"].sum() / c["surface"].sum())])
            H.append(KeepTogether([P("Accord avec les peuplements purs de la BD Forêt", "h2"),
                                   tableau(["Poste BD Forêt", "Surface classée (ha)", "Dans la bonne essence (ha)", "Accord"],
                                           lignes, [3, 1.2, 1.4, 0.8], total=True)]))
        inc = purs[~purs["connu"]]
        if len(inc):
            H.append(P("Postes purs présents sur la zone mais absents du modèle : "
                       + escape(", ".join(f"{r['essence']} ({fr(r['surface'], 1)} ha)" for _, r in inc.iterrows())) + ".", "note"))
        if bdf_mode:
            H.append(P("La zone n'a pas servi à l'apprentissage. Ce contrôle reste fait contre la BD Forêt, "
                       "référence ancienne (2007 à 2018) où « pur » tolère un quart d'autres essences.", "note"))
    if x_bdf is not None:
        t = reduire_colonnes(x_bdf)
        H.append(P("Surface par poste BD Forêt et par essence prédite (ha)", "h2"))
        H.append(tableau(["Poste BD Forêt"] + list(t.columns), [[i] + [fr(v, 1) for v in r] for i, r in zip(t.index, t.to_numpy())],
                         [3.0] + [1] * t.shape[1], total=True, serre=True))
    else:
        manque.append("le croisement avec la BD Forêt (verifier_carte.py)")
    if x_oso is not None:
        t = reduire_colonnes(x_oso)
        H.append(KeepTogether([P("Surface par classe OSO et par essence prédite (ha)", "h2"),
                               tableau(["Classe OSO"] + list(t.columns),
                                       [[i] + [fr(v, 1) for v in r] for i, r in zip(t.index, t.to_numpy())],
                                       [2.4] + [1] * t.shape[1], total=True, serre=True)]))
    if a_oso is not None:
        tot = a_oso["surface_ha"].sum()
        s = a_oso["surface_ha"]
        foret = s.drop(labels=[i for i in s.index if "hors forêt" in i]).sum()
        ok = s[[i for i in s.index if i in ("OSO feuillus, carte feuillus", "OSO conifères, carte résineux")]].sum()
        H.append(KeepTogether([
            P("Accord feuillus / résineux avec OSO", "h2"),
            tableau(["Cas", "Surface (ha)", "Part"], [[i, fr(v, 1), pct(v / tot if tot else np.nan)]
                                                       for i, v in s.items()], [3, 1, 0.8]),
            P((f"Sur les pixels que OSO classe en forêt, la carte s'accorde avec OSO à {pct(ok / foret)}. " if foret else "")
              + "OSO ne distingue que feuillus et conifères : ce contrôle ne dit rien de l'essence.", "note")]))

    # 8. Limites --------------------------------------------------------------------
    H.append(P("8. Limites", "h1"))
    limites = [
        "<b>Peuplements mélangés.</b> Le modèle n'a appris que des peuplements purs. Dans un mélange, il donne une "
        "seule essence par pixel, à lire comme l'essence dominante probable.",
        "<b>Essences absentes ou rares.</b> Une essence sans étiquettes ne peut pas être prédite ; une essence peu "
        "représentée est souvent rangée dans une essence voisine.",
        "<b>Confiance.</b> Elle mesure l'accord entre les arbres du modèle, pas la probabilité d'avoir raison sur le terrain.",
        "<b>Embeddings annuels.</b> Chaque vecteur résume une année entière ; la carte ne date aucun événement."]
    if bdf_mode:
        limites.insert(0, "<b>Référence unique.</b> Étiquettes, validation et contrôle viennent tous de la BD Forêt V2 "
                          "(photo-interprétation de 2007 à 2018). Des placettes de terrain restent nécessaires pour juger la carte.")
    else:
        limites.insert(0, "<b>Effet de région.</b> PureForest couvre surtout le sud de la France. Les embeddings décrivent "
                          "aussi le climat et la station : un bon score de validation ne garantit pas une bonne carte ailleurs.")
    H += puces(limites)
    if manque:
        H.append(P("Éléments absents de ce rapport : " + escape(" ; ".join(manque)) + ".", "note"))

    # 9. Fichiers -------------------------------------------------------------------
    H.append(P("9. Fichiers produits", "h1"))
    if prod:
        f = prod["fichiers"]
        H.append(tableau(["Fichier", "Contenu"], [
            [f["essences"], "Essence par pixel, Lambert-93, 10 m (255 = non classé)"],
            [f["confiance"], "Confiance du modèle de 0 à 100 (0 = non classé)"],
            [f["essences_lissee"], "Carte lissée : filtre majoritaire et surface minimale"],
            [f["polygones"], f"{fr(prod['nombre_polygones'], 0)} polygones de la carte lissée, avec essence, surface et confiance"],
            [f["parcelles"], "Parcelles avec essence dominante, part de feuillus, confiance et surface par essence"],
            ["*.qml", "Styles QGIS, chargés automatiquement avec la couche du même nom"]], [1.6, 2.6], gauche=(0, 1)))
        H.append(P(f"Dossier : {escape(str(livr))}", "note"))
    H.append(P(escape(ATTRIBUTION) + " Licence CC-BY 4.0. BD Forêt V2 et PureForest : IGN, Licence Ouverte 2.0. "
               "OSO : CESBIO, Theia.", "note"))

    doc = SimpleDocTemplate(str(args.sortie), pagesize=A4, leftMargin=1.8 * cm, rightMargin=1.8 * cm,
                            topMargin=1.7 * cm, bottomMargin=1.8 * cm,
                            title=f"Carte des essences - {nom_zone} - {args.annee}", author="essences_alphaearth")
    doc.titre_court = f"Carte des essences · {nom_zone} · {args.annee}"
    doc.build(H, onFirstPage=pied, onLaterPages=pied)
    print(f"Écrit : {args.sortie}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--modele", required=True, help="dossier du modèle (rapport.txt, confusion_*.csv...)")
    p.add_argument("--cartes", required=True, help="dossier des cartes et des tableaux de verifier_carte.py")
    p.add_argument("--livrables", required=True, help="dossier de l'étape produits")
    p.add_argument("--embeddings", default=None, help="tableau d'embeddings (.parquet)")
    p.add_argument("--etiquettes", default=None, help="points d'étiquettes BD Forêt (.gpkg), pour la carte des points")
    p.add_argument("--zone", required=True)
    p.add_argument("--annee", type=int, required=True)
    p.add_argument("--annee-etiquettes", default=None, help="année des embeddings d'apprentissage si différente")
    p.add_argument("--source", choices=["bdforet", "pureforest"], default="bdforet")
    p.add_argument("--rayon", default="30")
    p.add_argument("--bloc", default="5")
    p.add_argument("--exclusion", default="500")
    p.add_argument("--masque", default="oui")
    p.add_argument("--codes-exclus", default="LA4,LA6")
    p.add_argument("--sortie", required=True, help="fichier PDF à écrire")
    construire(p.parse_args())


if __name__ == "__main__":
    main()
