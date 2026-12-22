#!/usr/bin/env bash
# =============================================================================
# essences_alphaearth.sh
# Carte des essences forestières à 10 m à partir des embeddings AlphaEarth (Google).
#
# Deux sources d'étiquettes, choisies par SOURCE :
#   SOURCE=pureforest  (défaut) placettes PureForest de l'IGN, toute la France.
#   SOURCE=bdforet     polygones mono-essence de la BD Forêt V2 dans un rayon
#                      autour de la zone, filtrés par OSO, validés par blocs spatiaux.
#
# Usage :
#   ./essences_alphaearth.sh              # tout enchaîner (à faire au premier lancement)
#   ./essences_alphaearth.sh predire      # une seule étape, une fois la chaîne passée
#   Étapes : installer telecharger controler etiquettes extraire entrainer bdforet predire
#            produits rapport fiches tout
#   Coupes rases et feux (indépendant de la carte des essences) : zone perturbations
#
# Exemples :
#   ZONE=ma_foret.gpkg ANNEE_CARTE=2024 ./essences_alphaearth.sh
#   SOURCE=bdforet ZONE=ma_foret.gpkg ANNEE_CARTE=2024 ./essences_alphaearth.sh
#   Regrouper des classes sans rien relire (étapes entrainer puis predire) :
#   SOURCE=bdforet ZONE=ma_foret.gpkg ANNEE_CARTE=2024 \
#     FUSIONS="Pin sylvestre+Pin laricio ou pin noir=Pins" CLASSES_EXCLUES="Autre feuillu" \
#     ./essences_alphaearth.sh entrainer
#   Fiches par UGF (carte non lissée, orthophoto et infrarouge couleur de l'IGN, dates) :
#   SOURCE=bdforet ZONE=.../data/parcels.gpkg ANNEE_CARTE=2024 ./essences_alphaearth.sh fiches
#   Coupes rases et feux, d'une année AlphaEarth à la suivante, avec les contours de feux EFFIS :
#   CENTRE="4.957,47.268" RAYON_ZONE_KM=3 NOM_ZONE=couchey ./essences_alphaearth.sh zone
#   ZONE=couchey.gpkg ANNEES_PERTURBATIONS=2024,2025,2026 ./essences_alphaearth.sh perturbations
#
# Les fichiers essences_alphaearth.py, verifier_carte.py, rapport_pdf.py, rapport_ugf.py et
# perturbations_alphaearth.py doivent être dans le même dossier que ce lanceur.
# Chaque réglage ci-dessous se surcharge par l'environnement.
#
# Prérequis : Linux, python3 (3.10 ou plus) avec le module venv, curl.
#   Debian/Ubuntu : sudo apt install python3-venv curl
# Aucun compte Google ni AWS n'est nécessaire avec les réglages par défaut.
# =============================================================================
set -euo pipefail

# ----------------------------- Réglages --------------------------------------
TRAVAIL="${TRAVAIL:-$PWD/essences_aef}"      # dossier de travail (données, modèle, cartes)
SOURCE="${SOURCE:-pureforest}"               # pureforest ou bdforet
ZONE="${ZONE:-}"                             # fichier vecteur de la zone à cartographier (vide = pas de carte)
ANNEE="${ANNEE:-2022}"                       # PureForest : année AlphaEarth des placettes sans année connue
ANNEE_CARTE="${ANNEE_CARTE:-$ANNEE}"         # année AlphaEarth de la carte (et de l'apprentissage en SOURCE=bdforet)
JOBS="${JOBS:-4}"                            # tuiles lues en parallèle
MODELE="${MODELE:-rf}"                       # rf (forêt aléatoire) ou mlp (petit réseau)
ARBRES="${ARBRES:-500}"
FUSIONS="${FUSIONS:-}"                       # classes réunies à l'entraînement : "Classe A+Classe B=Nouveau nom;..."
CLASSES_EXCLUES="${CLASSES_EXCLUES:-}"       # classes retirées à l'entraînement, séparées par des virgules
MASQUE_FORET="${MASQUE_FORET:-oui}"          # oui = la carte est limitée à la forêt de la BD Forêt V2
CODES_EXCLUS="${CODES_EXCLUS:-LA4,LA6}"      # postes BD Forêt retirés du masque (LA4 lande, LA6 formation
                                             # herbacée ; ajouter FP peupleraie, FF0 et FO0 coupes rases)
FENETRE_LISSAGE="${FENETRE_LISSAGE:-3}"      # carte lissée : côté du filtre majoritaire, en pixels (1 = aucun)
SURFACE_MIN_HA="${SURFACE_MIN_HA:-0.5}"      # carte lissée : taches plus petites fusionnées (0 = aucune)

# Fiches par UGF (étape fiches)
UGF="${UGF:-}"                               # couche des UGF ; vide = tenements.gpkg à côté de ZONE, sinon ZONE
COLONNE_UGF="${COLONNE_UGF:-}"               # colonne qui réunit les entités en UGF ; vide = ug_id, ugf_id, ugf...
COUCHE_ORTHO="${COUCHE_ORTHO:-ORTHOIMAGERY.ORTHOPHOTOS}"       # orthophoto IGN en couleurs naturelles
COUCHE_IRC="${COUCHE_IRC:-ORTHOIMAGERY.ORTHOPHOTOS.IRC}"       # orthophoto IGN en infrarouge couleur
FICHES_SEPAREES="${FICHES_SEPAREES:-non}"    # oui = écrire aussi un PDF par UGF
RAFRAICHIR_IGN="${RAFRAICHIR_IGN:-non}"      # oui = redemander photos et dates à l'IGN (sinon cache)

# Coupes rases et feux (étapes zone et perturbations)
CENTRE="${CENTRE:-}"                         # étape zone : "longitude,latitude" du centre, en degrés décimaux
RAYON_ZONE_KM="${RAYON_ZONE_KM:-3}"          # étape zone : demi-côté du carré
NOM_ZONE="${NOM_ZONE:-zone}"                 # étape zone : nom du fichier écrit (<nom>.gpkg, dossier courant)
ANNEES_PERTURBATIONS="${ANNEES_PERTURBATIONS:-$((ANNEE_CARTE - 1)),$ANNEE_CARTE}"   # années comparées deux à deux
SEUIL_PERTURBATION="${SEUIL_PERTURBATION:-z}"   # z = écart à la forêt stable ; feu = réglé sur le feu de
                                             # référence ; ou une distance cosinus, par exemple 0.05
SEUIL_Z="${SEUIL_Z:-5}"                      # nombre d'écarts robustes au-dessus de la médiane (seuil z)
SURFACE_MIN_PERTURBATION_HA="${SURFACE_MIN_PERTURBATION_HA:-0.5}"
FEUX="${FEUX:-}"                             # vos propres contours de feux (colonne annee ou date), en plus d'EFFIS
COUPES="${COUPES:-}"                         # coupes rases connues, pour nommer les taches qui les recouvrent
MAX_FICHES="${MAX_FICHES:-30}"               # fiches du rapport : feux d'abord, puis les plus grandes taches
EFFIS_URL="${EFFIS_URL:-https://maps.effis.emergency.copernicus.eu/effis}"
BDIFF="${BDIFF:-oui}"                        # oui = relever aussi les incendies déclarés dans la BDIFF (à la commune)
BDIFF_CSV="${BDIFF_CSV:-}"                   # export CSV fait à la main sur le portail BDIFF, au lieu du téléchargement
BDIFF_URL="${BDIFF_URL:-https://bdiff.agriculture.gouv.fr}"

# Réglages propres à SOURCE=pureforest
COLONNE_ANNEE="${COLONNE_ANNEE:-}"           # colonne d'année des placettes (vide = détection automatique)
MAX_PAR_CLASSE="${MAX_PAR_CLASSE:-500}"      # plafond par essence et par lot ; 0 = les 135 569 placettes
MARGE="${MARGE:-10}"                         # retrait en mètres dans la placette (pixels de bord exclus)

# Réglages propres à SOURCE=bdforet
RAYON_KM="${RAYON_KM:-30}"                   # rayon (km, nombre entier) autour de la zone où prendre les étiquettes
BLOC_KM="${BLOC_KM:-5}"                      # côté des blocs spatiaux de validation
EXCLUSION_M="${EXCLUSION_M:-500}"            # polygones écartés à moins de cette distance de la zone (-1 = aucun)
OSO="${OSO:-}"                               # carte OSO ; vide = cache nemeton s'il existe, sinon pas de filtre
POINTS_PAR_HA="${POINTS_PAR_HA:-1}"          # densité de points tirés dans chaque polygone
MAX_PAR_POLYGONE="${MAX_PAR_POLYGONE:-15}"
MAX_POINTS_PAR_CLASSE="${MAX_POINTS_PAR_CLASSE:-4000}"
MIN_POLYGONES="${MIN_POLYGONES:-20}"         # en dessous, une essence est abandonnée
CODES_ETIQUETTES_EXCLUS="${CODES_ETIQUETTES_EXCLUS:-}"   # postes à ne pas prendre comme classes, ex. FF1-49-49,FP

# Sources. Le miroir Source Cooperative (AWS Open Data) se lit sans compte.
AEF_BASE="${AEF_BASE:-/vsis3/us-west-2.opendata.source.coop/tge-labs/aef/v1/annual}"
AEF_HTTP="${AEF_HTTP:-https://data.source.coop/tge-labs/aef/v1/annual https://s3.us-west-2.amazonaws.com/us-west-2.opendata.source.coop/tge-labs/aef/v1/annual}"
PF_HTTP="${PF_HTTP:-https://huggingface.co/datasets/IGNF/PureForest/resolve/main/metadata}"
WFS_URL="${WFS_URL:-https://data.geopf.fr/wfs/ows}"     # Géoplateforme IGN, sans clé
WMS_URL="${WMS_URL:-https://data.geopf.fr/wms-r/wms}"   # orthophotos des fiches par UGF
GRAPHE_ORTHO="${GRAPHE_ORTHO:-ORTHOIMAGERY.ORTHOPHOTOS.GRAPHE-MOSAIQUAGE:graphe_bdortho}"   # dates de prise de vue
# -----------------------------------------------------------------------------

dire() { printf '\n\033[1m== %s\033[0m\n' "$*"; }
echec() { printf 'ERREUR : %s\n' "$*" >&2; exit 1; }

case "$SOURCE" in pureforest|bdforet) ;; *) echec "SOURCE doit valoir pureforest ou bdforet (reçu : $SOURCE)." ;; esac
case "$RAYON_KM" in ''|*[!0-9]*) echec "RAYON_KM doit être un nombre entier de kilomètres (reçu : $RAYON_KM)." ;; esac

ICI="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT="$ICI/essences_alphaearth.py"
VENV="$TRAVAIL/venv"
PY="$VENV/bin/python"
DONNEES="$TRAVAIL/donnees"
INDEX="$DONNEES/aef_index.parquet"
MANIFESTE="$DONNEES/manifest.txt"
PLACETTES="$DONNEES/PureForest-patches.gpkg"
CSV="$DONNEES/PureForest-patches.csv"
# Un fichier de masque par zone, nommé d'après elle.
if [ -n "$ZONE" ]; then
  _nom="$(basename "$ZONE")"; _nom="${_nom%.*}"
  BDFORET="$DONNEES/bdforet_${_nom}.gpkg"
else
  _nom=""; BDFORET=""
fi
# Chaque source garde ses propres étiquettes, son modèle et ses cartes.
if [ "$SOURCE" = "bdforet" ]; then
  [ -n "$ZONE" ] || echec "SOURCE=bdforet demande ZONE=/chemin/vers/zone.gpkg : les étiquettes sont prises autour d'elle."
  REGION="$DONNEES/region_bdforet_${_nom}_${RAYON_KM}km.gpkg"
  ETIQUETTES="$DONNEES/etiquettes_bdforet_${_nom}_${RAYON_KM}km.gpkg"
  EMB="$TRAVAIL/embeddings_bdforet_${_nom}_${RAYON_KM}km_${ANNEE_CARTE}.parquet"
  DOSSIER_MODELE="$TRAVAIL/modele_bdforet_${_nom}_${RAYON_KM}km_${ANNEE_CARTE}"
  DOSSIER_CARTE="$TRAVAIL/carte_bdforet"
else
  EMB="$TRAVAIL/embeddings_placettes.parquet"
  DOSSIER_MODELE="$TRAVAIL/modele"
  DOSSIER_CARTE="$TRAVAIL/carte"
fi

# Livrables : produits cartographiques en Lambert-93 et rapport PDF, par source, zone et année.
DOSSIER_LIVRABLES="$TRAVAIL/livrables_${SOURCE}_${_nom:-sans_zone}_${ANNEE_CARTE}"
RAPPORT_PDF="$DOSSIER_LIVRABLES/rapport_essences_${_nom:-sans_zone}_${ANNEE_CARTE}.pdf"
FICHES_PDF="$DOSSIER_LIVRABLES/fiches_ugf_${_nom:-sans_zone}_${ANNEE_CARTE}.pdf"
DOSSIER_PERTURBATIONS="$TRAVAIL/perturbations_${_nom:-sans_zone}"
PERTURBATIONS_PDF="$DOSSIER_PERTURBATIONS/perturbations_${_nom:-sans_zone}.pdf"

[ -f "$SCRIPT" ] || echec "essences_alphaearth.py introuvable à côté de ce script."
export AWS_NO_SIGN_REQUEST=YES AWS_REGION="${AWS_REGION:-us-west-2}" AWS_VIRTUAL_HOSTING=FALSE

installer() {
  dire "Installation de l'environnement Python dans $VENV"
  command -v python3 >/dev/null || echec "python3 absent."
  command -v curl >/dev/null || echec "curl absent."
  mkdir -p "$TRAVAIL" "$DONNEES"
  if [ ! -x "$PY" ]; then
    python3 -m venv "$VENV" || echec "python3 -m venv a échoué (paquet python3-venv manquant ?)."
  fi
  "$PY" -m pip install --quiet --upgrade pip
  "$PY" -m pip install --quiet numpy pandas pyarrow geopandas shapely pyproj rasterio scikit-learn joblib \
        matplotlib reportlab
  "$PY" -c "import rasterio, geopandas, sklearn, pyarrow; print('rasterio', rasterio.__version__, '| GDAL', rasterio.__gdal_version__, '| geopandas', geopandas.__version__, '| scikit-learn', sklearn.__version__)"
}

# Chaque étape vérifie ce dont elle dépend : l'environnement Python et les
# métadonnées sont préparés d'office, les étapes longues sont seulement signalées.
exiger_python() {
  if [ ! -x "$PY" ]; then
    echo "Environnement Python absent : installation."
    installer
  fi
}

exiger_donnees() {
  exiger_python
  local manque=non
  [ -s "$INDEX" ] || manque=oui
  if [ "$SOURCE" = "pureforest" ]; then
    if [ ! -s "$PLACETTES" ] || [ ! -s "$CSV" ]; then manque=oui; fi
  fi
  if [ "$manque" = "oui" ]; then
    echo "Métadonnées absentes : téléchargement."
    telecharger
  fi
}

# recuperer <fichier local> <url> [<url de secours> ...]
recuperer() {
  local cible="$1"; shift
  if [ -s "$cible" ]; then echo "déjà présent : $cible"; return 0; fi
  local url
  for url in "$@"; do
    echo "téléchargement : $url"
    if curl -fL --retry 3 --retry-delay 5 -o "$cible.part" "$url"; then
      mv "$cible.part" "$cible"; return 0
    fi
    rm -f "$cible.part"
  done
  return 1
}

telecharger() {
  exiger_python
  dire "Téléchargement des métadonnées"
  mkdir -p "$DONNEES"
  if [ "$SOURCE" = "pureforest" ]; then
    # Environ 50 Mo : les emprises et la table, pas les 144 Go de PureForest.
    recuperer "$PLACETTES" "$PF_HTTP/PureForest-patches.gpkg" || echec "emprises PureForest introuvables."
    recuperer "$CSV" "$PF_HTTP/PureForest-patches.csv" || echec "table PureForest introuvable."
  fi
  telecharger_index
}

# Index des tuiles AlphaEarth (et manifeste si l'index ne donne pas le chemin des fichiers).
telecharger_index() {
  mkdir -p "$DONNEES"
  local urls=() u
  for u in $AEF_HTTP; do urls+=("$u/aef_index.parquet"); done
  recuperer "$INDEX" "${urls[@]}" || echec "index AlphaEarth introuvable (réglez AEF_HTTP)."
  # Le manifeste (liste de tous les fichiers) ne sert que si l'index ne donne pas leur chemin.
  if [ "$("$PY" "$SCRIPT" besoin-manifeste --index "$INDEX" 2>/dev/null)" = "oui" ]; then
    echo "L'index ne donne pas le chemin des fichiers : téléchargement du manifeste."
    urls=(); for u in $AEF_HTTP; do urls+=("$u/manifest.txt"); done
    recuperer "$MANIFESTE" "${urls[@]}" || echec "manifeste AlphaEarth introuvable."
  fi
}

options_index() {
  OPT_INDEX=(--index "$INDEX" --base "$AEF_BASE")
  if [ -s "$MANIFESTE" ]; then OPT_INDEX+=(--manifeste "$MANIFESTE"); fi
  OPT_ANNEE=(--annee "$ANNEE")
  if [ -n "$COLONNE_ANNEE" ]; then OPT_ANNEE+=(--colonne-annee "$COLONNE_ANNEE"); fi
}

controler() {
  if [ "$SOURCE" = "bdforet" ]; then
    echo "Le contrôle porte sur PureForest : étape sans objet en SOURCE=bdforet."
    return 0
  fi
  exiger_donnees
  dire "Contrôle des fichiers et ouverture d'une tuile AlphaEarth"
  options_index
  "$PY" "$SCRIPT" controler "${OPT_INDEX[@]}" --placettes "$PLACETTES" --csv "$CSV" \
        "${OPT_ANNEE[@]}" --cache "$TRAVAIL/cache_aef"
}

# Étiquettes régionales : BD Forêt dans un rayon autour de la zone, puis tirage des points.
etiquettes() {
  if [ "$SOURCE" != "bdforet" ]; then
    echo "Étape réservée à SOURCE=bdforet."
    return 0
  fi
  [ -f "$ZONE" ] || echec "zone introuvable : $ZONE"
  exiger_python
  mkdir -p "$DONNEES"
  if [ -s "$REGION" ]; then
    echo "déjà présent : $REGION"
  else
    dire "Téléchargement de la BD Forêt V2 dans un rayon de $RAYON_KM km autour de $ZONE"
    "$PY" "$SCRIPT" bdforet --zone "$ZONE" --tampon "$((RAYON_KM * 1000))" --url "$WFS_URL" --sortie "$REGION"
  fi
  if [ -s "$ETIQUETTES" ]; then
    echo "déjà présent : $ETIQUETTES (supprimez-le pour refaire le tirage)"
    return 0
  fi
  dire "Tirage des étiquettes dans les polygones mono-essence"
  local opt_oso=()
  if [ -n "$OSO" ]; then opt_oso=(--oso "$OSO"); fi
  "$PY" "$SCRIPT" etiquettes --bdforet "$REGION" --zone "$ZONE" --exclusion "$EXCLUSION_M" \
        --bloc "$BLOC_KM" --points-par-ha "$POINTS_PAR_HA" --max-par-polygone "$MAX_PAR_POLYGONE" \
        --max-par-classe "$MAX_POINTS_PAR_CLASSE" --min-polygones "$MIN_POLYGONES" \
        --codes-exclus "$CODES_ETIQUETTES_EXCLUS" --sortie "$ETIQUETTES" ${opt_oso[@]+"${opt_oso[@]}"}
}

extraire() {
  exiger_donnees
  options_index
  if [ "$SOURCE" = "bdforet" ]; then
    [ -s "$ETIQUETTES" ] || etiquettes
    dire "Extraction des embeddings $ANNEE_CARTE sur les étiquettes BD Forêt"
    "$PY" "$SCRIPT" extraire "${OPT_INDEX[@]}" --placettes "$ETIQUETTES" --points \
          --annee "$ANNEE_CARTE" --jobs "$JOBS" --cache "$TRAVAIL/cache_aef" --sortie "$EMB"
  else
    dire "Extraction des embeddings sur les placettes (plafond par classe : $MAX_PAR_CLASSE)"
    "$PY" "$SCRIPT" extraire "${OPT_INDEX[@]}" --placettes "$PLACETTES" --csv "$CSV" \
          "${OPT_ANNEE[@]}" --marge "$MARGE" --max-par-classe "$MAX_PAR_CLASSE" --jobs "$JOBS" \
          --cache "$TRAVAIL/cache_aef" --sortie "$EMB"
  fi
}

entrainer() {
  exiger_python
  [ -s "$EMB" ] || echec "tableau d'embeddings absent ($EMB) : lancez d'abord l'étape extraire, ou le script sans étape."
  dire "Entraînement et validation ($MODELE, étiquettes $SOURCE)"
  "$PY" "$SCRIPT" entrainer --embeddings "$EMB" --modele "$MODELE" --arbres "$ARBRES" \
        --fusions "$FUSIONS" --exclure-classes "$CLASSES_EXCLUES" --sortie "$DOSSIER_MODELE"
}

bdforet() {
  if [ -z "$ZONE" ]; then
    echo "Pas de masque forêt : indiquez ZONE=/chemin/vers/zone.gpkg."
    return 0
  fi
  [ -f "$ZONE" ] || echec "zone introuvable : $ZONE"
  if [ -s "$BDFORET" ]; then echo "déjà présent : $BDFORET"; return 0; fi
  exiger_python
  dire "Téléchargement de la BD Forêt V2 sur $ZONE"
  mkdir -p "$DONNEES"
  "$PY" "$SCRIPT" bdforet --zone "$ZONE" --url "$WFS_URL" --sortie "$BDFORET"
}

predire() {
  if [ -z "$ZONE" ]; then
    echo "Pas de carte : indiquez ZONE=/chemin/vers/zone.gpkg pour en produire une."
    return 0
  fi
  [ -f "$ZONE" ] || echec "zone introuvable : $ZONE"
  [ -s "$DOSSIER_MODELE/modele_essences.joblib" ] || echec "modèle absent ($DOSSIER_MODELE) : la carte demande un modèle entraîné. Lancez la chaîne complète, sans nom d'étape :
  SOURCE=$SOURCE ZONE=$ZONE ANNEE_CARTE=$ANNEE_CARTE ./essences_alphaearth.sh"
  exiger_donnees
  options_index
  local opt_masque=()
  if [ "$MASQUE_FORET" = "oui" ]; then
    bdforet
    opt_masque=(--masque "$BDFORET" --codes-exclus "$CODES_EXCLUS")
  fi
  dire "Carte des essences $ANNEE_CARTE sur $ZONE (étiquettes $SOURCE, masque forêt : $MASQUE_FORET)"
  "$PY" "$SCRIPT" predire "${OPT_INDEX[@]}" --modele "$DOSSIER_MODELE/modele_essences.joblib" \
        --zone "$ZONE" --annee "$ANNEE_CARTE" --sortie "$DOSSIER_CARTE" ${opt_masque[@]+"${opt_masque[@]}"}
}

# Produits cartographiques : Lambert-93, carte lissée, polygones, synthèse par parcelle, styles QGIS.
produits() {
  if [ -z "$ZONE" ]; then
    echo "Pas de produits cartographiques : indiquez ZONE=/chemin/vers/zone.gpkg."
    return 0
  fi
  [ -f "$ZONE" ] || echec "zone introuvable : $ZONE"
  ls "$DOSSIER_CARTE"/essences_"$ANNEE_CARTE"_*.tif >/dev/null 2>&1 || echec "aucune carte $ANNEE_CARTE dans $DOSSIER_CARTE : lancez d'abord l'étape predire."
  exiger_python
  dire "Produits cartographiques (Lambert-93, carte lissée, polygones, parcelles)"
  "$PY" "$SCRIPT" produits --cartes "$DOSSIER_CARTE" --zone "$ZONE" --annee "$ANNEE_CARTE" \
        --fenetre "$FENETRE_LISSAGE" --surface-min "$SURFACE_MIN_HA" --sortie "$DOSSIER_LIVRABLES"
}

exiger_rapport() {
  exiger_python
  if ! "$PY" -c "import matplotlib, reportlab" 2>/dev/null; then
    echo "Bibliothèques du rapport absentes : installation de matplotlib et reportlab."
    "$PY" -m pip install --quiet matplotlib reportlab
  fi
}

# Rapport PDF : contrôles de la carte (BD Forêt, OSO, confiance) puis mise en page.
rapport() {
  if [ -z "$ZONE" ]; then
    echo "Pas de rapport : indiquez ZONE=/chemin/vers/zone.gpkg."
    return 0
  fi
  [ -f "$ICI/rapport_pdf.py" ] || echec "rapport_pdf.py introuvable à côté de ce script."
  [ -s "$DOSSIER_MODELE/rapport.txt" ] || echec "modèle absent ($DOSSIER_MODELE) : lancez d'abord la chaîne complète."
  [ -s "$DOSSIER_LIVRABLES/produits.json" ] || produits
  exiger_rapport
  dire "Rapport PDF"
  local opt_oso=() opt_etiq=()
  if [ -n "$OSO" ]; then opt_oso=(--oso "$OSO"); fi
  if [ -f "$ICI/verifier_carte.py" ]; then
    "$PY" "$ICI/verifier_carte.py" "$TRAVAIL" --cartes "$(basename "$DOSSIER_CARTE")" ${opt_oso[@]+"${opt_oso[@]}"} \
          > "$DOSSIER_LIVRABLES/controle_carte.txt" 2>&1 \
      || echo "Le contrôle de la carte a échoué : voir $DOSSIER_LIVRABLES/controle_carte.txt"
  else
    echo "verifier_carte.py absent : le rapport n'aura pas les contrôles BD Forêt et OSO."
  fi
  if [ "$SOURCE" = "bdforet" ]; then opt_etiq=(--etiquettes "$ETIQUETTES" --rayon "$RAYON_KM" --bloc "$BLOC_KM" --exclusion "$EXCLUSION_M"); fi
  "$PY" "$ICI/rapport_pdf.py" --modele "$DOSSIER_MODELE" --cartes "$DOSSIER_CARTE" --livrables "$DOSSIER_LIVRABLES" \
        --embeddings "$EMB" --zone "$ZONE" --annee "$ANNEE_CARTE" --annee-etiquettes "$ANNEE" --source "$SOURCE" \
        --masque "$MASQUE_FORET" --codes-exclus "$CODES_EXCLUS" --sortie "$RAPPORT_PDF" ${opt_etiq[@]+"${opt_etiq[@]}"}
}

# Fiches par UGF : carte non lissée, orthophoto et infrarouge couleur de l'IGN, dates.
fiches() {
  if [ -z "$ZONE" ]; then
    echo "Pas de fiches : indiquez ZONE=/chemin/vers/zone.gpkg."
    return 0
  fi
  [ -f "$ZONE" ] || echec "zone introuvable : $ZONE"
  [ -f "$ICI/rapport_ugf.py" ] || echec "rapport_ugf.py introuvable à côté de ce script."
  [ -f "$ICI/rapport_pdf.py" ] || echec "rapport_pdf.py introuvable à côté de ce script (rapport_ugf.py s'en sert)."
  # Les produits d'une version précédente ne portent pas la date de prédiction : ils sont refaits.
  if ! grep -q '"date_prediction"' "$DOSSIER_LIVRABLES/produits.json" 2>/dev/null; then produits; fi
  exiger_rapport
  dire "Fiches par UGF (carte non lissée, orthophoto et infrarouge couleur de l'IGN)"
  local opt=()
  if [ -n "$UGF" ]; then opt+=(--ugf "$UGF"); fi
  if [ -n "$COLONNE_UGF" ]; then opt+=(--colonne-ugf "$COLONNE_UGF"); fi
  if [ "$FICHES_SEPAREES" = "oui" ]; then opt+=(--separees); fi
  if [ "$RAFRAICHIR_IGN" = "oui" ]; then opt+=(--rafraichir); fi
  "$PY" "$ICI/rapport_ugf.py" --livrables "$DOSSIER_LIVRABLES" --zone "$ZONE" --annee "$ANNEE_CARTE" \
        --wms "$WMS_URL" --couche-ortho "$COUCHE_ORTHO" --couche-irc "$COUCHE_IRC" \
        --wfs "$WFS_URL" --graphe "$GRAPHE_ORTHO" --jobs "$JOBS" --sortie "$FICHES_PDF" ${opt[@]+"${opt[@]}"}
}

# Zone carrée autour d'un point, pour travailler sans fichier de zone.
zone() {
  [ -n "$CENTRE" ] || echec "l'étape zone demande CENTRE=\"longitude,latitude\" (degrés décimaux), par exemple CENTRE=\"4.957,47.268\"."
  [ -f "$ICI/perturbations_alphaearth.py" ] || echec "perturbations_alphaearth.py introuvable à côté de ce script."
  exiger_python
  "$PY" "$ICI/perturbations_alphaearth.py" zone --centre "$CENTRE" --rayon "$RAYON_ZONE_KM" --sortie "$PWD/$NOM_ZONE.gpkg"
  echo "Pour la suite : ZONE=$PWD/$NOM_ZONE.gpkg ./essences_alphaearth.sh perturbations"
}

# Coupes rases et feux : contours EFFIS, masque forêt, score de changement AlphaEarth, polygones, rapport.
perturbations() {
  [ -n "$ZONE" ] || echec "l'étape perturbations demande ZONE=/chemin/vers/zone.gpkg (l'étape zone en fabrique une autour d'un point)."
  [ -f "$ZONE" ] || echec "zone introuvable : $ZONE"
  local f
  for f in perturbations_alphaearth.py rapport_pdf.py rapport_ugf.py; do
    [ -f "$ICI/$f" ] || echec "$f introuvable à côté de ce script."
  done
  exiger_python
  if [ ! -s "$INDEX" ]; then echo "Index AlphaEarth absent : téléchargement."; telecharger_index; fi
  options_index
  mkdir -p "$DOSSIER_PERTURBATIONS"
  dire "Contours de feux EFFIS autour de $ZONE"
  "$PY" "$ICI/perturbations_alphaearth.py" feux --zone "$ZONE" --url "$EFFIS_URL" --sortie "$DOSSIER_PERTURBATIONS/feux_effis.gpkg" \
    || echo "EFFIS n'a pas répondu : la détection continue sans contour de feu (ou avec FEUX=...)."
  local opt=()
  if [ "$BDIFF" = "oui" ]; then
    dire "Incendies déclarés dans la BDIFF pour les communes de la zone"
    local optb=()
    if [ -n "$BDIFF_CSV" ]; then [ -f "$BDIFF_CSV" ] || echec "BDIFF_CSV introuvable : $BDIFF_CSV"; optb=(--fichier "$BDIFF_CSV"); fi
    "$PY" "$ICI/perturbations_alphaearth.py" bdiff --zone "$ZONE" --annees "$ANNEES_PERTURBATIONS" --url "$BDIFF_URL" \
          --wfs "$WFS_URL" --cache "$DONNEES" --sortie "$DOSSIER_PERTURBATIONS/bdiff.gpkg" ${optb[@]+"${optb[@]}"} \
      || echo "BDIFF non obtenue : la détection continue sans elle."
    if [ -s "$DOSSIER_PERTURBATIONS/bdiff.gpkg" ]; then opt+=(--bdiff "$DOSSIER_PERTURBATIONS/bdiff.gpkg"); fi
  fi
  if [ "$MASQUE_FORET" = "oui" ]; then
    bdforet
    opt+=(--masque "$BDFORET" --codes-exclus "$CODES_EXCLUS")
  fi
  if [ -s "$DOSSIER_PERTURBATIONS/feux_effis.gpkg" ]; then opt+=(--feux "$DOSSIER_PERTURBATIONS/feux_effis.gpkg"); fi
  if [ -n "$FEUX" ]; then [ -f "$FEUX" ] || echec "FEUX introuvable : $FEUX"; opt+=(--feux-perso "$FEUX"); fi
  if [ -n "$COUPES" ]; then [ -f "$COUPES" ] || echec "COUPES introuvable : $COUPES"; opt+=(--coupes "$COUPES"); fi
  dire "Score de changement AlphaEarth, années $ANNEES_PERTURBATIONS"
  "$PY" "$ICI/perturbations_alphaearth.py" detecter "${OPT_INDEX[@]}" --zone "$ZONE" --annees "$ANNEES_PERTURBATIONS" \
        --seuil "$SEUIL_PERTURBATION" --seuil-z "$SEUIL_Z" --surface-min "$SURFACE_MIN_PERTURBATION_HA" \
        --sortie "$DOSSIER_PERTURBATIONS" ${opt[@]+"${opt[@]}"}
  exiger_rapport
  dire "Rapport des perturbations"
  local optr=()
  if [ "$RAFRAICHIR_IGN" = "oui" ]; then optr+=(--rafraichir); fi
  "$PY" "$ICI/perturbations_alphaearth.py" rapport --dossier "$DOSSIER_PERTURBATIONS" --zone "$ZONE" \
        --wms "$WMS_URL" --couche-ortho "$COUCHE_ORTHO" --couche-irc "$COUCHE_IRC" --wfs "$WFS_URL" \
        --graphe "$GRAPHE_ORTHO" --max-fiches "$MAX_FICHES" --sortie "$PERTURBATIONS_PDF" ${optr[@]+"${optr[@]}"}
}

fin() {
  dire "Terminé."
  echo "Rapport de validation : $DOSSIER_MODELE/rapport.txt"
  if [ -n "$ZONE" ]; then
    echo "Livrables (cartes Lambert-93, polygones, parcelles, styles QGIS) : $DOSSIER_LIVRABLES"
    echo "Rapport PDF : $RAPPORT_PDF"
    if [ -f "$FICHES_PDF" ]; then echo "Fiches par UGF : $FICHES_PDF"; fi
  fi
}

case "${1:-tout}" in
  installer)   installer ;;
  telecharger) telecharger ;;
  controler)   controler ;;
  etiquettes)  etiquettes ;;
  extraire)    extraire ;;
  entrainer)   entrainer ;;
  bdforet)     bdforet ;;
  predire)     predire ;;
  produits)    produits ;;
  rapport)     rapport ;;
  fiches)      fiches ;;
  zone)        zone ;;
  perturbations) perturbations ;;
  tout)        if [ "$SOURCE" = "bdforet" ]; then
                 installer; telecharger; etiquettes; extraire; entrainer; predire
               else
                 installer; telecharger; controler; extraire; entrainer; predire
               fi
               if [ -n "$ZONE" ]; then
                 produits; rapport
                 if [ -f "$ICI/rapport_ugf.py" ]; then fiches; else echo "rapport_ugf.py absent : pas de fiches par UGF."; fi
               fi
               fin ;;
  *)           echec "étape inconnue : $1 (installer telecharger controler etiquettes extraire entrainer bdforet predire produits rapport fiches zone perturbations tout)" ;;
esac
