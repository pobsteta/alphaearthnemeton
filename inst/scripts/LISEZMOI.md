# Chaîne Python : essences, fiches par UGF, coupes rases et feux

Scripts autonomes (Linux, Python 3) qui exploitent les embeddings annuels AlphaEarth
(64 dimensions, 10 m). Ils ne dépendent pas du paquet R et s'installent seuls : le
lanceur crée son environnement Python dans `essences_aef/venv` au premier passage.

La même chaîne existe en R, sans Python, dans le paquet : voir
`essences_alphaearth.R` dans ce dossier et le README du paquet. Le lanceur R apprend par défaut
sur le jeu national BD Forêt (`reference_bdforet_nationale.R`), meilleur que
PureForest hors du sud de la France ; option `lidar=oui` pour le LiDAR HD.

Les six fichiers doivent rester dans le même dossier. Tout passe par le lanceur :

    ./essences_alphaearth.sh <étape>

## Carte des essences

    # Étiquettes PureForest (France entière)
    ZONE=parcels.gpkg ANNEE_CARTE=2024 ./essences_alphaearth.sh tout

    # Étiquettes BD Forêt V2 de la région, filtrées par OSO, validation par blocs
    SOURCE=bdforet ZONE=parcels.gpkg ANNEE_CARTE=2024 ./essences_alphaearth.sh tout

Sorties : carte brute et carte lissée en Lambert-93, polygones par essence, synthèse par
parcelle, styles QGIS, rapport PDF (`rapport`) et fiches par UGF avec orthophotos IGN
(`fiches`).

## Coupes rases et feux

    CENTRE="4.9095,47.3256" RAYON_ZONE_KM=2 NOM_ZONE=velars ./essences_alphaearth.sh zone
    ZONE=velars.gpkg ANNEES_PERTURBATIONS=2019,2020,2021 CODES_EXCLUS=AUCUN \
        ./essences_alphaearth.sh perturbations

Le score est la distance cosinus entre les vecteurs AlphaEarth de deux années. Les taches
au-dessus du seuil (médiane + `SEUIL_Z` écarts robustes des pixels de forêt) sont
rattachées à un contour de feu EFFIS, à un incendie déclaré dans la BDIFF (localisé à la
commune), ou classées en coupe rase probable ou autre changement. Le rapport PDF donne
l'état de la forêt (milieux BD Forêt V2, contours de feu, taches), le bilan par paire
d'années et une fiche par tache.

## Sources de données

| Donnée | Source |
|---|---|
| Embeddings AlphaEarth | miroir Source Cooperative (`tge-labs/aef`), sans compte |
| Étiquettes d'essences | PureForest (IGN), BD Forêt V2 (IGN, WFS) |
| Occupation du sol | OSO (cache nemeton) |
| Contours de feux | EFFIS (Copernicus), WFS |
| Incendies déclarés | BDIFF, export CSV du portail |
| Orthophotos et dates de vol | IGN, WMS et graphe de mosaïquage BD ORTHO |

## Ce qui a été vérifié

- Sur données fabriquées : lecture des tuiles dans les deux sens de rangement, surfaces,
  dates, calage des cartes, détection et classement des taches.
- Sur données réelles : feu de Velars-sur-Ouche du 31 juillet 2020 (contour EFFIS) et
  feu de Plombières-lès-Dijon du 3 septembre 2019 (BDIFF seule).

## Limites

- AlphaEarth est annuel : un événement de l'année N ne se lit qu'une fois l'année N
  publiée, en général au printemps N+1. Un feu de fin d'été ressort surtout l'année suivante.
- Le score dit qu'un pixel a changé, pas pourquoi : coupe rase, chablis et dépérissement
  brutal donnent le même signal. Seul un contour connu nomme un feu.
- Le rattachement à la BDIFF repose sur la commune et la surface : c'est un indice.
- Le seuil par défaut (`SEUIL_Z=5`) n'a été réglé que sur deux feux de Côte-d'Or.
