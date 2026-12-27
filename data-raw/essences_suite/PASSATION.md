# Essences : reprise du travail (27/12/2026)

Les points 1 à 5 ci-dessous ont été traités le 27/12/2026 : résultats dans `RESULTATS.md`.
Ce qui suit est l'état d'avant, gardé pour mémoire.
La pull request n° 7 (`feat/multi-annees-reseaux`) contient les options
`annees_modele=` et `reseaux=` ; elle attend une relecture. Cette branche en
part et n'ajoute que ce dossier (et `data-raw` dans `.Rbuildignore`).

## 1. Essences manquantes et mélanges : premier essai fait, rien d'intégré (suite : `RESULTATS.md`)

Étiquettes du jeu de test BD Forêt v3 (juin 2026), 159 911 points, 67 zones
en 62 groupes distants de 10 km. Validation à 5 plis par groupe. Modèle : 2
réseaux, 5 années, sans forêt aléatoire ni fréquence locale. Apprentissage :
jeu national v2 (hors zones v3) + points v3 des autres plis. Un seul essai par
réglage, sans intervalle d'erreur.

| Réglage | Purs, 14 essences : accord / équilibré | AUC mélange (pixel) |
|---|---|---|
| A. v2 seule, 14 classes | 82,3 % / 84,5 % | 0,635 |
| B. + étiquettes v3 pures | 82,3 % / 85,0 % | 0,643 |
| C. + bouleau, frêne, saule, aulne | 82,3 % / 84,1 % | 0,656 |
| D. + 5 classes de mélange | 77,9 % / 80,6 % | 0,657 |

Rappel / précision dans C : bouleau 60 / 31 %, saule 70 / 37 %, frêne
12 / 29 %, aulne 0 / 0 %. Le laricio perd en rappel (76 % dans A, 60 % dans C).
Dans D, 24 % des points mélangés sont dits mélangés, contre 9 % des purs.

Lecture : bouleau et saule sont apprenables mais trop prédits ; frêne et aulne
manquent d'étiquettes ; les classes de mélange ne marchent pas (perte sur les
purs, mélanges presque pas détectés). Charme (7 groupes), cèdre (5) et
arbousier (1) n'ont pas été essayés.

Pistes : ne garder que bouleau et saule ; régler leur poids pour remonter la
précision ; refaire avec forêt aléatoire + réseaux + fréquence locale ;
intervalles par bootstrap sur les groupes. La fréquence locale vient de la v2,
qui ne distingue ni le bouleau ni le frêne : il leur faut un autre a priori.

## 2. Proportions par essence : pas commencé (fait depuis : `RESULTATS.md`)

Les coordonnées publiques des placettes de l'inventaire forestier sont
données au kilomètre près : elles ne permettent pas d'apprendre sur des pixels
de 10 m. Alternatives : polygones mélangés de la v3 (composition connue, pas
les proportions), placettes à coordonnées exactes (les vôtres, ou accès encadré
auprès de l'IGN) ; l'inventaire public reste utile pour contrôler des totaux
régionaux.

## 3. Nettoyage des étiquettes v2 : pas commencé (fait depuis : `RESULTATS.md`)

Idée : retirer les points perturbés (`aef_disturbances()`, ou saut entre les
embeddings 2020 à 2024 d'un même point), puis comparer avec et sans, mêmes plis.

## 4. Sentinel-2 : pas commencé (fait depuis : `RESULTATS.md`)

Depuis l'espace de travail cloud utilisé, les catalogues Sentinel-2 habituels
(Copernicus, Earth Search, Planetary Computer, GEODES) étaient bloqués par les
réglages réseau. `storage.googleapis.com/gcp-public-data-sentinel-2` répondait.

## 5. Contrôle de terrain : pas commencé (fait depuis : `RESULTATS.md`)

À produire : plan d'échantillonnage stratifié par essence prédite et par
confiance, et fichier de placettes prêt pour le terrain.

## Données déjà extraites

- Partie v3 : branche `donnees/essences-suite` (52 Mo, à ne pas fusionner) :
  `git clone --depth 1 -b donnees/essences-suite https://github.com/pobsteta/alphaearthnemeton donnees_v3`
- Partie nationale : `essences_suite_national.zip` (26 Mo), fourni à part.
- `python3 donnees_v3/reconstituer.py <zip national décompressé> <sortie>`
  recrée `c_<annee>.npy`, `v3pts.csv` et `v3b.gpkg` : les étapes 1 à 3
  ci-dessous sont alors inutiles.

## Scripts (Python, brouillons de travail)

Ils lisent et écrivent dans le dossier courant ; dépendances : numpy, pandas,
geopandas, rasterio, scikit-learn, scipy, requests, pillow, pyproj, shapely.

1. `wms.py` : zones de test v3 (`zones.json`) ; `v3b.py` : polygones v3 par le
   WMS de la Géoplateforme (`v3b.gpkg`).
2. `v3pts.py` : points v3 (grille de 40 m, à plus de 20 m des bords), AlphaEarth
   2022 et code v2 (`v3pts.csv`). Demande `ix.gpkg`, l'index AlphaEarth
   (`aef_index.gpkg` du bucket public).
3. `years.py` : 2020, 2021, 2023, 2024 (`c_<annee>.npy`, points nationaux puis
   points v3).
4. `base.py`, `e1.py`, `s1.py A B C D` : essai du point 1 (`grp.csv` : groupe de
   chaque zone).
5. `mix.py` : test sur les mélanges ; dépend de fichiers intermédiaires non
   fournis, à lire comme référence de méthode.

`nat_emb_u.csv` est l'export CSV de `embeddings_2022.rds` du jeu national. Ce
jeu n'est pas dans le dépôt : il faut le fournir à nouveau
(`embeddings_2022.rds`, `points.rds`, `lidar_nuage.csv`).

La v3 est produite avec de l'IA : tous ces scores mesurent un accord, pas une
exactitude de terrain.
