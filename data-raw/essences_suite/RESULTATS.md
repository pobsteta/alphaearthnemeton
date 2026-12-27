# Essences : résultats des points 1 à 5 (27/12/2026)

Suite de `PASSATION.md`. Mêmes données : les 159 911 points du jeu de test BD Forêt v3
(67 zones, 62 groupes), validation à 5 plis par groupe (mêmes plis partout),
apprentissage sur le jeu national v2 hors zones v3 et sur les points v3 des autres plis.
Les intervalles à 95 % viennent d'un bootstrap sur les 62 groupes (1 000 tirages) ; les
différences sont appariées (mêmes tirages). La v3 est elle-même produite avec de l'IA :
ces scores mesurent un accord avec elle, pas une exactitude de terrain.

Scripts (Python, dans ce dossier ; `s2.py` demande aussi `pystac-client`) : `p1.py` puis `ev1.py E2|E6` (point 1), `p2.py`
(point 2), `p3.py` (point 3), `s2.py` puis `s2ev.py` (point 4). Ils lisent les fichiers
recréés par `reconstituer.py` et l'export `nat_emb_u.csv` de `embeddings_2022.rds`
(117 747 lignes, dans l'ordre des `national_<annee>.npz` : vérifié, cosinus médian
0,976 entre 2022 et 2020 au même point, contre 0,90 avec le point voisin).
Le point 5 est dans le paquet R.

## 1. Bouleau et saule : à garder, avec deux a priori tirés de la v2

Modèle : réseaux (2) et forêt aléatoire (300 arbres) sur les 5 années, moyennés. Deux
a priori multiplient ensuite les probabilités :

- **zone** : part de chaque essence pure de la v2 dans la zone (puissance 0,25), comme
  `aef_species_prior()` ; neutre pour les essences absentes de la v2 ;
- **pixel** : rapport P(essence | code v2 du pixel) / P(essence), appris sur les points v3
  des plis d'apprentissage (puissance 0,5). C'est l'a priori qui manquait au bouleau et au
  saule : 47 % des points de saule et 28 % des points de bouleau tombent dans le code v2
  `FF1-49-49` (autres feuillus purs), où le rapport vaut 38 pour le saule et 10 pour le
  bouleau.

16 classes (14 + bouleau, saule), points purs :

| Réglage | Accord, 14 essences | Équilibré, 14 | Équilibré, 16 | Bouleau rappel / précision | Saule rappel / précision | Laricio rappel |
|---|---|---|---|---|---|---|
| Réseaux seuls | 84,1 % | 85,9 % | 83,2 % | 58 / 77 % | 72 / 88 % | 72 % |
| + forêt aléatoire | 85,0 % | 86,2 % | 83,5 % | 57 / 77 % | 72 / 90 % | 70 % |
| + a priori zone | 90,7 % | 90,6 % | 86,0 % | 41 / 81 % | 67 / 93 % | 83 % |
| **+ a priori zone et pixel** | **92,1 %** | **91,3 %** | **87,6 %** | **55 / 82 %** | **70 / 90 %** | **89 %** |

Écart du réglage retenu avec les réseaux seuls : accord +8,0 points [+4,4 ; +12,5],
équilibré 14 +5,4 [+2,9 ; +7,7], équilibré 16 +4,4 [+2,2 ; +6,6]. Le laricio retrouve
son rappel. Le saule n'a que 12 groupes : son rappel a pour intervalle [1 % ; 89 %].

« Trop prédits » : la précision de 31 % (bouleau) et 37 % (saule) de la passation comptait
comme fausses toutes les prédictions hors points purs. Avec le réglage retenu, 52 % des
pixels dits bouleau et 41 % des pixels dits saule sont dans des polygones v3 `49-50`
(mélange de feuillus), où ces essences sont plausibles, et 15 % des pixels dits saule sont
des frênaies (ripisylves). Sur les points purs, la précision est de 82 % et 90 %. Baisser le
poids des deux essences n'aide pas : le facteur choisi par validation imbriquée (sur les 4
autres plis) vaut 1 dans 5 plis sur 5.

20 classes (+ frêne, aulne, charme, cèdre), même réglage : frêne 8 % de rappel, aulne 0 %,
charme 2 %, cèdre 32 % [3 % ; 94 %] (5 groupes). Accord sur les 14 : 91,2 % au lieu de
92,1 %. Ces quatre essences manquent d'étiquettes : à ne pas ajouter.

Classes de mélange : pas retentées (réglage D de la passation : perte sur les purs,
mélanges presque pas détectés). Le point 2 traite les mélanges par les proportions.

**Intégration dans le paquet R (non faite, à décider)** : il faudrait (a) les points v3 purs
de bouleau et de saule dans le jeu d'apprentissage, donc un jeu v3 dans le dépôt ou fourni à
part, comme le jeu national ; (b) une table P(essence | code v2), petite (codes v2 x 16
classes), apprise sur la v3 et livrée avec le paquet ; (c) l'a priori pixel dans
`aef_predict_species()`, qui lit déjà la BD Forêt v2 de la zone pour le masque.

## 2. Proportions par essence : bonnes en total, faibles dans un polygone mélangé

Pas de proportions de référence (voir la passation). Contrôle de cohérence avec ce que l'on
sait : un peuplement pur de la BD Forêt a une essence à 75 % au moins du couvert ; un
mélange v3 nomme ses essences. Estimateurs : part des pixels où l'essence est la plus
probable (vote), ou moyenne des probabilités. 1 889 polygones v3 d'au moins 10 points,
probabilités hors pli du réglage retenu au point 1.

| | Vote | Moyenne des probabilités |
|---|---|---|
| Purs : part médiane de leur essence | 98 % | 86 % |
| Purs : part ≥ 75 % | 77 % | 65 % |
| Mélanges : essence de tête ≥ 75 % | 67 % | 39 % |
| Chêne-hêtre (`01-09`, 92 pol.) : les 2 essences ≥ 10 % | 32 % | 48 % |
| Hêtre-sapin/épicéa (`09-61`, 31 pol.) : les 2 ≥ 10 % | 23 % | 29 % |

Témoin : la règle « les 2 essences ≥ 10 % » n'est vraie que dans 2 à 14 % des polygones purs
de chacune. Le signal existe, mais deux tiers des mélanges chêne-hêtre sont vus comme
presque purs. Le vote sépare mieux les purs ; la moyenne des probabilités voit mieux les
mélanges, mais dilue tout (même un pur n'atteint que 86 %).

En total, c'est bon : sur l'ensemble des points purs, la part de chaque essence est retrouvée
à 0,3 point près en moyenne (vote ; bouleau sous-estimé, 3,2 % au lieu de 4,8 %), et par
zone (65 zones de 200 points ou plus) la part de surface mal attribuée est de 5,5 % en
médiane (26 % au 90e centile).

Conclusion : des proportions par UGF ou par massif, oui (somme sur des pixels, déjà dans
`aef_species_products()`) ; des proportions dans un polygone mélangé, pas sans placettes à
coordonnées exactes pour les apprendre et les valider. L'inventaire public reste utile pour
contrôler des totaux régionaux, une fois une carte régionale produite.

## 3. Nettoyage des étiquettes v2 : pas de gain mesurable

Score d'un point national : saut d'embedding le plus fort entre deux années consécutives de
2020 à 2024 (1 - cosinus, centré-réduit par médiane et écart absolu médian, comme
`aef_disturbances()`). z > 5 : 5,7 % des points (peupleraies 21 %, pin maritime 13 %,
sapin/épicéa 11 %, robinier 10 % ; pin d'Alep 1 %). Test sur les points v3 purs, 14
essences ; A : appris sur le national seul ; B : + points v3 des autres plis. Témoin : retrait
au hasard du même nombre de points.

| Variante | A : accord | Écart | B : accord | Écart |
|---|---|---|---|---|
| Tout | 83,9 % | | 83,8 % | |
| z > 5 retirés | 83,4 % | -0,5 [-1,4 ; +0,3] | 84,5 % | +0,6 [-0,9 ; +2,2] |
| z > 3 retirés (13 %) | 83,8 % | -0,1 [-1,2 ; +0,9] | 84,7 % | +0,9 [-0,3 ; +2,0] |
| Hasard (témoin) | 85,1 % | +1,2 [+0,2 ; +2,5] | 84,4 % | +0,6 [-0,3 ; +1,5] |

Les écarts sont de l'ordre de la variation d'un apprentissage à l'autre (le témoin au hasard
fait aussi bien) : pas de gain. Seul signe : le rappel du sapin/épicéa passe de 76 à 82 %
(B, z > 5), cohérent avec les scolytes, sur un seul essai. À ne pas intégrer ; à revoir si
des étiquettes plus anciennes (v2 de 2007 à 2018) sont un jour datées : les coupes d'avant
2020 ne se voient pas dans les sauts 2020-2024.

## 4. Sentinel-2 : pas d'apport mesurable à AlphaEarth

Ici, les catalogues répondent : Earth Search (`sentinel-2-l2a`, COG sur AWS) a servi.
Pour chacune des 67 zones v3 : scènes de 2022 (mars à mi-novembre, nuages < 70 %), masque
SCL (végétation et sol nu), et par saison (printemps, été, automne) les 3 scènes où le plus
de points sont clairs ; 10 bandes lues au point. Variables : médianes de saison des 10
bandes et du NDVI (33). 98 % des points ont les trois saisons, 3 observations claires par
saison en médiane. Lire toutes les scènes coûtait environ 1 Go par zone de 3 km : d'où la
limite à 9 scènes.

Le jeu national n'a pas de Sentinel-2 : apprentissage sur les seuls points v3 purs des autres
plis (16 classes), d'où des scores plus bas qu'au point 1 (le pin d'Alep, sur peu de
groupes, n'est jamais retrouvé). Réseaux + forêt aléatoire.

| Variables | Accord, 14 | Équilibré, 14 | Équilibré, 16 | Écart d'accord avec AlphaEarth |
|---|---|---|---|---|
| AlphaEarth 2020-2024 | 77,4 % | 65,4 % | 66,0 % | |
| Sentinel-2 2022 seul | 50,1 % | 41,6 % | 40,1 % | -27,3 [-34,4 ; -20,1] |
| AlphaEarth + Sentinel-2 | 78,2 % | 66,7 % | 67,2 % | +0,8 [-0,4 ; +2,1] |

L'ajout ne se distingue pas de zéro (équilibré 16 : +1,2 [-0,9 ; +2,7]). Gains par essence
sur un seul essai : mélèze 61 → 69 %, robinier 46 → 56 % ; pertes : châtaignier
28 → 21 %. AlphaEarth résume déjà les séries Sentinel-2 (et Landsat, radar) de l'année :
des médianes de saison n'apportent presque rien de plus. À ne pas intégrer. Usage possible :
une année qu'AlphaEarth ne couvre pas encore, mais il faudrait alors un modèle appris sur
Sentinel-2 seul, nettement moins bon.

## 5. Contrôle de terrain : fait, dans le paquet R

`aef_field_plan()` et l'étape `terrain` du lanceur : placettes tirées par strate (essence
prédite x confiance < 50, 50 à 80, ≥ 80 %), au moins 2 par strate, le reste à la surface,
espacées de 100 m, seulement au cœur de taches homogènes (3 x 3 pixels de la même essence
prédite), avec le poids de chacune. Sorties : `placettes.gpkg`, `placettes.csv`
(coordonnées Lambert-93 et WGS84, colonnes vides à remplir sur place), `strates.csv`,
`LISEZMOI.txt` (protocole). `aef_field_accuracy()` lit le fichier rempli et donne la
précision globale (avec erreur type) et par essence, estimateur stratifié ; une placette
non visitée laisse son poids aux autres de sa strate. Tests sur carte simulée, sans réseau.
Pas d'exemple sur une carte réelle : aucune carte produite n'est sur cette machine.

## 6. Apprentissage sur les cinq départements v3

Scripts : `d5.py A B C D`, puis `d5ev.py`. Apprentissage : national (102 648 points) et
départements (80 940 points, 79 carrés), rien à moins de 10 km d'une zone de test. Contrôle :
points purs des 67 zones, 62 groupes. Un seul essai par réglage.

| Modèle, avec les a priori | Accord, 14 essences | Équilibré, 14 | Accord, 21 essences |
|---|---|---|---|
| National seul, fréquence locale | 90,0 % | 89,8 % | 79,9 % |
| + départements, 16 essences, + code V2 | 91,4 % | 91,7 % | 82,3 % |
| **+ départements, 21 essences, + code V2** | **91,1 %** | **91,8 %** | **84,9 %** |
| + départements, 18 essences (sans frêne, charme, saule), + code V2 | 91,3 % | 91,7 % | 84,2 % |

Écarts (bootstrap sur les groupes, 95 %) : départements sans a priori, 16 essences contre
national seul : accord 14 +0,2 point [-1,0 ; +1,2]. Code V2 du pixel (16 essences) : accord 14
+1,2 [+0,7 ; +1,8]. 21 essences contre 16 : accord 14 -0,3 [-0,8 ; +0,1], accord 21 +2,6
[+0,3 ; +5,5]. 21 essences contre national et fréquence locale : accord 14 +1,1 [+0,1 ; +2,1],
accord 21 +4,9 [+2,5 ; +7,8].

| Essence | Rappel | Précision | Groupes de zones |
|---|---|---|---|
| Aulne | 67 % | 87 % | 11 |
| Cèdre | 79 % | 96 % | 5 |
| Arbousier | 47 % | 100 % | 1 |
| Bouleau | 34 % | 78 % | 30 |
| Frêne | 16 % | 63 % | 24 |
| Charme | 13 % | 27 % | 7 |
| Saule | 7 % | 21 % | 12 |

Sans frêne, charme ni saule (18 essences contre 21) : accord 14 +0,1 [-0,3 ; +0,7], équilibré 14
0,0 [-0,5 ; +0,4], accord 21 -0,7 [-1,4 ; 0,0]. Rappel de l'aulne 67 → 60 %, du bouleau 34 → 32 %,
de l'arbousier 47 → 35 %. Rien à gagner à les exclure de l'apprentissage.

55 % des points de frêne sont dits peuplier et 59 % des points de charme, chêne. Le bouleau et
le saule sont moins bien retrouvés que dans la validation croisée du point 1 (rappel 55 et
70 %), où le modèle apprenait aussi sur d'autres zones de test. La précision du bouleau et du
saule n'est pas comparable à celle du point 1 : elle compte ici aussi les points de frêne,
d'aulne, de charme, de cèdre et d'arbousier.
