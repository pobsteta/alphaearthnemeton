# alphaearthnemeton

Embeddings satellitaires annuels **AlphaEarth Foundations** (Google DeepMind,
64 dimensions, 10 m, 2017-2025) pour le paquet [`nemeton`](https://github.com/pobsteta/nemeton) :
indicateur **N5 — distance à la référence** (spec 064 de `nemeton`).

R pur : ni Python, ni compte Earth Engine. Les COG publics du bucket
`gs://alphaearth_foundations` sont lus par fenêtre (requêtes HTTP partielles,
GDAL `/vsicurl/`), après une requête spatiale sur l'index GeoPackage publié.

```r
# remotes::install_github("pobsteta/alphaearthnemeton")
library(alphaearthnemeton)

emb <- aef_fetch(units, years = 2023:2024)   # liste nommée par année
res <- nemeton::indicateur_n5_distance_reference(units, emb,
                                                 reference = reserves)
```

## Ce que fait `aef_fetch()`

1. interroge l'index `aef_index.gpkg` (une ligne par COG) sur l'emprise ;
2. lit la seule fenêtre utile de chaque COG (int8, NoData -128) ;
3. dé-quantifie : `sign(x) * (x / 127.5)^2` (chaque pixel redevient un vecteur
   de norme 1) ;
4. reprojette en Lambert-93 (EPSG:2154 ; 3035 hors France) sur une grille de
   10 m calée sur les multiples de 10 m, au **plus proche voisin** (une
   interpolation casserait la norme des vecteurs) ;
5. mosaïque les tuiles et écrit un COG float32 dans un cache adressé par
   contenu (version, année, CRS, emprise, tuiles sources).

Mesure du 2026-11-05 : 2 × 2 km près de Dabo, années 2023 et 2024, 52 s ;
même appel ensuite : 4 s (cache).

## Référence essences : random forest sur PureForest

Score de référence, sans GPU, à comparer à MAESTRO (`maestronemeton`) :

```sh
S=$(Rscript -e 'cat(system.file("scripts/reference_rf_pureforest.R", package = "alphaearthnemeton"))')
Rscript "$S" sortie=data/rf_pureforest essai=TRUE   # vérifier la chaîne
Rscript "$S" sortie=data/rf_pureforest annee=2023   # calcul complet
```

Seules les métadonnées de PureForest sont téléchargées (environ 50 Mo) : ni
images, ni LiDAR. Le protocole `official` (apprentissage sur `train`, score sur
`test`) est celui de MAESTRO ; `forest_cv` valide par forêt sur tout le jeu.
Comparer les `bacc`, pas les exactitudes globales : les chênes dominent le test.

## Jeu d'apprentissage national BD Forêt

Source d'étiquettes par défaut du lanceur (`source=national`) : des points
tirés dans les polygones mono-essence de la BD Forêt V2, dans 276 carrés de
10 km répartis dans les 11 grandes régions écologiques (GRECO), avec leurs
embeddings AlphaEarth.

```sh
S=$(Rscript -e 'cat(system.file("scripts/reference_bdforet_nationale.R", package = "alphaearthnemeton"))')
Rscript "$S" sortie=data/national annee=2024 processus=8
```

Chaque carré est un bloc interne des tuiles AlphaEarth : le lire ne coûte
qu'un bloc par bande (environ une heure pour 276 carrés avec 8 processus).
Les étapes BD Forêt sont communes à toutes les années ; une autre année ne
refait que la lecture AlphaEarth.

Résultats 2022 (118 000 points, forêt aléatoire, précision équilibrée) :

| Évaluation | 17 classes | 14 classes (sans « Autre … ») |
|---|---|---|
| Validation croisée par carrés de 10 km | 0,58 | 0,67 |
| Une GRECO laissée de côté (moyenne des 11) | 0,41 | 0,48 |

Le transfert vers PureForest (12 essences communes, sapin et épicéa
regroupés) atteint 0,81 ; dans l'autre sens, un modèle PureForest appliqué à
la BD Forêt nationale tombe à 0,62. Les classes fourre-tout sont donc exclues
par défaut (`fourre_tout=oui` pour les garder).

## Carte des essences, coupes rases et feux

La chaîne des scripts Python de `inst/scripts/` est portée en R, rapports PDF
compris (Typst, fourni par Quarto : aucune installation LaTeX).

| Étape | Fonctions |
|---|---|
| Étiquettes : jeu national (`reference_bdforet_nationale.R`) ou BD Forêt V2 autour de la zone (filtre OSO) | `bdforet_fetch()`, `bdforet_labels()` |
| Extraction, modèle, validation | `aef_extract()`, `aef_merge_classes()`, `aef_species_model()`, `aef_rf_benchmark()`, `aef_dimension_importance()` |
| Carte à 10 m et produits (carte lissée, polygones, parcelles, styles QGIS) | `aef_predict_species()`, `aef_species_products()` |
| Contrôle (BD Forêt, OSO) | `aef_check_species_map()` |
| Rapport PDF, fiches par UGF avec orthophotos IGN | `aef_species_report()`, `aef_ugf_sheets()` |
| Coupes rases et feux (EFFIS, BDIFF), rapport | `effis_fires()`, `bdiff_fires()`, `aef_disturbances()`, `aef_disturbance_report()` |

Lanceur en ligne de commande, équivalent de `essences_alphaearth.sh` :

```sh
S=$(Rscript -e 'cat(system.file("scripts/essences_alphaearth.R", package = "alphaearthnemeton"))')
Rscript "$S" carte zone=ma_foret.gpkg annee=2024
Rscript "$S" fiches zone=.../data/parcels.gpkg annee=2024
Rscript "$S" zone centre=4.957,47.268 rayon_km=3 nom=couchey
Rscript "$S" perturbations zone=couchey.gpkg annees=2024,2025
```

Vérifié contre les scripts Python sur les mêmes données : carte, produits et
contrôle identiques (parcelles 2024), fiches UGF identiques (50 UGF),
perturbations de Velars 2019-2021 identiques (seuils, taches, feux, BDIFF).

## Fréquence locale des essences

Le modèle apprend à poids égaux par essence : ses probabilités supposent des
essences également fréquentes. Par défaut (`frequence=oui`), le lanceur les
multiplie par la part de surface de chaque essence dans les peuplements purs
de la BD Forêt à 10 km autour de la zone (`frequence_km`), adoucie par la
puissance `alpha=0.25`, puis renormalise (`aef_species_prior()`, argument
`prior` de `aef_predict_species()`).

| Validation croisée nationale (14 essences) | Précision équilibrée | Surface juste |
|---|---|---|
| Sans pondération | 0,680 | 77 % |
| Fréquence locale, α = 0,25 | 0,706 | 84 % |
| Fréquence locale, α = 1 | 0,652 | 83 % |
| Fréquence de la GRECO, α = 0,5 | 0,592 | 76 % |

Sur les parcelles 2024, l'accord avec les peuplements purs de la BD Forêt
passe de 77 % à 89 % (86 % avec le LiDAR). Une essence absente de la BD
Forêt locale devient presque impossible à prédire.

## Plusieurs années et réseaux de neurones (option)

Deux réglages, désactivés par défaut, améliorent surtout les pins :

- `annees_modele=2020,2021,2022,2023,2024` : le modèle reçoit les embeddings
  de plusieurs années côte à côte (320 valeurs par pixel au lieu de 64). La
  moyenne des années apporte beaucoup moins. Une table
  `embeddings_<annee>.rds` est nécessaire par année.
- `reseaux=3` : les probabilités sont la moyenne de la forêt aléatoire et de
  trois petits réseaux de neurones (une couche de 128 neurones, écrits en R
  pur, environ 20 s chacun).

```sh
for a in 2020 2021 2022 2023 2024; do
  Rscript reference_bdforet_nationale.R sortie=data/national annee=$a
done
Rscript "$S" carte zone=ma_foret.gpkg annee=2024 \
  annees_modele=2020,2021,2022,2023,2024 reseaux=3
```

Validation croisée nationale par carrés de 10 km (110 148 points, 14
essences, sans la pondération par la fréquence locale) :

| Modèle, 5 années | Précision équilibrée | Précision globale | Pin sylvestre | Pin laricio ou noir | Robinier |
|---|---|---|---|---|---|
| Forêt aléatoire seule (200 arbres) | 0,702 | 0,758 | 0,73 | 0,55 | 0,17 |
| Réseaux seuls | 0,796 | 0,785 | 0,75 | 0,65 | 0,72 |
| Forêt aléatoire + réseaux | 0,795 | 0,800 | 0,77 | 0,64 | 0,64 |

(Colonnes par essence : rappel.) Sur le jeu de test BD Forêt v3 de l'IGN
(juin 2026, 66 zones exclues de l'apprentissage), avec la fréquence locale,
l'accord dans les peuplements purs atteint 89 % (87 % en équilibré). La v3
est elle-même produite avec de l'IA : c'est un accord, pas une exactitude.

Limites : une carte lit cinq fois plus de données ; une coupe pendant la
période brouille le signal (voir `aef_disturbances()`) ; avec `lidar=oui`,
les réseaux ne servent qu'aux pixels sans LiDAR.

En R : `aef_bind_years()`, puis `aef_species_model(networks = 3)`.

## LiDAR HD (option)

Avec `lidar=oui`, les pixels couverts par le LiDAR HD de l'IGN sont classés
par un modèle empilé : les probabilités AlphaEarth (hors sac) et 23 mesures du
nuage de points dans une fenêtre de 20 m (hauteurs, profil vertical,
pénétration, échos multiples, intensité) entrent dans une seconde forêt
aléatoire. Les mesures d'apprentissage (`lidar_nuage.csv`, 12 600 points du
jeu national) viennent de `reference_lidar_nationale.R` et `lidar_nuage.py` ;
sur la zone, les dalles (100 à 250 Mo) sont téléchargées une fois dans le
cache et lues en R par `lidR`.

```sh
Rscript "$S" carte zone=ma_foret.gpkg annee=2024 lidar=oui
```

Validation croisée par carrés sur les 12 348 points couverts par le LiDAR
(avec ou sans la pondération par la fréquence locale, α = 0,25) :

| Variante | Précision équilibrée | Précision globale | Surface juste |
|---|---|---|---|
| AlphaEarth | 0,643 | 0,659 | 76 % |
| AlphaEarth + fréquence | 0,643 | 0,664 | 84 % |
| AlphaEarth + LiDAR | 0,683 | 0,694 | 77 % |
| AlphaEarth + LiDAR + fréquence | 0,693 | 0,710 | 83 % |

Avec la pondération, le LiDAR apporte +5,0 points de précision équilibrée
(IC 95 % +4,2 à +5,8), surtout sur les essences moins fréquentes : rappel du
châtaignier 0,50 → 0,62, robinier 0,10 → 0,25, mélèze 0,53 → 0,63, pin
laricio 0,52 → 0,62, pin maritime 0,68 → 0,77. En surface juste, les deux font
jeu égal, et le rappel du chêne baisse (0,78 → 0,73) : sur les parcelles 2024,
dominées par le chêne, l'accord avec les peuplements purs de la BD Forêt est
de 89 % sans LiDAR, 86 % avec.

L'option reste donc désactivée par défaut : `lidar=oui` est recommandé pour
les forêts résineuses ou mélangées, pas pour une chênaie. Elle coûte le
téléchargement des dalles et environ 15 minutes de plus pour 500 ha.
Fonctions : `lidar_tiles()`, `lidar_download()`, `lidar_metrics()`,
`aef_lidar_model()`, `aef_lidar_benchmark()`.

## Contrôle de terrain

L'étape `terrain` du lanceur (ou `aef_field_plan()`) tire les placettes d'un
contrôle de terrain de la carte, une fois l'étape `carte` faite : un
échantillon stratifié par essence prédite et par classe de confiance (moins de
50 %, 50 à 80 %, plus de 80 %), avec au moins deux placettes par strate et le
reste réparti selon la surface. Les placettes sont espacées d'au moins 100 m, et
seuls les pixels entourés de huit pixels de la même essence prédite sont tirés :
une erreur GPS d'un pixel ne change pas la réponse attendue.

```sh
Rscript "$S" terrain zone=ma_foret.gpkg annee=2024 placettes=60
Rscript "$S" terrain zone=ma_foret.gpkg annee=2024 placettes=80 ugf=ugf.gpkg
```

Dans `livrables/terrain/` : `placettes.gpkg` et `placettes.csv` (identifiant,
essence prédite, confiance, coordonnées Lambert-93 et WGS84, poids, et colonnes
vides à remplir sur place : essence observée, seconde essence, couvert, date,
observateur, remarque), `strates.csv` et `LISEZMOI.txt` (protocole). Le poids
de chaque placette est la surface qu'elle représente : une fois le fichier
rempli, `aef_field_accuracy()` en tire une précision globale avec son erreur
type, et la précision par essence (part juste des pixels cartés dans
l'essence, part de l'essence retrouvée par la carte), sans le biais du tirage
stratifié.

## Accès

Google déclare le bucket en « requester pays » ; les requêtes anonymes étaient
servies le 2026-11-05. Si cela change :
`options(alphaearthnemeton.base_url = "https://data.source.coop/tge-labs/aef/v1/annual/")`
(miroir Source Cooperative, même arborescence) ou identifiants GCS de GDAL.

## Licences

- Paquet : GPL (>= 3).
- Données : **CC-BY 4.0**. Attribution obligatoire : *« The AlphaEarth
  Foundations Satellite Embedding dataset is produced by Google and Google
  DeepMind. »* (`aef_info()$attribution`).

## Tests

`testthat` sur des tuiles simulées (aucun réseau). Le test sur le bucket
public est optionnel : `AEF_TEST_NETWORK=true`.
