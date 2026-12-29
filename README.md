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
| Carte des événements (essence, feu, coupe rase, dépérissement possible, dates) | `aef_events()`, `aef_events_plot()`, `aef_nbr()` |

Lanceur en ligne de commande, équivalent de `essences_alphaearth.sh` :

```sh
S=$(Rscript -e 'cat(system.file("scripts/essences_alphaearth.R", package = "alphaearthnemeton"))')
Rscript "$S" carte zone=ma_foret.gpkg annee=2024
Rscript "$S" fiches zone=.../data/parcels.gpkg annee=2024
Rscript "$S" zone centre=4.957,47.268 rayon_km=3 nom=couchey
Rscript "$S" perturbations zone=couchey.gpkg annees=2024,2025
Rscript "$S" evenements zone=couchey.gpkg annee=2024 s2=.../sentinel2_theia \
  radar=.../coupes icd=.../annuel/2026.tif sufosat=.../dates.tif
```

Vérifié contre les scripts Python sur les mêmes données : carte, produits et
contrôle identiques (parcelles 2024), fiches UGF identiques (50 UGF),
perturbations de Velars 2019-2021 identiques (seuils, taches, feux, BDIFF).

## Carte des événements

`aef_events()` donne pour chaque pixel l'essence, l'événement et les deux dates
qui l'encadrent. Chaque source a son rôle :

| Source | Rôle |
|---|---|
| Carte AlphaEarth | essence |
| Sentinel-2 (cache de `nemeton`) | confirme et date les coupes rases, délimite les feux (chute du NBR) |
| Sentinel-1 (`nemetonsar::nemetonsar_detecter()`) | signale les zones à contrôler |
| ICD (`nemeton::run_icd_decoloration()`) | dépérissement possible |
| SUFOSAT publiée (`sufosat=`, facultatif) | confirme des coupes rases en plus |
| EFFIS (`effis_fires()`) | périmètre et date des feux |

`nemeton` et `nemetonsar` ne sont pas requis : la fonction lit leurs fichiers.

Essai sur Couchey et Marsannay-la-Côte (Côte-d'Or, 1 320 ha de forêt), avec le
feu du 29 juillet 2026 : 81 ha de feu net en forêt et 31 ha de feu léger
probable, pour 90 ha brûlés et 150 ha parcourus selon la préfecture. Sur 19
zones du radar, 2 sont le feu, 7 des coupes rases confirmées par Sentinel-2,
6 sont écartées et 4 restent à vérifier, hors des images Sentinel-2.

**Règle des coupes rases.** Une zone du radar est une coupe quand assez de ses
pixels perdent au moins 0,12 de NBR d'été de plus que la forêt voisine la même
année : 25 % des pixels à un an près de la date du radar, ou 40 % sur toutes les
années quand les dates du radar sont dispersées. Elle a été réglée sur 123 carrés
de 10 km répartis dans les 11 grandes régions écologiques, avec 3 363 taches de
SUFOSAT et 4 005 forêts intactes de même forme :

| Règle | Taches SUFOSAT retenues | Forêts intactes retenues |
|---|---|---|
| Moyenne de la zone, baisse de 0,20 (avant) | 33 % | 0,2 % |
| Part des pixels, comparée à la forêt voisine | 89 % | 4,5 % |

SUFOSAT n'est pas la vérité : sur 54 de ses taches jugées sur les images SPOT, 27
montrent une coupe nette, 11 une coupe partielle et 16 rien.

Contrôle sur les points de référence européens DISFOR (doi:10.57967/hf/7983), à un
an près et sans la comparaison à la forêt voisine, car ce sont des pixels isolés :
96 % des 191 coupes rases et 91 % des 517 coupes sanitaires sont retrouvées, avec
7 % des 1 186 forêts intactes (2 % des 201 situées en France ou à ses bords). Mais
64 % des 88 éclaircies et 88 % des 120 dépérissements passent aussi : le NBR dit
que le couvert a baissé, pas pourquoi.

Contrôle sur Dabo (Moselle, 4 860 ha, massif vosgien à petites coupes), jugé sur
les images SPOT annuelles de l'IGN : 12 des 13 coupes signalées par le radar sont
confirmées, contre 6 avec l'ancienne règle, et aucune des 14 zones écartées tirées
au hasard. Deux zones sans coupe visible, choisies parce que proches du seuil,
sont prises à tort.

**Coupes que le radar manque.** `aef_events()` parcourt aussi toute la forêt avec
Sentinel-2 seul (`s2_only = TRUE`, `s2_seul=oui` du lanceur) et marque à part des
« coupes probables ». Une simple baisse du NBR ne suffit pas : sur 42 lieux de
France, 26 étaient des prairies, des landes ou des pentes sèches. Il faut donc en
plus une forêt dense avant, 0,5 ha et un cœur de 60 m, une baisse moyenne de 0,20
et une baisse encore visible l'autre été. Sur 48 autres lieux absents de SUFOSAT,
la règle en garde 33 : 21 coupes nettes, 7 partielles et 5 erreurs, chiffre un peu
optimiste car le seuil de 0,20 a été choisi sur eux. À Couchey, elle ajoute deux
coupes visibles sur les photos (3,3 ha et 1 ha), à Marsannay aucune. Un feu absent
de `fires` peut passer pour une coupe probable, et la dernière année est moins sûre.

À savoir avant de s'en servir :

- la carte SUFOSAT (CESBIO, THEIA, doi:10.71961/M18T-KB92) est sous licence
  CC BY-NC 4.0 : une carte faite avec `sufosat=` ne peut pas servir à un usage
  commercial. Elle lit le même radar que `nemetonsar` : c'est une deuxième
  méthode, pas une observation indépendante ;
- rien n'a été vérifié sur le terrain. Une forte éclaircie ou un dépérissement
  peut passer pour une coupe rase, et les fausses alertes sont plus fréquentes
  dans les Alpes (14 %), en Corse (10 %) et dans l'Ouest (9 %) ;
- le radar seul ne suffit pas, et des dates radar dispersées ne prouvent pas
  une fausse alerte : deux des trois coupes confirmées en ont ;
- une coupe partielle n'est pas vue, ni un feu au sol sous un couvert intact ;
- « dépérissement possible » veut dire feuillage anormal cette année-là : une
  sécheresse peut suffire ;
- sans `fires`, un feu vu par le radar serait classé en coupe rase.

### En un seul appel

```r
r <- aef_event_map(zone, "projet/cache/layers/sentinel2_theia", "evenements",
                   icd = NULL, radar = NULL,   # facultatifs
                   progress = function(step, i, n, state) message(i, "/", n, " ", step, " ", state))
r$areas    # hectares par essence et événement
r$sources  # lue, absente ou en échec, et ce que cela change
```

Le modèle national (signatures 2020 à 2024, BD Forêt V2 et V3, réglages de la
carte de Couchey) est téléchargé une fois par `aef_model_download()`, depuis la
version publiée. **Il n'est pas joint à la version 2026.12.1** : la licence de la BD
Forêt v3 des cinq départements pilotes est à confirmer par l'IGN. Il faut `ranger` et `httr2`. Il a aussi appris sur les
points proches de la zone : un contrôle local n'est donc pas indépendant. Cette
fonction n'utilise pas SUFOSAT.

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

## BD Forêt v3 et code V2 du pixel

L'IGN diffuse deux jeux de la BD Forêt v3, tous deux utilisés ici :

| Jeu | Contenu | Usage | Script |
|---|---|---|---|
| Cinq départements (Dordogne, Hérault, Isère, Loiret, Haut-Rhin) | GeoPackage, IA corrigée par photo-interprétation, millésimes 2023 et 2024 | apprentissage | `reference_bdforet_v3.R` |
| 67 zones de quelques km² (bêta, juin 2026) | WMS de la Géoplateforme, IA brute | contrôle | `reference_bdforet_v3_zones_test.R` |

Le premier script télécharge les départements, puis tire 82 691 points dans
15 178 peuplements purs, répartis dans 80 carrés de 10 km. Il lit leur code BD
Forêt V2 et leurs embeddings de 2020 à 2024. Aux 14 essences du jeu national
s'en ajoutent sept que la V2 ne distingue pas : bouleau, saule, frêne, aulne,
charme, cèdre et arbousier.

```sh
S3=$(Rscript -e 'cat(system.file("scripts/reference_bdforet_v3.R", package = "alphaearthnemeton"))')
Rscript "$S3" sortie=data/v3
Rscript "$S" carte zone=ma_foret.gpkg annee=2024 annees_modele=2020,2021,2022,2023,2024 reseaux=2
```

L'extraction dure environ une heure (le réseau en fixe le rythme) et reprend
où elle en était si on relance la commande. Le lanceur ajoute ces points au
jeu national avec `v3=oui` (par défaut, dès que les tables
`data/v3/embeddings_v3_<année>.rds` existent) ; `exclues=` retire une essence.

Deux a priori multiplient ensuite les probabilités de chaque pixel :

- la fréquence locale (`frequence=oui`, ci-dessus) ; les essences absentes de
  la V2 y reçoivent un poids neutre (moyenne géométrique des autres, argument
  `neutral` de `aef_species_prior()`) ;
- le code BD Forêt V2 du pixel (`code_v2=oui`, par défaut avec `v3=oui` et
  `masque=oui`) : `aef_code_prior()` apprend sur les points v3 le rapport
  P(essence | code V2) / P(essence), à la puissance `alpha_code=0.5`. Sur les
  67 zones, près de la moitié du saule est dans le code `FF1-49-49` (autres
  feuillus purs), où ce rapport vaut 38.

Résultats sur les 67 zones, avec un modèle appris sur le jeu national et sur
ces mêmes zones (5 plis par groupe de zones, réseaux et forêt aléatoire sur 5
années, voir `data-raw/essences_suite/RESULTATS.md`) :

| Réglage | Accord, 14 essences | Équilibré, 16 | Bouleau rappel / précision | Saule rappel / précision |
|---|---|---|---|---|
| Sans a priori | 85,0 % | 83,5 % | 57 / 77 % | 72 / 90 % |
| Fréquence locale | 90,7 % | 86,0 % | 41 / 81 % | 67 / 93 % |
| Fréquence locale + code V2 | 92,1 % | 87,6 % | 55 / 82 % | 70 / 90 % |

Résultats sur les mêmes zones quand le modèle apprend sur le jeu national et
les cinq départements, sans aucun point à moins de 10 km d'une zone :

| Modèle, avec les a priori | Accord, 14 essences | Équilibré, 14 | Accord, 21 essences |
|---|---|---|---|
| National seul, fréquence locale | 90,0 % | 89,8 % | 79,9 % |
| + départements, 16 essences, + code V2 | 91,4 % | 91,7 % | 82,3 % |
| **+ départements, 21 essences, + code V2** | **91,1 %** | **91,8 %** | **84,9 %** |
| + départements, 18 essences (sans frêne, charme, saule), + code V2 | 91,3 % | 91,7 % | 84,2 % |

Les cinq départements n'améliorent pas à eux seuls les 14 essences du jeu
national (+0,2 point, non significatif) : le gain y vient du code V2. Ils
apportent des essences nouvelles, de qualité très inégale :

| Essence | Rappel | Précision | Groupes de zones |
|---|---|---|---|
| Aulne | 67 % | 87 % | 11 |
| Cèdre | 79 % | 96 % | 5 |
| Arbousier | 47 % | 100 % | 1 |
| Bouleau | 34 % | 78 % | 30 |
| Frêne | 16 % | 63 % | 24 |
| Charme | 13 % | 27 % | 7 |
| Saule | 7 % | 21 % | 12 |

L'aulne est utilisable ; le cèdre et l'arbousier le semblent, sur peu de
zones. Le bouleau est souvent manqué. Le frêne, le charme et le saule ne sont
pas fiables. `exclues="Frêne,Charme,Saule"` les retire, sans gain mesurable
sur les 14 essences (+0,1 point, non significatif) et avec un aulne un peu
moins bien retrouvé (60 %) : le réglage par défaut les garde. Ces scores mesurent un
accord avec la v3, elle-même produite avec de l'IA.

## Zone d'applicabilité (méthode CAST)

Le lanceur indique où la carte sort de ce que le modèle a appris (`aoa=oui`,
par défaut), avec la méthode du paquet [CAST](https://hannameyer.github.io/CAST/)
(Meyer et Pebesma, 2021), réécrite dans le paquet : CAST n'est pas nécessaire.

- **Indice de dissimilarité (DI)** : distance du pixel au point
  d'apprentissage le plus proche, rapportée à la distance moyenne entre ces
  points. Chaque dimension est pesée par son importance dans le modèle.
- **Zone d'applicabilité (AOA)** : pixels dont l'indice est sous le seuil
  observé entre forêts différentes du jeu d'apprentissage. Au-delà, les scores
  de validation ne disent rien de la prédiction.
- **Densité locale (LPD)** : nombre de points d'apprentissage sous ce seuil.

Sorties : `aoa_<année>_l93.tif` (1 dedans, 0 dehors) et
`dissimilarite_<année>_l93.tif` (indice et densité) ; le rapport donne la part
de la carte dans le domaine. En R :

```r
domaine <- aef_applicability(modele, donnees)
aef_applicability_map(domaine, carte, zone, 2024)
```

Cette carte complète la confiance, elle ne la remplace pas. Essai sur les 67
zones v3 (4 000 points de référence, plis par groupe de zones) :

| Question | Indice de dissimilarité | Confiance |
|---|---|---|
| Repérer les erreurs dans les peuplements purs (AUC) | 0,55 | 0,85 |
| Repérer l'arbousier, non appris (AUC, une seule zone) | 0,88 | 0,46 |
| Repérer l'aulne, non appris (AUC) | 0,84 | 0,86 |
| Repérer le charme, non appris (AUC) | 0,26 | 0,81 |

(AUC : 0,5 = hasard, 1 = parfait.) Seuls 1,7 % des points purs sont hors du
domaine : le jeu national couvre presque toute la forêt française. L'accord y
est de 80 %, contre 84 % dedans, un écart qui ne se distingue pas du hasard.
Une essence non apprise n'est hors du domaine que dans 0 à 13 % des cas, et
les peuplements mélangés passent pour ordinaires. Donc : un pixel dehors est à
vérifier ; un pixel dedans n'est pas garanti.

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
