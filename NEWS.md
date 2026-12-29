# alphaearthnemeton 2026.12.1.9000 (développement)

# alphaearthnemeton 2026.12.1 (2026-12-29)

- `aef_event_map()` : la carte des événements d'une forêt en un appel (emprise,
  scènes Sentinel-2, ICD et radar facultatifs). Elle dit pour chaque source si
  elle est lue, absente ou en échec, ne s'arrête que sans signatures, modèle ou
  Sentinel-2, ne refait pas une étape déjà faite et n'utilise pas SUFOSAT.
- Moins de mémoire, même carte : `aef_predict_species()` ne lit que les pixels
  utiles, la forêt prédit par lots de 25 arbres et le modèle livré la garde sous
  une forme compacte (3,2 Go de pointe sur Couchey au lieu de 10,7).
- `bdforet_fetch()` et `effis_fires()` réessaient les pannes passagères. EFFIS en
  panne, `aef_event_map()` reprend les derniers feux lus sur l'emprise.
- `aef_model_download()` : modèle national des essences téléchargé depuis la
  version publiée, gardé en cache, refusé si son empreinte est fausse. **Le
  modèle n'est pas encore joint à cette version** : la licence de la BD Forêt v3
  des cinq départements pilotes est à confirmer par l'IGN. D'ici là, donner un
  modèle à `aef_event_map(model = )` ou placer le fichier dans le cache.
- `aef_events()` cherche aussi les coupes que le radar manque, avec Sentinel-2
  seul (`s2_only = TRUE`, `s2_seul=oui` du lanceur). Elles forment un événement à
  part, « Coupe probable (Sentinel-2 seul) » (code 6). Sur 33 lieux de France
  retenus et jugés sur photos : 21 coupes nettes, 7 partielles, 5 erreurs.
- Coupes rases de `aef_events()` : nouvelle règle, réglée sur 123 carrés de 10 km
  dans toute la France. Elle compte les pixels de la zone dont le NBR d'été
  baisse de `drop` (0,12) de plus que la forêt voisine, au lieu de moyenner la
  zone (0,20). `drop_share` (25 %, ou 40 % si les dates du radar sont
  dispersées) fixe la part exigée. Elle retient 89 % des taches de SUFOSAT au
  lieu de 33 %, et 4,5 % des forêts intactes au lieu de 0,2 %. À Dabo, 12 coupes
  sur 13 au lieu de 6, sans `sufosat=`. Sous la moitié de la zone, seuls les
  pixels en baisse sont marqués. Une date de fin de coupe n'est plus prise en
  mai ni en octobre. La table `zones` gagne `part_baisse`.
- `aef_events()` accepte la carte SUFOSAT publiée (`sufosat=`, aussi dans le
  lanceur) : elle confirme une zone radar qu'elle couvre à 40 % ou plus
  (`sufosat_min`), et ses taches seules comptent si Sentinel-2 montre une baisse.
  À Dabo, 13 coupes rases sur 14 sont trouvées au lieu de 6. Usage non
  commercial (CC BY-NC 4.0). La table `zones` gagne les colonnes `source` et
  `part_sufosat`.
- Carte des événements : `aef_events()` croise la carte des essences avec les
  feux (EFFIS et Sentinel-2), les zones du radar Sentinel-1 (`nemetonsar`)
  confirmées ou non par Sentinel-2, et l'ICD de `nemeton` ; elle donne
  l'essence, l'événement et ses dates par pixel, en raster, polygones et
  tableaux. `aef_events_plot()` dessine la carte, `aef_nbr()` calcule le NBR
  d'une scène Sentinel-2. Étape `evenements` du lanceur (`s2=`, `radar=`,
  `icd=`). Réglée sur deux communes seulement : voir le README.
- Rapport des essences : il cite la BD Forêt v3 parmi les étiquettes, avertit
  que l'accord avec la V2 n'est pas indépendant quand elle sert d'a priori, et
  la légende de la carte n'est plus coupée.
- Zone d'applicabilité, d'après la méthode du paquet CAST (Meyer et Pebesma,
  2021) : `aef_applicability()` (indice de dissimilarité et seuil, chaque
  point comparé aux autres forêts) et `aef_applicability_map()` (indice,
  densité locale de points, dedans ou dehors). Le lanceur écrit
  `aoa_<année>_l93.tif` et `dissimilarite_<année>_l93.tif` (`aoa=oui`, par
  défaut) et le rapport donne la part de la carte dans le domaine. L'indice
  signale des pixels inhabituels, pas les erreurs : voir le README.
- BD Forêt v3 : `inst/scripts/reference_bdforet_v3.R` tire 82 691 points de
  peuplements purs dans les cinq départements diffusés par l'IGN (Dordogne,
  Hérault, Isère, Loiret, Haut-Rhin), avec leurs embeddings 2020 à 2024 et
  leur code V2. `v3=oui` du lanceur les ajoute au jeu national (par défaut
  quand les tables existent). Sept essences de plus : bouleau, saule, frêne,
  aulne, charme, cèdre, arbousier. Sur les 67
  zones de test, l'accord sur 21 essences passe de 79,9 % à 84,9 % avec les
  a priori ; aulne utilisable, frêne, charme et saule peu fiables.
  `reference_bdforet_v3_zones_test.R` prépare le jeu de contrôle : les 67
  zones du jeu de test bêta de juin 2026.
- A priori par code BD Forêt V2 du pixel : `aef_code_prior()` et argument
  `code_prior` de `aef_predict_species()` (`code_v2=oui` du lanceur) ;
  argument `neutral` de `aef_species_prior()` pour les essences absentes de la
  V2. Sur les 67 zones de test, en validation croisée, les deux a priori
  portent l'accord sur 14 essences de 85,0 % à 92,1 %.
- Contrôle de terrain : `aef_field_plan()` (placettes tirées par essence
  prédite et classe de confiance, espacées, au cœur de zones homogènes, avec
  leur poids ; GeoPackage, CSV et protocole prêts pour le terrain),
  `aef_field_accuracy()` (précision globale et par essence à partir du fichier
  rempli, estimateur stratifié) et étape `terrain` du lanceur.
- Plusieurs années d'AlphaEarth et réseaux de neurones, en option
  (`annees_modele=2020,...,2024` et `reseaux=3` du lanceur) :
  `aef_bind_years()` (embeddings de plusieurs années côte à côte), argument
  `networks` de `aef_species_model()` et `aef_rf_benchmark()` (réseaux en R
  pur, moyennés avec la forêt aléatoire), plusieurs années dans
  `aef_extract()`. Validation croisée nationale : précision équilibrée 0,795,
  précision globale 0,800. Sans ces options, rien ne change.
- Pondération par la fréquence locale des essences (`frequence=oui` du
  lanceur, par défaut) : `aef_species_prior()` (part de surface des
  peuplements purs de la BD Forêt à 10 km, puissance `alpha = 0.25`),
  argument `prior` de `aef_predict_species()`. Validation croisée nationale :
  précision équilibrée 0,680 → 0,706, surface juste 77 % → 84 %. Parcelles
  2024 : accord avec les peuplements purs de la BD Forêt 77 % → 89 %.

- LiDAR HD en option (`lidar=oui` du lanceur, désactivé par défaut) :
  `lidar_tiles()`, `lidar_download()`, `lidar_metrics()` (23 mesures du nuage
  dans une fenêtre de 20 m, lues par lidR, identiques à `lidar_nuage.py`),
  `aef_lidar_model()` (modèle empilé : probabilités AlphaEarth hors sac +
  mesures LiDAR), `aef_lidar_benchmark()`. Précision équilibrée 0,642 → 0,679
  sur 12 325 points (0,643 → 0,693 avec la pondération par la fréquence
  locale), mais rappel du chêne en baisse : recommandé pour les forêts
  résineuses ou mélangées.
  Rapport : part des pixels classés avec le LiDAR, dates de vol, validation.

- Jeu d'apprentissage national : `inst/scripts/reference_bdforet_nationale.R`
  (points BD Forêt V2 mono-essence dans 276 carrés de 10 km répartis dans les
  11 GRECO, carrés calés sur les blocs des tuiles AlphaEarth). Devient la
  source par défaut du lanceur (`source=national`, sans les classes « Autre … »
  sauf `fourre_tout=oui`) ; `aef_species_report(source = "national")`.
- Carte des essences en R (portage de `essences_alphaearth.py` : `entrainer`,
  `predire`, `produits`, et de `verifier_carte.py`) :
  `aef_merge_classes()`, `aef_species_model()`, `aef_dimension_importance()`,
  `aef_predict_species()`, `aef_read_species_map()`, `aef_species_products()`
  (cartes brute, de confiance et lissée, polygones, synthèse par parcelle,
  styles QGIS), `aef_check_species_map()` (BD Forêt, OSO, confiance). Sur une
  carte de la chaîne Python, produits et contrôles identiques.
- Rapports PDF sans LaTeX : Typst (celui de Quarto, ou un `typst` installé).
  `aef_species_report()` : portage de `rapport_pdf.py` (méthode, étiquettes,
  validation, dimensions, cartes, parcelles, contrôles, limites, fichiers).
- Fiches par UGF : `aef_ugf_sheets()`, portage de `rapport_ugf.py` (carte non
  lissée, orthophotos IGN couleurs naturelles et infrarouge, dates de vol du
  graphe de mosaïquage). Accès IGN : `ign_orthophoto()`, `ign_shooting_dates()`.
- Rapport des perturbations : `aef_disturbance_report()`, portage de la
  commande `rapport` de `perturbations_alphaearth.py` (bilan par paire, feux
  de référence, BDIFF, état de la forêt, cartes du score, fiches par tache).
- Coupes rases et feux (portage de `perturbations_alphaearth.py` : `zone`,
  `feux`, `bdiff`, `detecter`) : `aef_zone()`, `effis_fires()` (shapefile
  zippé, CRS forcé à WGS84, comme firexpovulnR), `bdiff_fires()` (export
  annuel de la BDIFF, localisation à la commune), `aef_disturbances()`
  (distance cosinus d'une année à l'autre, seuil robuste ou réglé sur un feu,
  taches nommées feu / coupe rase / autre changement, rattachement BDIFF).
  Sur Velars-sur-Ouche 2019-2021 : résultats identiques à la chaîne Python.
- BD Forêt V2 (portage des sous-commandes `bdforet` et `etiquettes`) :
  `bdforet_fetch()` (WFS de la Géoplateforme, dalles recoupées quand le
  serveur plafonne) et `bdforet_labels()` (points d'apprentissage dans les
  postes mono-essence, filtre OSO, blocs spatiaux pour la validation).
  `aef_extract()` accepte aussi des points.
- `aef_extract()` : embedding moyen par polygone, par blocs, sans mosaïque
  nationale.
- `pureforest_patches()` : patchs PureForest (IGN) avec leur essence, leur
  forêt et le découpage officiel.
- `aef_rf_benchmark()` : random forest direct et hiérarchique (feuillus /
  résineux puis essences), évalués sans partager de forêt entre apprentissage
  et test.
- `inst/scripts/reference_rf_pureforest.R` : la chaîne complète.

# alphaearthnemeton 2026.11.1 (2026-11-05)

Première version (spec 064 de `nemeton`, chantier A).

- `aef_fetch()` : embeddings AlphaEarth sur une emprise, par année, lus par
  fenêtre dans les COG publics, dé-quantifiés, reprojetés au plus proche
  voisin sur une grille de 10 m, mosaïqués, mis en cache (COG adressé par
  contenu).
- `aef_index()` : tuiles couvrant une emprise (index GeoPackage distant ou
  index en mémoire).
- `aef_dequantize()`, `aef_info()` (licence CC-BY 4.0 et attribution),
  `aef_cache_dir()`.
