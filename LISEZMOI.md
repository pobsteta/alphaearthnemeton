# Données de reprise : essences, BD Forêt v3

Branche de données, sans lien avec le code : à ne pas fusionner dans `main`.
Voir `data-raw/essences_suite/PASSATION.md` sur la branche `travail/essences-suite`.

- `v3b.gpkg` : polygones du jeu de test BD Forêt v3 de juin 2026 (IGN), lus par le
  WMS de la Géoplateforme, contours légèrement simplifiés.
- `v3_points.csv.gz` : 159 911 points tirés dans ces polygones, code v3 et code v2.
- `v3_<annee>.npz` : AlphaEarth 2020 à 2024 à ces points (tableau `e`, entiers
  bruts, 64 bandes, -128 = absent), dans l'ordre de `v3_points.csv.gz`.
- `reconstituer.py` : recrée les fichiers attendus par les scripts :
  `python3 reconstituer.py <essences_suite_national décompressé> <sortie>`

La partie nationale (`essences_suite_national.zip`) n'est pas ici : elle vient
d'un jeu volontairement absent du dépôt.

Sources : IGN, BD Forêt v3 (jeu de test) et v2. The AlphaEarth Foundations
Satellite Embedding dataset is produced by Google and Google DeepMind.
