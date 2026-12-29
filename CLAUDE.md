# alphaearthnemeton — consignes

Paquet R de la famille [nemeton](https://github.com/pobsteta/nemeton) : signatures annuelles
AlphaEarth à 10 m, carte des essences, coupes, feux et dépérissement. Il est lu par
`nemetonshiny`. Usage et chiffres : `README.md`.

## Méthode

Ce dépôt suit la méthode de l'Impératrice (plugin `imperatrice`), pilotée par l'orchestrateur de
nemetonplateforme. Missions dans `pilotage/missions/`, avancement dans `pilotage/kanban.md`,
mémoire dans `pilotage/journal.md` (ajout seul). Commande de tests : `.claude/test-command`.

## Règles

- Jamais de push direct sur `main` : tout passe par une PR. Pas de code sans tests.
- Entre deux versions, `DESCRIPTION` porte `….9000` et y reste ; une version stable fusionnée sur
  `main` publie toute seule (`.github/workflows/release.yml`).
- `data/` n'est pas versionné et ne se modifie pas sans l'accord de Pascal.
- Aucune clé ni adresse d'accès dans un texte, un journal ou une PR.
- La carte SUFOSAT publiée est réservée à un usage non commercial : l'argument `sufosat` reste
  facultatif, et aucune autre fonction n'en dépend.
- Dans les textes pour forestiers, dire « signature », pas « embedding ».
