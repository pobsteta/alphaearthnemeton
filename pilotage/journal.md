# Journal de alphaearthnemeton

> **Règle du sommier : on n'efface pas, on ajoute.**
> Chaque inscription est datée et signée (agent ou personne). Une correction est une
> nouvelle ligne qui renvoie à l'ancienne. Un hook refuse toute modification qui
> supprimerait ou réécrirait une inscription existante.
>
> Format : `AAAA-MM-JJ · auteur · mission · ce qui a été fait / décidé / bloqué`
>
> **Le carnet des écarts** (fiche n° 3), en une ligne marquée `écart` :
> `AAAA-MM-JJ · auteur · mission · écart · attendu : … · vu : … · vérifié : comment (ou « non ») · décision : …`
> La décision est l'une des trois : **garder** (vérifié : on adopte), **creuser** (prochain
> essai, daté), **abandonner** (vrai hasard : on le note).
> Règle : on ne sanctionne pas un écart signalé ; on regarde d'abord, on corrige ensuite,
> s'il le faut.
>
> **Les changements de cap** (fiche n° 13), en une ligne marquée `cap`, signée par qui l'a
> décidé : `AAAA-MM-JJ · auteur · mission · cap · ancien → nouveau · pourquoi : … · fait : …`
>
> **Les changements d'avis** (hors livre : skill `methode`, « Le doute »), en une ligne
> marquée `avis`, signée de celui qui a changé d'avis :
> `AAAA-MM-JJ · Pascal · mission · avis · avant : … · après : … · à cause de : contradicteur / contradicteur humain / terrain / autre`
> Changer d'avis sur un fait n'est pas une faute : c'est la preuve que la contradiction sert.
>
> **Le plafond atteint** (hors livre : « Le structurel d'abord »), en une ligne marquée `plafond` :
> `AAAA-MM-JJ · Claude (orchestrateur) · cycle N · plafond · en attente : n PR · plafond : p`
>
> **La délégation**, en une ligne marquée `délégation`, signée de Pascal :
> `AAAA-MM-JJ · Pascal · — · délégation · portée : … · jusqu'à : … · réservé : …`
> Chaque décision prise par délégation :
> `AAAA-MM-JJ · Claude (orchestrateur, par délégation) · mission · décidé : … · pourquoi : … · ce que Pascal peut défaire : …`

- 2026-12-29 · Claude (orchestrateur de nemetonplateforme) · — · méthode installée, sur la décision de Pascal (« Oui, fais entrer les deux projets et lance la 386 »). Restent à remplir avec Pascal : `docs/brief.md`, `pilotage/equipe.md`.
- 2026-12-29 · Claude (agent dev, par délégation) · 386 · décidé : modèle à 500 arbres gardé, seulement débarrassé de ce qui ne sert pas à prédire · pourquoi : réduire les arbres change la carte · ce que Pascal peut défaire : reconstruire avec moins d'arbres (`data-raw/modele_essences_national.R`)
- 2026-12-29 · Claude (agent dev, par délégation) · 386 · décidé : la BD Forêt V2 de l'emprise est une source facultative ; en panne, la carte sort sans masque forêt et le dit · pourquoi : seules les signatures et Sentinel-2 (et le modèle) arrêtent la carte · ce que Pascal peut défaire : la rendre obligatoire
- 2026-12-29 · Claude (agent dev, par délégation) · 386 · décidé : empreinte MD5 (R de base), modèle cherché dans la version installée puis dans la dernière publiée ; EFFIS redemandé chaque jour ou à chaque image nouvelle · pourquoi : pas de dépendance ajoutée, et un feu récent ne doit pas rester hors de la carte · ce que Pascal peut défaire : ces trois réglages dans `R/event_map.R`
- 2026-12-29 · Claude (agent dev, par délégation) · 386 (reprise 1) · décidé : sur une emprise sans forêt, `events` vaut `NULL` et « bdforet » porte le code `sans_foret` ; le modèle passe au format 2 (forêt compacte, converti sans réapprentissage) · pourquoi : une carte vide dite comme telle vaut mieux que des essences sur une lande ; le fichier n'est pas encore publié · ce que Pascal peut défaire : les deux
- 2026-12-29 · Pascal · version 2026.12.1 · « Oui » : publiée sans le modèle des essences, en attendant l'accord écrit de l'IGN sur la BD Forêt v3 des cinq départements pilotes. Fait par l'orchestrateur : numéro, NEWS et README, aucun code.
