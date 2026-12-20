# Ringo — Plan de développement

Remplaçant moderne, multiplateforme et écrit en Rust de [PDIndexer](https://github.com/seto77/PDIndexer)
(C# / WinForms, Windows uniquement, licence MIT), centré sur un usage : **ajuster les pics de
diagrammes de diffraction X synchrotron déjà intégrés, affiner la maille et en déduire la pression.**

> **Comment reprendre une session** : ouvrir ce fichier, lire **« Reste à faire »** (début du §3),
> prendre le premier point de la liste « À faire » (sauf demande contraire), le traiter sur sa
> branche, puis noter dans le *Journal* (en bas) ce qui a été fait et ce qui reste en suspens. Une tâche = une session de travail raisonnable (quelques heures), avec un
> livrable testable.

---

## 1. Périmètre

### Dans le périmètre
- **Données** : diffraction X synchrotron monochromatique, déjà intégrée en intensité en fonction
  de 2θ ou de d, au format `.xy` (pyFAI, Dioptas). La longueur d'onde λ est un paramètre du profil.
- **Affichage** : un ou plusieurs profils superposés, axe 2θ, d ou q, échelle linéaire ou log.
- **Cristaux** : maille, groupe d'espace, positions et intensités relatives des raies ; import CIF ;
  base intégrée centrée sur les étalons de pression et les milieux transmetteurs.
- **Ajustement** : pics pseudo-Voigt et Pearson VII (symétriques et asymétriques), décomposition de
  pics superposés, affinement de maille avec erreurs.
- **Pression** : **reportée à une version ultérieure** (décision 11). Prévu alors : équations d'état
  **isothermes** (BM3, BM4, Vinet, AP2, Keane) et étalons (Au, Pt, NaCl B1/B2, MgO, Ar, Re, Mo…)
  avec plusieurs références par étalon.
- **Séries** : analyse séquentielle d'une série de profils.
- **Interface** : egui/eframe, en anglais.

Le fond n'est pas soustrait du profil. L'ajustement de chaque pic inclut un **fond local**
(constant ou linéaire) dans sa fenêtre, comme dans PDIndexer : c'est une partie du modèle ajusté,
pas un traitement du profil.

### Hors périmètre pour l'instant (à garder en tête dans l'architecture)
- Neutrons, TOF, électrons, diffraction en dispersion d'énergie (EDX).
- Sources de laboratoire (raies Kα1/Kα2, retrait de Kα2, format Rigaku `.ras`).
- Prétraitement des profils : soustraction de fond, lissage, filtres, masques, normalisation,
  opérations entre profils, offset 2θ.
- Équations d'état thermiques (Mie-Grüneisen-Debye, tables P-V-T).
- Formats autres que `.xy` (`.chi`, texte générique, `.gsa`, `.pdi/.pdi2`).
- Automatisation (macros, CLI, module Python).
- Traduction de l'interface : elle est en anglais seulement.
- Affinement du décalage de zéro en 2θ : **exclu volontairement**, pas seulement reporté.
- Rietveld. L'ajustement **Le Bail** du profil complet existe depuis la version 1.1 (phase 10,
  décision 14) ; le mode pic par pic, comme dans PDIndexer, reste le mode par défaut.

### Améliorations visées par rapport à PDIndexer
- Linux et Windows (macOS possible plus tard), HiDPI, thème clair/sombre, interface épurée.
- Fichier projet qui conserve profils, cristaux, fits et réglages (reproductibilité).
- Annuler / rétablir.
- Base d'étalons EOS **éditable par l'utilisateur** (fichier TOML, avec DOI pour chaque référence).
- Propagation d'incertitude σ(a) → σ(V) → σ(P).
- Analyse séquentielle parallélisée et suivi en temps réel d'un dossier pendant une expérience.
- Export de figures vectorielles (SVG/PDF) de qualité publication.

---

## 2. Architecture proposée

Workspace Cargo avec un **cœur scientifique sans dépendance graphique**, testable seul :

```
ringo/
├── Cargo.toml                 # workspace
├── crates/
│   ├── ringo-core/         # profils, conversions d'axes, ajustement de pics, EOS
│   ├── ringo-cryst/        # maille, groupes d'espace, facteurs de structure, CIF
│   ├── ringo-io/           # lecteurs et écrivains de fichiers
│   └── ringo-app/          # interface graphique egui (binaire `ringo`)
├── data/                      # base cristaux, étalons EOS, facteurs de diffusion (TOML/JSON)
└── tests/data/                # fichiers d'exemple et valeurs de référence (golden tests)
```

Principes :
- **Le cœur ne connaît pas l'interface.** L'interface tient un `AppState` et appelle le cœur ; les
  calculs longs (séquentiel, fits multiples) tournent sur un thread de travail et renvoient leurs
  résultats par canal, sans figer l'interface.
- **Extensible sans tout casser** : l'axe et la source sont des `enum` (aujourd'hui `TwoTheta`, `D`,
  `Q` et `Synchrotron { λ }`), pour pouvoir ajouter TOF ou EDX plus tard sans refonte.
- **Données en fichiers déclaratifs** (`data/*.toml`) intégrées au binaire avec `include_str!`,
  surchargeables par l'utilisateur.
- **Validation numérique** : chaque fonction scientifique a des tests comparés à des valeurs publiées
  ou produites par PDIndexer sur les mêmes fichiers.

Briques envisagées :

| Besoin | Crate(s) |
|---|---|
| Interface | `eframe` / `egui` (décidé) |
| Graphiques interactifs | `egui_plot` (zoom, pan, glisser les raies) |
| Export de figures | `plotters` (SVG / PNG), éventuellement PDF |
| Dialogues de fichiers | `rfd` |
| Algèbre linéaire | `nalgebra` |
| Moindres carrés non linéaires | `levenberg-marquardt` (sur nalgebra) ou implémentation maison |
| Parallélisme | `rayon` |
| Sérialisation | `serde`, `serde_json`, `toml` |
| Cristallographie (groupes d'espace, CIF) | `phasesmith-crystallography` + `phasesmith-io` (décision T3.0) |
| Parsing (en-têtes `.xy`) | écriture à la main |
| Surveillance de dossier | `notify` |
| Erreurs / journaux | `thiserror`, `anyhow`, `tracing` |
| Tests | `approx`, `insta` (snapshots), `proptest` |

---

## 3. Feuille de route

### Reste à faire

État : version **1.2.0** publiée (pic par pic, séries, projets, Le Bail multiphase, export JSON du Le Bail). Les phases
ci-dessous (0 à 10) sont l'historique ; tout ce qui reste ouvert est ici.

**À faire** (dans l'ordre proposé ; chaque point = une branche et une pull request)
1. **Réajustement raie par raie après un Le Bail.** Partir du modèle Le Bail (fond, raies voisines
   et largeurs fixés) et réajuster la position de chaque raie : 2θ observé, σ et a(hkl) par raie.
   La dispersion entre raies donne une incertitude réaliste sur la maille et montre les
   distorsions non hydrostatiques ; rendrait utile un export CSV des raies. Environ une session.
2. **Phase Finder.** Chercher dans la base les phases compatibles avec les pics observés.
3. **Indexation de mailles inconnues** (type CellFinder/DICVOL). Complexe : à évaluer avant de
   s'engager.

**En attente d'une décision de l'utilisateur**
4. **Référence GSAS-II pour le Le Bail.** Affiner `gold_dioptas.xy` dans GSAS-II avec le même
   modèle que Ringo et consigner les valeurs dans `tests/data/REFERENCE.md`. Demande d'installer
   pixi (`~/.pixi`) et GSAS-II (`~/gsas2`) : pas encore approuvé. Non bloquant (moteur validé par
   les tests synthétiques et le scan 15). Autre piste : données publiques du tutoriel Le Bail de
   GSAS-II (saccharose, APS 11-BM, Rwp final ≈ 5,2 %, modèle différent).

**Reporté** (seulement à la demande de l'utilisateur, décisions du 2026-12-18)
- **Export de figures** : SVG/PNG (PDF si possible), copie dans le presse-papiers.
- **Équations d'état et pression** (décision 11) :
  - modèles BM3, BM4, Vinet, AP2, Keane ; P(V) et inversion V(P) ;
  - base d'étalons `data/eos.toml` (Au, Pt, NaCl B1/B2, MgO, Ar, Re, Mo, Pb, hBN, Ne…, isotherme
    300 K, plusieurs références avec DOI) ; validation sur les tableaux publiés et P = 16.033 GPa
    (Au, Fratanduono21) pour le cas de `REFERENCE.md` ;
  - propagation σ(V) → σ(P) ;
  - panneau lié au cristal : P en direct quand on règle ou ajuste les raies, références côte à côte.
- **Extensions du Le Bail** : sur une série de profils ; asymétrie, modèle TCH, élargissements
  anisotropes ; fond par points ; contraintes entre phases.

**Abandonné** : suivi en temps réel d'un dossier ; palette de commandes ; export CSV des raies
Le Bail sans réajustement ; Rietveld (hors périmètre) ; décalage de zéro en 2θ (exclu).

Légende des phases : **Livrable** = ce qui doit exister à la fin ; **Validation** = comment on
sait que c'est fini.

### Phase 0 — Fondations
- [x] **T0.1 Workspace et outillage.** Convertir le squelette en workspace (`crates/*`), édition
  2024, `rustfmt.toml`, lints clippy, fichier `LICENSE` (MIT, avec mention de PDIndexer si on en
  reprend des données ou algorithmes), CI GitHub Actions dans le dépôt privé (fmt + clippy + tests
  sur Linux et Windows).
  *Validation* : `cargo test --workspace` vert en CI.
- [x] **T0.2 Corpus de test.** Rassembler des profils synchrotron réels (`.xy` de pyFAI et de
  Dioptas, en 2θ et en d), des CIF
  (Au, Pt, NaCl, MgO, Re…), et relever dans PDIndexer les valeurs de référence (positions de raies,
  maille affinée, pression) pour 3 ou 4 cas types.
  *Livrable* : `tests/data/` + `tests/data/REFERENCE.md`.
- [x] **T0.3 CLAUDE.md.** Conventions du projet (unités internes, nommage, règles de test, interface
  en anglais, jamais de décalage de zéro 2θ) pour les sessions suivantes.

### Phase 1 — Modèle de données et entrées/sorties
- [x] **T1.1 Modèle `Profile`.** x, y, σ optionnel (gardé si le fichier le fournit, non utilisé
  par défaut) ; axe d'origine (2θ, d ou q) ; λ optionnelle ; nom, chemin, métadonnées.
  Invariants vérifiés à la construction ; `window()` découpe une fenêtre de fit.
- [x] **T1.2 Conversions d'axes.** 2θ ↔ d ↔ q à λ donnée (module `axis`, `Profile::positions_on`).
  *Validation* : tests aller-retour et `proptest`, positions calculées de PDIndexer pour Au.
- [x] **T1.3 Lecteur `.xy`.** En-têtes pyFAI et Dioptas (λ, unité d'axe 2θ/d/q), tolérant aux
  variantes (commentaires `#`, séparateurs espaces ou tabulations, colonne d'erreur optionnelle).
  Écrivain CSV pour les résultats.
  *Validation* : lecture de tous les fichiers du corpus, vérifiée par assertions explicites
  (nombre de points, premières et dernières valeurs, λ, axe, métadonnées) plutôt que par
  snapshots `insta`.

### Phase 2 — Interface minimale (MVP visible tôt)
- [x] **T2.1 Squelette de l'application.** Fenêtre eframe, textes en anglais : barre d'outils, panneau gauche (liste de
  profils), zone centrale (graphique), panneau droit (inspecteur), barre d'état. Thèmes clair et sombre.
- [x] **T2.2 Graphique.** Affichage multi-profils avec décalage vertical, couleurs automatiques,
  zoom/pan, échelle log, changement d'axe 2θ / d / q en direct, curseur avec lecture des trois valeurs.
- [x] **T2.3 Chargement.** Ouvrir (rfd), glisser-déposer, petit dialogue de saisie de λ et de l'unité
  d'axe quand le fichier ne les contient pas, réutilisation des réglages sur plusieurs fichiers.
- [x] **T2.4 Préférences.** Persistance (fichiers récents, dernière λ, thème) avec `eframe::Storage`.

> **Priorités (2026-12-17)** : le cœur de l'application est l'**ajustement d'une maille** sur un
> profil, avec un **passage rapide d'une structure à l'autre** et un **réglage manuel des paramètres
> de maille** pour placer le premier essai (first guess). Les équations d'état passent après.

### Phase 3 — Cristallographie et réglage manuel de la maille
- [x] **T3.0 Choix de la bibliothèque.** Évaluation de `moyo` et de PhaseSmith (C. Prescher, auteur
  de Dioptas) sur un prototype hors dépôt : positions des 10 raies de Au identiques à PDIndexer,
  multiplicités justes, NaCl (111 faible), Re (001 éteinte), extinctions P2₁/c et Ia-3d correctes,
  symboles « Fm-3m », « P63/mmc », « P 1 21/c 1 », « R-3m:H »… reconnus, nombre de paramètres de maille
  libres fourni. Décision (n° 5 du §4) : **`phasesmith-crystallography` (calculs) + `phasesmith-io`
  (lecteur CIF, recherche des groupes, table `moyo`)**.
- [x] **T3.1 Maille et groupes d'espace dans `ringo-cryst`.** Façade sur
  `phasesmith-crystallography` (`UnitCell`, `SpaceGroup`) : maille, volume, d(hkl) ; **paramètres libres
  selon le système** (contraintes métriques du groupe : cubique a ; hexagonal a, c ; monoclinique
  a, b, c, β…) ; recherche du groupe par numéro, symbole Hermann-Mauguin court ou complet (avec ou
  sans espaces, choix d'origine `:1`/`:2`, axes `H`/`R`) ou symbole de Hall, via `phasesmith-io`.
  *Validation* : les cas du prototype T3.0 deviennent des tests.
- [x] **T3.2 Réflexions.** Génération dans une plage 2θ/d (extinctions, multiplicités, familles
  confondues comme 511/333), indices affichés sous forme lisible (111 plutôt que 1 -1 -1).
  *Validation* : positions « Calculated X » de PDIndexer pour Au.
- [x] **T3.3 Intensités X.** Facteurs de diffusion Waasmaier-Kirfel et facteur de structure de
  `phasesmith-crystallography` ; ajoutés par nous : facteur de Lorentz, polarisation (optionnelle :
  souvent déjà corrigée à l'intégration), Debye-Waller isotrope → intensités relatives.
  *Validation* : comparaison avec PDIndexer ou VESTA sur 3 structures.
- [x] **T3.4 CIF et base.** Lecture CIF par `phasesmith-io` (mode permissif ; ses diagnostics sont
  montrés à l'utilisateur), conversion vers nos types ; le groupe peut n'être donné que par son
  symbole, comme dans `tests/data/cif/Au.cif`. Export CIF (écrit par nous).
  Base intégrée en TOML : étalons de pression, milieux transmetteurs (Ne, Ar, He, NaCl, KCl…),
  étalons de calibration (CeO₂, LaB6, Si).
- [x] **T3.5 Interface cristaux : passer vite d'une structure à l'autre.** Liste des cristaux avec
  case d'affichage et couleur ; plusieurs cristaux superposés au profil ; un **cristal actif** (celui
  qu'on règle et qu'on ajuste) changé en un clic ou au clavier (↑/↓) ; recherche par nom ou formule ;
  liste de travail de la session distincte de la base ; import CIF par glisser-déposer dans la
  liste ; éditeur de structure. Barres de raies (hkl, intensité relative) superposées au profil.
- [x] **T3.6 Réglage manuel de la maille (first guess).**
  - Champs pour les seuls paramètres libres du système cristallin, modifiables au clavier, à la
    molette et par flèches, avec un pas fin ou grossier (touche de modification).
  - **Glisser une raie** sur le graphique : dilatation isotrope par défaut ; avec une touche de
    modification, seul le paramètre choisi bouge (ex. c pour faire glisser une 00l).
  - Curseur global de compression (facteur d'échelle ou V/V0).
  - Retour à la maille de référence (CIF / ambiante) et à la dernière maille ajustée.
  - Raies et volume mis à jour en direct, sans latence perceptible.
  *Validation* : en partant de Au à 4.0782 Å, amener les raies sur les pics de `gold_dioptas.xy`
  (a ≈ 3.977 Å) en quelques secondes, à la souris comme au clavier.

### Phase 4 — Ajustement de pics et affinement de maille (cœur de l'application)
- [x] **T4.1 Fonctions de profil.** pseudo-Voigt et Pearson VII, symétriques et asymétriques (split),
  dérivées analytiques ; fond local constant ou linéaire.
- [x] **T4.2 Solveur.** Levenberg-Marquardt avec bornes (0 ≤ η ≤ 1, FWHM > 0), pondération,
  matrice de covariance.
- [x] **T4.3 Ajustement de pics.** Pic isolé dans une fenêtre de recherche (« Search Range ») autour
  de la raie calculée à partir de la maille courante (le first guess de T3.6) ; décomposition de pics
  superposés (au sein d'une phase et entre phases).
  *Validation* : pics synthétiques avec bruit de Poisson (paramètres retrouvés dans les barres
  d'erreur) et comparaison avec le fit PDIndexer de `gold_dioptas.xy` (`tests/data/REFERENCE.md`).
- [x] **T4.4 Affinement de maille.** Moindres carrés sur les d observés avec contraintes du système
  cristallin, erreurs sur a, b, c, α, β, γ, V ; cas sous-déterminés gérés proprement.
  Par défaut, **même algorithme que PDIndexer** : moindres carrés sur 1/d², poids 1/sin²(2θ),
  erreurs × χ² réduit ; en option, poids 1/σ² des positions ajustées.
  *Validation* : a = 3.976715 ± 0.000644 Å et V = 62.888799 ± 0.030573 Å³ à partir des positions du
  CSV PDIndexer.
  **Pas de décalage de zéro en 2θ** : sur des données haute pression, ce paramètre est corrélé à la
  maille et fausserait la pression. La 2θ vient de la calibration de l'intégration et n'est jamais
  affinée par Ringo.
- [x] **T4.5 Interface.** Tableau des raies (hkl, calc, obs, FWHM, intensité, poids, résidu, case à
  cocher pour inclure ou exclure une raie), lancement du fit en un raccourci, courbe ajustée et
  résidu superposés, « appliquer la maille au cristal », export CSV et presse-papiers.

### Phase 5 — Analyse séquentielle
- [x] **T5.1 Moteur de lots.** Applique les fits à une série de profils (le résultat n initialise
  n+1), parallélisé quand c'est possible, annulable, avec progression.
- [x] **T5.2 Interface.** Vue série (carte 2D intensité vs indice, courbes a, V, FWHM vs indice ;
  P quand la phase 7 existera), export CSV.
- ~~**T5.3 Suivi en temps réel.**~~ **Abandonnée** (décision de l'utilisateur, 2026-12-17 : inutile pour un outil de post-traitement). Surveillance d'un dossier (`notify`), chargement et analyse
  automatiques des nouveaux fichiers.

### Phase 6 — Projet, export et finitions
- [x] **T6.1 Fichier projet** `.ringo` (JSON compressé) : profils, cristaux, mailles, fits.
- ~~**T6.2 Export de figures**~~ **Reportée à une version ultérieure** (décision de
  l'utilisateur, 2026-12-18). SVG/PNG (PDF si possible), copie dans le presse-papiers.
- [x] **T6.3 Annuler/rétablir**, raccourcis clavier, alerte des modifications non enregistrées.
  Palette de commandes abandonnée (décision de l'utilisateur, 2026-12-18 : peu utile avec si peu
  de menus).
- [x] **T6.4 Aide intégrée** (infobulles, page d'aide) en anglais.

### Phase 8 — Fonctions avancées
Phase Finder et indexation de mailles inconnues : voir « Reste à faire ». Le Bail a été fait en
phase 10 (décision 14) ; Rietveld reste hors périmètre.

### Phase 9 — Distribution
- [x] **T9.1** Paquets : AppImage (Linux) et exécutable Windows autonome, construits et publiés
  par GitHub Actions (`release.yml`) à chaque version mineure ou majeure (décision 12). Pas
  d'installateur MSI/NSIS ni de `cargo-dist` : un seul fichier par plateforme suffit.
- [x] **T9.2** Documentation utilisateur : guide en Markdown (`docs/user-guide.md`) et README.
  Pas de mdBook ni de guide de migration depuis PDIndexer (décision de l'utilisateur,
  2026-12-18 : documentation sobre, peu de références à PDIndexer).

### Phase 10 — Ajustement Le Bail (version 1.1)

Objectif (décision 14) : un **vrai ajustement Le Bail, multiphase**, avec une interface nettement
plus simple que FullProf ou GSAS-II. L'utilisateur choisit les phases et clique sur « Refine » ; une
stratégie par étapes, automatique, libère les paramètres dans le bon ordre. Les réglages fins
restent accessibles, mais repliés.

**Modèle.** Sur un profil, dans une plage 2θ choisie (hors zones exclues) :

y_calc(2θ) = B(2θ) + Σ_phases Σ_raies I_k · Ω(2θ − 2θ_k ; H_k, η_k)

- 2θ_k calculée depuis la maille de la phase et λ du profil (`ReflectionLine` : les raies de même
  d forment une seule raie, d'intensité unique). **Aucun décalage de zéro**, ni déplacement
  d'échantillon : la 2θ vient de la calibration.
- Ω : pseudo-Voigt normalisée en aire (celle de `ringo-core::peak`).
- Largeur par phase, loi de Caglioti : H² = U tan²θ + V tanθ + W ; mélange η = η₀ + η₁·2θ.
- Fond B commun à tout le profil : polynôme de Tchebychev d'ordre N (6 par défaut) sur la plage.
- I_k : intensités extraites par la boucle de Le Bail, pas affinées par moindres carrés :
  I_k ← Σᵢ I_k Ω_ik (y_obs,i − B_i) / (y_calc,i − B_i).
- Poids : 1/σ² si le fichier donne des incertitudes, sinon 1/y_obs (borné), uniforme en option.
  Erreurs recalées par le χ² réduit, comme pour les fits de pics.
- Paramètres affinés par Levenberg-Marquardt (`ringo-core::fit`), intensités fixées pendant
  chaque passe : paramètres libres de chaque maille (contraintes du système), U, V, W, η₀, η₁ par
  phase, coefficients du fond. Jacobien analytique : dérivées de d déjà fournies par
  `Reflection::d_spacing_derivatives`, puis ∂2θ/∂d et gradients de la pseudo-Voigt.
- Un pic n'est calculé que sur ±N·H autour de 2θ_k (performance).

**Stratégie automatique** (le bouton « Refine ») : (1) fond + intensités ; (2) + mailles ;
(3) + W ; (4) + U, V, η₀ ; (5) tout ensemble jusqu'à stabilité de Rwp. Départ : maille actuelle du
cristal (réglée à la main ou affinée pic par pic), largeur initiale tirée des fits de pics s'il y en
a, sinon du réglage « Initial FWHM » ; intensités de départ calculées depuis la structure si elle
est connue, égales sinon. Le panneau « Advanced » permet de fixer ou libérer chaque paramètre et de
changer le nombre de cycles.

**Résultats.** Rwp, Rp, Rexp, χ², facteur de corrélation k ; par phase : maille ± k·σ, V,
plage de FWHM et η (pas de table ni d'export CSV des raies, décision de l'utilisateur : les
positions se déduisent de la maille, seules les largeurs s'y ajouteraient). « Apply to crystal » copie la maille dans le cristal
(annulable), comme en mode pic par pic.

**Interface.**
- Interrupteur **« Peaks | Le Bail »** à droite de la barre d'outils. Le mode est enregistré dans
  le projet. Les fits de pics et les résultats Le Bail coexistent : chaque mode n'affiche que les
  siens.
- Panneau du bas en mode Le Bail : bouton Refine (Ctrl+F), profil, plage, ordre du fond, poids ;
  liste des phases (cristaux cochés) avec, pour chacune, « inclure », « maille », « largeurs » ;
  section « Advanced » repliée ; ligne de résultats (Rwp, χ², état).
- Graphique : courbe calculée, fond, courbe de différence sous le profil, barres des raies par
  phase (couleur du cristal), zones exclues grisées (glisser avec une touche pour en créer).
- Calcul hors du thread de l'interface, avec progression et bouton d'arrêt.

**Tâches.**
- [x] **T10.1 Modèle** (`ringo-cryst/src/lebail.rs`, fond de Tchebychev dans `ringo-core`) :
  profil calculé et jacobien analytique pour plusieurs phases. Tests : jacobien contre différences
  finies ; profil synthétique de référence.
- [x] **T10.2 Moteur** : boucle de Le Bail alternée avec Levenberg-Marquardt, stratégie par étapes,
  critères d'arrêt, incertitudes, indicateurs R. Tests : profils synthétiques bruités (cubique une
  phase ; deux phases avec recouvrements ; hexagonal ou orthorhombique) dont on retrouve les
  paramètres dans leurs σ ; or du corpus (`gold_dioptas.xy`) dont la maille doit concorder avec la
  maille affinée pic par pic. Référence GSAS-II/FullProf si l'utilisateur en fournit une.
- **T10.2b Référence GSAS-II** : voir « Reste à faire » (en attente).
- [x] **T10.3 Interface** : interrupteur de mode, panneau Le Bail, tâche de fond, résultats,
  courbes calculée et de différence, barres des phases. Tests kittest : basculer, affiner,
  appliquer la maille.
- [x] **T10.4 Compléments** : plage 2θ de l'ajustement (demande de l'utilisateur : le fond est
  souvent mauvais sur tout le profil), zones exclues, enregistrement dans le projet (champs
  optionnels : les projets 1.0 s'ouvrent toujours), annulation. Export CSV des raies abandonné
  (décision de l'utilisateur, 2026-12-19 : sans réajustement individuel, il ne donne que ce que la
  maille et la structure donnent déjà).
- [x] **T10.5 Diffusion** : aide intégrée, guide, README, CI Windows, version **1.1.0**.

Estimation : T10.1 + T10.2 ≈ 2 sessions, T10.3 ≈ 1 à 1,5, T10.4 + T10.5 ≈ 1.

**Poids par défaut** : 1/y_obs (confirmé par l'utilisateur, 2026-12-19). Extensions et
référence externe : voir « Reste à faire ».

**Premier outil utile au laboratoire** = phases 0 → 4 : charger un `.xy`, choisir une ou plusieurs
structures, caler la maille à la main, ajuster les raies et affiner la maille avec ses erreurs.

---

## 4. Décisions

| # | Sujet | Décision (2026-12-17) |
|---|---|---|
| 1 | Bibliothèque d'interface | **egui/eframe**. Tauri + React (choix de Dioptas) reste possible plus tard : le cœur est indépendant de l'interface |
| 2 | Plateformes | **Linux + Windows** |
| 3 | Formats d'entrée | **`.xy`** (pyFAI / Dioptas) uniquement |
| 4 | Automatisation | **Aucune** pour l'instant |
| 5 | Groupes d'espace | **`phasesmith-crystallography`** (calculs : opérations, extinctions, multiplicités, facteurs de structure, facteurs de diffusion X) **+ `phasesmith-io`** (lecteur CIF, recherche des groupes par symbole, table des 230 groupes via `moyo` 0.15). Mesuré : +4 bibliothèques seulement par rapport à `phasesmith-crystallography` + `moyo`, aucune dépendance tierce de plus, même temps de compilation ; évite d'écrire un lecteur CIF et la recherche de symboles. `moyo` 0.15 est aussi déclaré en direct, à la même version que celle de `phasesmith-io` (pas de doublon), seulement pour lire dans sa table les symboles propres à chaque réglage (PhaseSmith donne « P 21/c » même pour « P 1 1 21/b »). Versions fixées exactement (`=x.y.z`), mises à jour délibérées ; tout passe par `ringo-cryst`, seul endroit à adapter si PhaseSmith (jeune, v0.9) change. Repli possible : `moyo` + code maison derrière la même façade |
| 6 | Langue de l'interface | **Anglais** |
| 7 | Licence | **MIT** |
| 8 | Diffusion du code | **Dépôt public** depuis le 2026-12-19 (privé auparavant), historique et données de test compris |
| 9 | Pondération des fits | **Poids uniformes** dans chaque fenêtre, erreurs recalées par le χ² réduit. Les intensités pyFAI/Dioptas sont normalisées, pas des comptages, et peuvent être négatives : pas de σ = √I. Une colonne σ fournie par un fichier est conservée pour un usage optionnel futur |
| 10 | Fichier projet | **Données des profils incluses** dans le `.ringo` (comme les `.pdi` de PDIndexer) : le projet s'ouvre même si les `.xy` ont bougé ; le chemin d'origine est gardé pour information. Les fits sont stockés comme **résultats** (paramètres et erreurs), pas relancés à l'ouverture ; courbes et affinement de maille, entièrement déterminés par les fits, sont recalculés. JSON gzip, format versionné (une version plus récente est refusée) |
| 11 | Pression | **Phase 7 (équations d'état, étalons, σ(P), panneau de pression) reportée** à une version ultérieure (décision de l'utilisateur, 2026-12-18) : pas nécessaire pour l'usage actuel. Son contenu est gardé dans « Reste à faire », partie « Reporté » (§3). La règle « jamais de décalage de zéro en 2θ » reste, pour la justesse des mailles |
| 12 | Versions publiées | **1.0.0** le 2026-12-19. Version unique dans `[workspace.package]` du `Cargo.toml` racine. Une **version mineure ou majeure** (tag `vX.Y.0`) construit et publie sur la page Releases une AppImage Linux (compilée sous AlmaLinux 8, glibc ≥ 2.28) et un `.exe` Windows autonome (runtime C statique, sans console) ; une version corrective (`vX.Y.Z`, Z > 0) ne publie rien. Le tag doit correspondre à la version du `Cargo.toml`. Icône : `crates/ringo-app/assets/` (fenêtre, `.exe`, AppImage). Exécutables non signés |
| 13 | Nom | **Ringo** (décision de l'utilisateur, 2026-12-19, avant la 1.0) |
| 14 | Le Bail | **Mode Le Bail multiphase** pour la 1.1 (décision de l'utilisateur, 2026-12-19), sur la branche `le-bail`. Interface simple (plus que FullProf) : interrupteur « Peaks / Le Bail », stratégie d'affinement automatique par étapes, réglages fins repliés. Première version : un profil à la fois, pseudo-Voigt avec largeur de Caglioti, fond de Tchebychev, pas de décalage de zéro. Le mode pic par pic reste le défaut. Plan : phase 10 |

Autres décisions de périmètre : X synchrotron uniquement ; pas de prétraitement ni de soustraction
de fond ; fits pic par pic comme PDIndexer ; **jamais de décalage de zéro en 2θ** ; EOS isothermes ;
Le Bail en 1.1 (décision 14), Rietveld hors périmètre.

---

## 5. Journal des sessions

| Date | Tâches | Notes / reste à faire |
|---|---|---|
| 2026-12-17 | Plan initial, puis recentrage | Périmètre réduit à : X synchrotron intégré (2θ ou d), pas de prétraitement, pas de fond soustrait, EOS isothermes. Fits pic par pic comme PDIndexer, jamais de décalage de zéro 2θ. Le Bail/Rietveld : peut-être plus tard. QCM répondu (voir §4). Prochaine tâche : T0.1 |
| 2026-12-17 | T0.1 | Workspace à 4 crates, lints, rustfmt, LICENSE MIT, CI GitHub Actions (Linux + Windows). Rust 1.100.1 installé via rustup. fmt, clippy et tests verts en local et en CI (Linux + Windows, ~45 s par passage). Le jeton `gh` a reçu l'autorisation `workflow`. Prochaine tâche : T0.2 (corpus de test : fichiers `.xy` réels et valeurs de référence PDIndexer) |
| 2026-12-17 | T0.2 | Corpus Au comprimé (λ = 0.3738 Å) : `.xy` Dioptas et pyFAI (2θ, d), `Au.cif`, fit PDIndexer sur `gold_dioptas.xy` (a = 3.976715 ± 0.000644 Å, P = 16.033 GPa, Fratanduono21). Algorithme d'affinement PDIndexer reproduit exactement (moindres carrés sur 1/d², poids 1/sin²2θ, erreur × χ² réduit). `gold_pyFAI_d.xy` inexploitable pour un fit (pas de 2.7 Å en d). Détails : `tests/data/REFERENCE.md`. Prochaine tâche : T0.3 (CLAUDE.md) |
| 2026-12-17 | T0.3 + replanification | `CLAUDE.md` (langues, règles métier, unités, architecture, tests, commandes). Priorités revues avec l'utilisateur : fit de maille, passage rapide entre structures et réglage manuel de la maille d'abord (nouvelle tâche T3.6) ; EOS repoussées en phase 7 (priorité basse), séquentiel et projet avancés en phases 5 et 6. Prochaine tâche : T1.1 (modèle `Profile`) |
| 2026-12-17 | T1.1 | Type `Profile` dans `ringo-core` (module `profile`) : colonnes x/y/σ, axe `TwoTheta`/`DSpacing`/`Q`, λ en Å optionnelle, nom, chemin, métadonnées ordonnées ; erreurs typées `ProfileError` (thiserror) ; positions strictement croissantes (entrée décroissante inversée) ; 12 tests. Décision 9 (pondération uniforme). Prochaine tâche : T1.2 (conversions d'axes) |
| 2026-12-17 | T1.2 | Module `axis` de `ringo-core` : fonctions 2θ↔d↔q (renvoient `None` hors domaine, ou si d < λ/2), `convert()` avec erreurs typées `AxisError` (λ manquante, hors domaine, inatteignable), `Profile::positions_on(axe)`. 2θ = 0 désormais refusé dans `Profile`. Tests : valeurs connues, colonne « Calculated X » de PDIndexer (Au, 1e-5°), 4 propriétés `proptest`. 21 tests dans core. Prochaine tâche : T1.3 (lecteur `.xy`) |
| 2026-12-17 | T1.3 | `ringo-io` : module `xy` (`read_xy`, `read_xy_data`, `parse_xy`, type `XyData` pour demander axe ou λ à l'utilisateur quand l'en-tête ne les donne pas). Unités 2th_deg/2th_rad/d_A/d_nm/q_A^-1/q_nm^-1 converties ; λ lue chez Dioptas (`wavelength_m`), dans le bloc PONI JSON de pyFAI, ou `Wavelength: x [m/nm/Å]`, convertie en Å ; séparateurs espace, tabulation, virgule, point-virgule ; CRLF et BOM ; lignes NaN ignorées et comptées ; colonne σ invalide ignorée avec avertissement. Module `csv` : `write_csv` (RFC 4180) et `write_profile_csv` (axe au choix, nombres exacts). 10 tests dont les 3 fichiers du corpus. Phase 1 terminée. Prochaine tâche : T2.1 (squelette eframe) |
| 2026-12-17 | T2.1 | Fenêtre eframe 0.38 (`app.rs`) : menus File/View/Help (Quit Ctrl+Q, panneaux masquables, thème clair/sombre/système), barre d'outils (choix d'axe, sans effet avant T2.2), liste des profils, inspecteur (nom, axe, λ, points, plage, σ, chemin), zone centrale réservée au graphique, barre d'état (messages, erreurs en rouge). Fichiers `.xy` passés en ligne de commande chargés au démarrage. MSRV relevée à 1.95 (exigée par eframe 0.38). Tests hors écran de la mise en page ; rendu PNG clair/sombre par `egui_kittest` (test ignoré, à lancer à la main, voir `CLAUDE.md`). Prochaine tâche : T2.2 (graphique) |
| 2026-12-17 | T2.2 | Module `plot.rs` (egui_plot 0.39) : profils superposés, palette de 8 couleurs (pastille dans la liste), case de visibilité par profil, profil sélectionné en trait épais ; décalage vertical (fraction du max en linéaire, décades en log) ; échelle log (intensités ≤ 0 ramenées à 1e-5 × max) ; axe 2θ/d/q en direct avec recadrage ; en d, vue initiale limitée à d ≤ 10 Å (les points proches de 2θ = 0 donnent des d énormes) ; ligne sous le graphique : 2θ, d, q et I au curseur (λ du profil sélectionné) ; profils sans λ signalés au lieu d'être tracés. Zoom/pan : ceux d'egui_plot (molette + Ctrl, glisser, double-clic pour recadrer). Prochaine tâche : T2.3 (chargement : dialogue, glisser-déposer, λ/axe manquants) |
| 2026-12-17 | T2.3 | Module `loading.rs` : File ▸ Open… (Ctrl+O) par `rfd` (portail XDG sous Linux, pas de GTK) sur un thread à part, filtre `.xy`, ouverture dans le dossier du dernier fichier ; glisser-déposer avec voile « Drop .xy files » ; fenêtre modale « Missing information » pour les fichiers sans axe et/ou sans λ (λ en Å ou en keV, conversion automatique au changement d'unité, champ vide = λ inconnue, dernière λ pré-remplie, « Use for the N other files », Skip / Cancel) ; avertissement si l'échantillonnage en d est trop grossier (Δd/d > 1 % au plus petit d, cas de `gold_pyFAI_d.xy`) ; barre d'état avec niveaux info / avertissement / erreur. `ringo-core` : conversions énergie ↔ λ (hc = 12.39842 keV·Å). Non testé à la main : le vrai dialogue de fichiers et le glisser-déposer (seuls les chemins de code le sont). Prochaine tâche : T2.4 (préférences persistantes) |
| 2026-12-17 | CI allégée | À la demande de l'utilisateur : la CI ne tourne plus que sous Linux à chaque push sur `main` touchant le code (format, clippy, tests en un seul job, ~1,5 min) ; les `.md` seuls ne la déclenchent pas ; un push plus récent annule le précédent. Windows seulement à la demande (`gh workflow run ci.yml`) et sur les tags `v*`. |
| 2026-12-17 | T2.4 | Module `prefs.rs` + feature `persistence` d'eframe : fichiers récents (10, menu File ▸ Open Recent, fichiers absents grisés, « Clear list »), dossier du dernier fichier, dernière λ et unité Å/keV, axe par défaut du dialogue, axe et échelle log du graphique, panneaux affichés. eframe garde déjà taille/position de fenêtre et thème. Fichier : `~/.local/share/ringo/` (Linux), `%APPDATA%\ringo\data` (Windows). Champs manquants ou inconnus → valeurs par défaut. Les profils ne sont pas rouverts (ce sera le rôle du fichier projet, phase 6). **Phase 2 terminée.** Prochaine tâche : T3.0 (choix de la bibliothèque de cristallographie) |
| 2026-12-17 | Retours sur la phase 2 | Essai par l'utilisateur. (1) Glisser-déposer inopérant sous Wayland : winit 0.30 ne le gère pas ; sous Linux, Ringo passe par X11/XWayland (variable `RINGO_WAYLAND=1` pour le Wayland natif, sans glisser-déposer). (2) Souris du graphique comme Dioptas : glisser gauche = zoom rectangle, clic droit = dézoom ×2, double-clic droit (ou gauche) = vue complète, molette = zoom, glisser molette = déplacement. (3) Dézoom et déplacement bornés à la boîte des courbes visibles (+5 %). |
| 2026-12-17 | T3.0 | Prototype hors dépôt (Au, NaCl, Re, P2₁/c, Ia-3d, 14 symboles). PhaseSmith correct sur tous les cas (positions Au = PDIndexer). Choix de l'utilisateur : option B en ne prenant que le nécessaire ; après mesure (+4 bibliothèques, pas de dépendance tierce de plus, même temps de compilation), `phasesmith-crystallography` + `phasesmith-io`, qui évite d'écrire le lecteur CIF et la recherche de symboles. Tâches T3.1–T3.4 réécrites en conséquence. Prochaine tâche : T3.1 |
| 2026-12-17 | T3.1 | Façade `ringo-cryst` : `UnitCell` validée (volume, d(hkl)) ; `SpaceGroup` par numéro, symbole H-M court ou complet, qualificatif `:1`/`:2`/`:H`/`:R`, ou symbole de Hall (`from_hall_symbol` pour lever l'ambiguïté de « P 4 2 », lu en H-M par défaut) ; nom d'affichage propre au réglage (« Fd-3m:2 », « R-3m:R », « Pbnm », « P 1 1 21/b ») ; extinctions systématiques ; `CellConstraints` (paramètre libre, lié ou fixé) dérivées des contraintes métriques exactes de PhaseSmith, avec `apply` (symétrisation) et `set` (réglage d'un paramètre libre, les liés suivent : base de T3.6). Tests : positions des 11 raies de Au = PDIndexer à 1e-5°, d et V analytiques (hexagonal, monoclinique, triclinique), extinctions Fm-3m / P63/mmc / P21/c / Ia-3d, les 230 numéros et **les 530 réglages de la table** acceptés par la dérivation des contraintes. Standard = celui de spglib (origine 2 quand il y a le choix). Prochaine tâche : T3.2 (réflexions) |
| 2026-12-17 | T3.2 | `ReflectionGenerator` (préparé une fois par groupe, puis `generate(maille, plage)`) sur le générateur de PhaseSmith ; plage en d ou en 2θ à λ donnée ; paires de Friedel confondues ; familles de même d réunies en une raie (« 511 + 333 », multiplicité 32) ; représentant lisible (moins de négatifs, puis plus petits indices : 111, 110 en hexagonal, 11-1 en trigonal) ; dérivées de d par rapport aux six paramètres (par degré pour les angles), calculées pour le représentant affiché, pour l'affinement de maille. Une maille qui ne respecte pas la symétrie du groupe est refusée avec un message clair. Tests : 10 raies de Au (libellés, multiplicités, positions = PDIndexer à 1e-5°), Re (P63/mmc), P21/c, Ia-3d, R-3m, P-3, I41/amd, dérivées contre différences finies. Vitesse (release) : 0,2 ms pour Au, 3 à 4 ms pour une maille monoclinique ou triclinique de 10–15 Å jusqu'à 30° (4 500 à 9 000 raies) : compatible avec un réglage de maille en direct. `ringo-cryst` dépend désormais de `ringo-core` (conversions d ↔ 2θ). Prochaine tâche : T3.3 (intensités X) |
| 2026-12-17 | T3.3 | `IntensityCalculator` (structure = groupe + sites `AtomSite` : espèce, x y z, occupation, Uiso ou Biso), réutilisable pour toute maille : I ∝ Σ m·|F|² par raie (511 + 333 sommées), facteurs de diffusion Waasmaier-Kirfel et facteur de structure de PhaseSmith, Debye-Waller isotrope par site, Lorentz de poudre 1/(sin²θ cos θ) si λ connue, polarisation (1 + cos²2θ)/2 en option (désactivée par défaut : en général corrigée par pyFAI/Dioptas) ; intensités relatives (max = 100). Espèces normalisées (« Na+ » → Na1+, « Fe+3 » → Fe3+, « AU » → Au ; ion absent de la table → atome neutre avec avertissement). Tolérance de 1e-3 sur les positions spéciales (coordonnées CIF arrondies à 4 décimales). Validation : formules analytiques (NaCl F(111) = 4(f_Na − f_Cl), F(200) = 4(f_Na + f_Cl) ; Au = m f² L ; Debye-Waller exp(−2Bs²) ; occupation), Re (101 la plus forte), et diagramme de référence NBS de l'or (Cu Kα, ICDD 04-0784 : 100/52/32/36/12/6) retrouvé à ±4. **Pas de comparaison directe avec PDIndexer ou VESTA** (pas de valeurs de référence disponibles) : à faire si l'utilisateur en fournit. Pas de dispersion anomale, d'absorption ni d'orientation préférentielle. Prochaine tâche : T3.4 (CIF et base de cristaux) |
| 2026-12-17 | T3.4 | Type `Crystal` (nom, formule, catégorie, référence, groupe, maille toujours conforme à la symétrie — arrondis ≤ 1e-3 corrigés —, sites ; `set_parameter` pour le réglage manuel). CIF : lecture par `phasesmith-io` en mode permissif, diagnostics rendus en avertissements, choix du bloc possible, groupe retrouvé dans la table d'après les opérations (symboles du fichier essayés d'abord, puis les 530 réglages) ; U/B isotropes et anisotropes (ajoutés au calcul d'intensité) ; export CIF avec les opérations écrites en clair, aller-retour testé sur tous les types de réglage. Base intégrée `data/crystals.toml` (17 cristaux : Au, Pt, Cu, Ag, Al, Mo, W, Ta, Re, MgO ; NaCl, KCl, Ne, Ar ; CeO₂, LaB6, Si), format aussi utilisable pour des listes utilisateur (`parse_crystal_list`, erreurs nommant l'entrée fautive). **Valeurs de maille citées de mémoire (fiches ICDD, certificats NIST) : à vérifier par l'utilisateur.** Pas de He (structure et volume de référence incertains). Chargement de la base : 0,12 s. Prochaine tâche : T3.5 (interface cristaux) |
| 2026-12-17 | T3.5 + T3.6 | Un seul commit, les deux tâches partageant le même code. **Cristaux** : liste de session (case d'affichage, couleur d'une palette distincte de celle des profils, clic ou ↑/↓ pour le cristal actif, double-clic pour éditer, clic droit : éditer / exporter CIF / retirer) ; bibliothèque intégrée (Ctrl+L) avec recherche par nom, formule, catégorie ou groupe ; import CIF (Ctrl+I, ou glisser-déposer de `.cif` sur la fenêtre, les `.xy` restant des profils) ; export CIF ; éditeur de structure (nom, formule, groupe d'espace appliqué par Entrée avec message d'erreur, maille, atomes avec B, ajout et retrait). Barres de raies en bas du graphique, hauteur selon l'intensité relative (minimum visible pour les raies faibles, hauteur fixe sans atomes), cristal actif plus épais et au-dessus ; survol : nom, hkl, d, I. Raies listées sur la plage en d des profils visibles, recalculées seulement quand la maille, la plage ou λ change. **Réglage de maille** : champs pour les seuls paramètres libres (liés et fixés grisés), au clavier, en glissant, à la molette ou aux flèches, pas fin 1e-4 relatif (0,01° pour les angles), ×10 avec Maj ; ←/→ hors champ texte = dilatation isotrope de 1e-4 (Maj ×10), dans le sens de l'axe affiché ; curseur V/V₀ ; boutons « Reference » et « Last refined » (actif après T4.4) ; **glisser une raie du cristal actif** : dilatation isotrope, ou avec Maj le seul paramètre choisi par cristal (c par défaut en hexagonal), résolu par Newton dans `ringo-cryst` (`scale_to_d`, `fit_parameter_to_d`). La prise d'une raie désactive le zoom rectangle tant que le bouton est tenu. Validation : glisser 111 de Au (4.0782 Å) sur le pic de `gold_dioptas.xy` donne a = 3.976715 Å ; test du geste réel à la souris (harnais egui_kittest) et du clavier. Option « polarisation » des intensités dans le menu Crystals. Prochaine tâche : T4.1 |
| 2026-12-17 | T4.1 | Algorithme de fit de PDIndexer relevé dans son code (`Crystallography/PeakSearch.cs`, `FormFitting.cs`) : pseudo-Voigt symétrique d'aire Int, split PV et Pearson VII paramétrés par la hauteur, asymétrie A (demi-largeurs H/(1+e^−A) et H/(1+e^A)), fond B1 + B2·(x − milieu de la fenêtre), fenêtre = position calculée ± Search Range, Levenberg-Marquardt maison **non pondéré**, 11 jeux de valeurs initiales, σ(X) = √(s²·[(JᵀJ)⁻¹]ₓₓ) avec s² = Σr²/(n − p). Module `peak` de `ringo-core` : les quatre formes de PDIndexer (PV, Pearson VII, split PV, split Pearson VII), avec **l'aire intégrée comme intensité pour toutes** (PDIndexer mélange aire et hauteur), mêmes conventions pour η, m et A, bornes de PDIndexer (η ∈ [0, 1], A ∈ [−2, 2], m ∈ [0,6 ; 20]) ; fond local constant ou linéaire centré sur la fenêtre. Dérivées exactes par différentiation automatique (nombres duaux, module `dual`, avec ln Γ et digamma). Tests : formule PV de PDIndexer à 1e-14, aires, demi-largeurs, continuité au maximum, limites de Pearson (m = 1 → Lorentz), dérivées contre différences finies. Prochaine tâche : T4.2 (solveur) |
| 2026-12-17 | T4.2 | Module `fit` de `ringo-core` : Levenberg-Marquardt générique (trait `LeastSquares` : résidus √w·(y − modèle) et jacobien), échelle de Marquardt, mise à jour de λ de Nielsen, bornes par projection avec gel des paramètres posés sur une borne, paramètres fixés (min = max). Covariance (JᵀJ)⁻¹ par SVD sur colonnes normées, × χ² réduit par défaut (option) ; paramètres non déterminés signalés par NaN au lieu d'erreurs énormes ; refus clair si moins de points que de paramètres libres ou valeur initiale hors bornes. Dépendance `nalgebra` 0.35, déjà compilée pour `moyo` (aucune bibliothèque de plus). Tests : données exactes retrouvées à 1e-9, erreurs = formules de la régression linéaire, bornes et paramètres fixés, cas dégénéré. Prochaine tâche : T4.3 (ajustement de pics) |
| 2026-12-17 | T4.3 | Module `peakfit` de `ringo-core` : `fit_peaks(x, y, positions calculées, réglages)` ; fenêtre = position ± Search Range (bornes incluses), fond constant ou linéaire centré, poids uniformes, erreurs × χ² réduit ; valeurs initiales de PDIndexer (FWHM = Search Range / 2 ou « Initial FWHM », η = 0,5, m = 2, fond = minimum de la fenêtre, aire au-dessus) et ses onze départs, mais **le meilleur χ² est gardé** au lieu du premier acceptable ; position bornée à la fenêtre ; décomposition (option) : raies dont les fenêtres se chevauchent ajustées ensemble avec un fond commun. Tests : pics synthétiques avec bruit de comptage pour les quatre formes (paramètres à moins de 4 σ, χ² réduit = variance moyenne), étalonnage des erreurs (écart-type des « pulls » ≈ 1 sur 40 tirages), décomposition de deux pics, fenêtres vides. Comparaison à PDIndexer sur `gold_dioptas.xy` détaillée dans `tests/data/REFERENCE.md` : 111 et 220 identiques à l'erreur près ; ailleurs écarts de 0,0004 à 0,008°, avec un résidu relatif (critère de PDIndexer) plus bas pour Ringo sur les 9 raies. Intensités de PDIndexer pas dans les unités du fichier (non élucidé). Prochaine tâche : T4.4 (affinement de maille) |
| 2026-12-17 | T4.4 | `refine_cell` dans `ringo-cryst` : moindres carrés sur Q = 1/d² avec les seuls paramètres libres (les liés suivent), solveur de T4.2, erreurs × χ² réduit ; trois pondérations : 1/sin²2θ (PDIndexer, par défaut, demande λ), 1/σ_Q² des positions ajustées, uniforme ; σ(V) propagé par la covariance ; erreurs des paramètres liés = celles de leur source ; cas sous-déterminés : refus clair si moins de raies que de paramètres, erreurs NaN si n = p, paramètre non déterminé signalé (c avec des raies hk0 seulement). **Aucun décalage de zéro.** Validation : à partir des positions du CSV, **a = 3.976715 ± 0.000644 Å et V = 62.888799 ± 0.030573 Å³, identiques à PDIndexer à la dernière décimale**, poids 37,994 … 4,9744 comme sa colonne « Weight » ; mailles hexagonale et monoclinique exactes retrouvées. Chaîne complète sur `gold_dioptas.xy` (fits Ringo puis affinement) : a = 3.976359 ± 0.000591 Å (0,55 σ de PDIndexer). Correction de `REFERENCE.md` : la variante « 1/σ² » notée en T0.2 n'était pas propagée ; correctement propagée, a = 3.977111 ± 0.000519 Å. Solveur : une colonne du jacobien négligeable (paramètre sans effet à l'arrondi près) est désormais déclarée non déterminée. Prochaine tâche : T4.5 (interface) |
| 2026-12-17 | T4.5 | Panneau « Fit » en bas de la fenêtre (View ▸ Fit panel, ouvert au premier fit) : forme de pic, fond constant ou linéaire, Search Range (gardé par axe : 0,1° en 2θ), Initial FWHM, décomposition, pondération de l'affinement ; **Ctrl+F** ajuste les raies cochées du cristal actif sur le profil sélectionné **dans un fil d'exécution séparé**, puis affine la maille. Tableau : case par raie (une raie décochée n'est ni ajustée ni affinée, et le reste pour ce cristal ; décocher refait l'affinement immédiatement), hkl, position calculée (maille actuelle), observée, σ, obs − calc, FWHM, aire, poids, résidu relatif. Maille affinée avec erreurs, V ± σ, χ²ᵣ, paramètres non déterminés signalés, bouton « Apply to crystal » (remplit aussi « Last refined » de l'inspecteur). Copie du tableau (tabulations) et export CSV. Courbes ajustées tracées sur le profil, résidu en gris sous le zéro (échelle linéaire). Test : chaîne complète sur `gold_dioptas.xy` depuis a = 3.977 Å, 511 + 333 décochée comme dans la référence → a = 3.976359 Å, appliquée au cristal. **Phase 4 terminée.** Non fait : mémorisation des réglages de fit entre les sessions. Prochaine tâche : T5.1 (analyse séquentielle) |
| 2026-12-17 | Premier essai sous macOS + retrait des profils | L'application compile et tourne sous macOS 15 (Intel) après mise à jour de Rust (1.100.1) et des Command Line Tools (le SDK 10.15 n'avait pas `UniformTypeIdentifiers`, exigé par `rfd`). Retour de l'utilisateur : impossible de retirer un profil chargé. Ajouts : clic droit sur un profil ▸ Remove / Remove All, File ▸ Remove Profile (Cmd/Ctrl+Retour arrière, hors champ texte) et Remove All Profiles ; refusé pendant un fit en cours (le fit garde l'indice du profil) ; les fits du profil retiré disparaissent, ceux d'un autre profil sont réindexés ; un nouveau profil prend une couleur libre de la palette. Prochaine tâche : T5.1 |
| 2026-12-17 | Navigateur de groupes d'espace | Demande de l'utilisateur. `ringo-cryst` : catalogue des 530 réglages (`space_group_catalog`) en arbre système ▸ classe cristalline (symboles H-M et Schoenflies) ▸ groupe ▸ réglage, d'après les tables de moyo, avec une description lisible de chaque réglage (« unique axis b, cell choice 1 », « origin choice 2 », « rhombohedral axes », « axes cab ») ; tests : 7 / 32 / 230 / 530, chaque réglage reconstruit le même groupe. Interface : bouton « Browse… » à côté du champ Space group de l'éditeur de structure ; fenêtre en quatre colonnes (système avec plage de numéros, classe, groupe, réglage), ouverte sur le groupe actuel ; recherche par numéro ou symbole (espaces et casse ignorés) ; détails (symbole complet, Hall, paramètres libres et liés de la maille) ; double-clic, Entrée ou Apply pour appliquer, Échap pour fermer. Correction macOS : le bouton « ✕ » de retrait d'un atome s'affichait en carré vide (glyphe absent des polices système), remplacé par « × » ; tous les autres symboles de l'interface vérifiés. Aperçu PNG « browser » ajouté. |
| 2026-12-17 | T5.1 | Module `batch` de l'application : fits et affinement du cristal actif sur tous les profils, dans l'ordre de la liste, dans un fil séparé, avec barre de progression et bouton Cancel. Deux modes : **chaîné** (par défaut ; le profil n + 1 part de la maille affinée sur n, raies régénérées pour cette maille, profils traités l'un après l'autre ; un profil en échec ne casse pas la chaîne, le suivant repart de la dernière maille affinée) et **indépendant** (tous partent de la maille du cristal, profils en parallèle sur tous les cœurs). Le panneau Fit montre le résultat de série du profil sélectionné ; décocher une raie ou refaire un fit sur ce profil met la série à jour. Pas de fit simple ni de retrait de profil pendant une série ; retrait d'un profil ou d'un cristal suivi par la série. Tests : série synthétique (cubique F, compression de 2 % en 8 pas de 0,3 %) suivie exactement en mode chaîné, perdue en mode indépendant ; annulation ; série sur les fichiers d'or (le fichier en d, inutilisable, échoue sans casser la chaîne). Décision de l'utilisateur : **T5.3 abandonnée**. Prochaine tâche : T5.2 |
| 2026-12-17 | T5.2 | Fenêtre « Series » (bouton « Series… » du panneau Fit, ou View ▸ Series window) : carte 2D de l'intensité (couleurs viridis, échelle log par défaut) en fonction de l'axe du graphique principal et du numéro de profil, avec les positions ajustées en surimpression ; courbe de a, b, c, α, β, γ (paramètres libres), V, ou de la position ou de la FWHM d'une raie choisie, en fonction du numéro de profil, avec barres d'erreur ; tableau (maille ± σ, V ± σ, nombre de raies, χ²ᵣ, ou raison de l'échec). Un clic sur la carte, la courbe ou le tableau sélectionne le profil et affiche ses fits dans le panneau Fit. Export CSV : maille et erreurs, V, χ²ᵣ, V de départ, nombre de passes, puis position, σ et FWHM de chaque raie. **Correction du moteur (T5.1)** : sur le motif réel de l'or comprimé de 0,3 % par profil, la chaîne prenait du retard (fenêtre centrée sur l'ancienne position, pic coupé, fit tiré vers le centre ; jusqu'à 0,5 % d'erreur sur a après 5 profils). Dans une série, chaque profil est désormais réajusté avec des fenêtres recentrées sur la maille affinée, jusqu'à ce que les raies bougent de moins de 2 % du Search Range (4 passes au plus) ; le fit simple garde le comportement de PDIndexer. Résultat : a suit la compression à 2·10⁻⁶ près sur 10 profils (2,7 % au total). Test sur ce motif comprimé + tests de la carte (interpolation, changement d'axe) ; aperçu PNG « series ». **Phase 5 terminée** (T5.3 abandonnée). Prochaine tâche : T6.1 |
| 2026-12-18 | Retours sur la phase 5 | Demandes de l'utilisateur. (1) Les graphes de la fenêtre Series ont la même souris que le graphe principal (glisser gauche = zoom rectangle, glisser milieu = déplacement, molette = zoom autour du pointeur, clic droit = zoom arrière, double-clic droit ou gauche = vue complète, vue bornée aux données) : gestes factorisés dans `plot::dioptas_mouse` et `plot::view_gestures`. Un clic simple sélectionne toujours le profil. (2) hkl de chaque raie écrit verticalement au pied de sa barre, dans la couleur du cristal ; une étiquette qui chevaucherait une autre est omise, celles du cristal actif d'abord ; case « hkl labels » dans la barre d'outils (gardée entre les sessions). Commits T5.1 et T5.2 pas encore poussés. |
| 2026-12-18 | Retours : listes | Demandes de l'utilisateur. Case à cocher « tout » devant le titre Profiles (affiche ou masque tous les profils ; état intermédiaire quand seuls certains sont affichés) et dans l'en-tête « hkl » du tableau des raies (utilise toutes les raies ou aucune ; exclusions du cristal et affinement mis à jour). Listes des profils et des cristaux resserrées verticalement (plus d'espace entre les lignes, taille des éléments inchangée). Test : cocher / décocher toutes les raies. |
| 2026-12-18 | Retours : lisibilité des fits | Demandes de l'utilisateur. Quand un profil porte des courbes ajustées, il est tracé plus épais (2,2 px) et les autres profils affichés passent à 25 % d'opacité. Palette des profils plus vive (teintes « 500 » de Tailwind : bleu, rouge, vert, orange, violet, cyan, jaune, rose), lisible en thème clair et sombre ; palette des cristaux inchangée. |
| 2026-12-18 | Retours : comparaison | Demande de l'utilisateur : le profil sélectionné reste lui aussi en couleur pleine (épaisseur 2) quand un autre profil porte le fit, pour comparer les deux ; les autres restent estompés. |
| 2026-12-18 | Retours : fermeture du panneau Fit | Demande de l'utilisateur : bouton « × » en haut à droite du panneau Fit. Panneau fermé = vue de départ : courbes ajustées masquées, tous les profils au même tracé, le sélectionné un peu plus épais. Le fit est gardé et réapparaît à la réouverture (View ▸ Fit panel, ou un nouveau fit). |
| 2026-12-18 | Retours : panneau Fit et barres | Demandes de l'utilisateur. (1) Les commandes de série (Fit series, enchaînement, Series…) passent sur une deuxième ligne, sous les réglages du fit. (2) Case « Calc. intensities » dans la barre d'outils : décochée, toutes les barres ont la même hauteur (celle des cristaux sans atomes). (3) Case « Full-height lines » : chaque raie est prolongée, en trait fin à 35 % d'opacité, de sa barre jusqu'en haut du graphe ; seule la barre se saisit, le prolongement ne gêne pas le zoom. Les deux réglages sont gardés entre les sessions. Test : hauteur des barres avec et sans intensités. |
| 2026-12-18 | Retours : épaisseurs et taille de l'interface | Demandes de l'utilisateur. Barres des raies plus larges (cristal actif 3 px, autres 2 px, au lieu de 2 et 1,2) ; le prolongement « Full-height lines » a la même épaisseur que la barre (toujours à 35 % d'opacité). Interface agrandie : facteur de zoom d'egui à 115 % par défaut (polices, boutons, espacements), réglable avec Ctrl++ / Ctrl+- (Ctrl+0 : 100 %) ; View ▸ Interface size affiche la valeur, rappelle les raccourcis et a un bouton Reset (115 %), gardé entre les sessions. L'aperçu sombre montre les traits prolongés. |
| 2026-12-18 | T6.1 | Fichier projet `.ringo` (JSON compressé gzip, `serde_json` avec relecture exacte des flottants, `flate2` en Rust pur ; les deux étaient déjà dans le Cargo.lock). Contenu : profils avec leurs données (x, y, σ, λ, métadonnées, chemin d'origine, couleur, affichage), cristaux (groupe par symbole de Hall, maille, atomes ; maille de référence, dernière maille affinée, raies exclues, couleur), réglages de fit, axe / log / décalage du graphe, facteur de polarisation, dernier fit et série (résultats des pics ; courbes et affinements recalculés), décision 10. Noms stables sur disque pour toutes les énumérations ; NaN et infinis écrits en texte. Écriture dans un fichier temporaire renommé à la fin ; lecture et écriture hors du thread de l'interface. Interface : File ▸ Open Project… (Ctrl+Maj+O), Save Project (Ctrl+S), Save Project As… (Ctrl+Maj+S) ; un `.ringo` s'ouvre aussi par Open…, glisser-déposer, fichiers récents ou ligne de commande ; confirmation avant de remplacer une session non vide ; nom du projet dans le titre de la fenêtre. Forme sérialisable des cristaux dans `ringo-cryst` (`CrystalRecord`). Tests : aller-retour complet (projet relu identique, affinements et courbes identiques), les 530 réglages retrouvés par leur symbole de Hall, cristaux de la base, version plus récente et autre fichier refusés, NaN, flottants exacts. T6.2 reportée (décision de l'utilisateur). Pas de suivi des modifications non enregistrées : à voir avec T6.3. Prochaine tâche : T6.3 |
| 2026-12-18 | T6.3 | Annuler / rétablir (Edit ▸ Undo / Redo, Ctrl+Z, Ctrl+Maj+Z ou Ctrl+Y ; un champ texte actif garde Ctrl+Z pour son texte). Pas d'instrumentation de chaque modification : à la fin de chaque image, la session est comparée au dernier état enregistré (module `history`). Données des profils, fit et série partagés par `Arc` et comparés par identité (copie à l'écriture, `Arc::make_mut`) : comparaison et mémoire peu coûteuses. Le panneau Fit ne modifie plus la session lui-même : il renvoie l'action « cocher une raie / toutes » (`FitAction::Check`). Enregistré : profils (et affichage), cristaux (structure, maille, références, raies décochées, couleur, affichage), réglages de fit, dernier fit, série. Non enregistré : vue (axe, zoom, décalage), profil sélectionné, cristal actif. Regroupement en une étape : bouton de souris enfoncé (glisser une raie), champ texte actif, série en cours, changements à moins de 0,4 s (flèches maintenues). Suivre la sélection dans une série n'est pas une étape. 200 étapes gardées. Indisponible pendant un fit, une série, l'ouverture ou l'enregistrement d'un projet, un glisser de raie. Modifications non enregistrées : étoile dans le titre (« run.ringo* — Ringo ») ; à la fermeture, Save / Don't Save / Cancel ; à l'ouverture d'un projet, confirmation. Seulement s'il y a du travail à perdre : projet modifié, ou cristaux jamais enregistrés (des profils seulement chargés sont encore dans leurs fichiers). Tests : pile d'annulation (regroupement, état enregistré, limite), aller-retour annuler / rétablir sur une vraie session (profil, cristal, maille, fit, raie décochée), glisser une raie à la souris = une étape annulable, aucune étape sur des images sans action avec toutes les fenêtres ouvertes, travail non enregistré et titre. Prochaine tâche : T6.4 (aide intégrée), à confirmer avec l'utilisateur |
| 2026-12-18 | T6.4 | Fenêtre d'aide (Help ▸ Ringo Help, F1 ; aussi Help ▸ Keyboard Shortcuts), en anglais, module `help`. Sept pages : déroulé type, graphe et souris, réglage manuel de la maille, réglages de fit, séries, projets et annuler / rétablir, raccourcis clavier (la page « différences avec PDIndexer » a été retirée à la demande de l'utilisateur). Raccourcis écrits à partir des mêmes constantes que les menus (Ctrl ou ⌘ selon la plateforme). Échap ferme. Infobulles existantes jugées suffisantes, pas d'ajout. Test : chaque page s'affiche, Échap ferme ; vue de l'aide ajoutée à l'aperçu PNG. Phase 6 terminée (T6.2 reportée). Prochaine tâche : phase 7 (équations d'état), ou phase 9 (diffusion) selon l'utilisateur |
| 2026-12-18 | Replanification | Décision de l'utilisateur : **phase 7 (pression) reportée** à une version ultérieure, décision 11. Ses tâches T7.1 à T7.4 sont déplacées, inchangées, dans la nouvelle section « Reporté à une version ultérieure », avec T6.2. Périmètre (§1) mis à jour. Prochaine tâche : phase 8 ou phase 9, au choix de l'utilisateur |
| 2026-12-18 | Revue générale du code | Lecture complète des quatre crates (hors tests). **Bug corrigé** : retirer un cristal pendant un fit ou une série décalait les indices, et le résultat arrivait sur un autre cristal (« Apply to crystal » pouvait modifier le mauvais) ; le retrait d'un cristal est désormais bloqué pendant un fit ou une série, comme celui d'un profil (test). Fichiers `.cif` donnés en ligne de commande importés comme cristaux (comme au glisser-déposer). Doublons supprimés : écriture CSV des tables, compte rendu des imports CIF, unité des paramètres de maille, nom court d'un réglage de groupe d'espace. Commentaires et descriptions périmés (EOS, « phase 4 ») corrigés. Rien d'autre de bloquant : pas de `unwrap` sur une entrée utilisateur dans les bibliothèques, erreurs typées, calculs longs hors du thread de l'interface. Remarque pour plus tard : `app.rs` (≈ 2 600 lignes hors tests) gagnerait à être découpé (menus, panneaux). Prochaine tâche : T9.2 (documentation) |
| 2026-12-18 | T9.2 | Documentation utilisateur en anglais, sobre : `docs/user-guide.md` (déroulé type, fichiers lus, cristaux et intensités, réglage manuel de la maille, réglages et résultats des fits, affinement, séries, projets et annuler, fichiers exportés, souris et clavier, conventions et limites, dépannage) et README réécrit (fonctions, compilation, organisation des crates ; plus de mention de la pression). Markdown simple, lisible sur GitHub, sans mdBook. Une seule mention indirecte de PDIndexer : aucune dans le guide. Prochaine tâche : T9.1 (paquets) ou phase 8, au choix de l'utilisateur |
| 2026-12-18 | Retouche | Export CSV et bouton Copy du tableau de fit : seulement les raies fittées (une raie fittée puis décochée reste, avec Checked = false). Tous les fichiers CSV (fit, série, profil) et le texte copié sont en ASCII : `ringo_io::to_ascii` écrit les symboles en toutes lettres (sigma, 2theta (deg), A^3, A^-1), retire les accents, remplace le reste par « _ ». Guide et aide mis à jour. Prochaine tâche : T9.1 ou phase 8, au choix de l'utilisateur |
| 2026-12-18 | Retouche | Bouton « Copy fitted cell » à côté d'« Apply to crystal » : copie les paramètres libres et V avec leurs erreurs (1σ), deux lignes séparées par des tabulations (noms puis valeurs), en ASCII et pleine précision, mêmes noms de colonnes que l'export de série. Prochaine tâche : T9.1 ou phase 8, au choix de l'utilisateur |
| 2026-12-19 | Retouche | Couleurs des profils et des cristaux modifiables : un clic sur la barre de couleur d'une ligne ouvre une fenêtre surgissante (palette de la liste, puis sélecteur complet). Chaque changement est une étape d'annulation et est enregistré dans le projet. Guide mis à jour. Test : clic sur la barre puis sur une couleur prédéfinie, dans les deux listes. Prochaine tâche : T9.1 ou phase 8, au choix de l'utilisateur |
| 2026-12-19 | T9.1 | Version 1.0.0. Workflow `release.yml` : sur un tag `vX.Y.0`, vérifie que le tag correspond au `Cargo.toml`, construit l'AppImage (Ubuntu 22.04, `appimagetool`) et le `.exe` Windows (runtime C statique, pas de console, icône intégrée par `build.rs` + `winresource`), puis crée la release avec notes générées. Lancé à la main, il construit les fichiers sans publier. Icône de l'application (profil à trois pics, barres de raies). README : section Download. Dépôt passé en public le même jour (décision 8). Tag v1.0.0 en attente de la décision sur le nom. Prochaine tâche : phase 8, au choix de l'utilisateur |
| 2026-12-19 | Retouche | Nouvelle icône : anneaux de Debye-Scherrer épurés (trois arcs autour du centre du faisceau, en bas à gauche), fond bleu `#2563EB`, anneaux blancs, anneau ajusté orange `#FF8A3D`. Source vectorielle `crates/ringo-app/assets/ringo.svg` ; `ringo.png` (256 px) et `ringo.ico` (16 à 256 px, chaque taille rendue depuis le SVG) régénérés, chemins inchangés. Prochaine tâche : phase 8, au choix de l'utilisateur |
| 2026-12-19 | Renommage | L'application s'appelle **Ringo** (décision 13) : crates `ringo-*`, binaire `ringo`, variables `RINGO_*`, projets `.ringo` (format `ringo-project`), icône `assets/ringo.*`, fichiers publiés `Ringo-<version>-…`, dépôt GitHub `AHilberer/Ringo`. Personne n'utilisait encore l'application : aucune compatibilité avec l'ancien nom (fichiers projet, préférences), ancien nom retiré de toute la documentation, journal compris. Prochaine tâche : tag v1.0.0 à la demande de l'utilisateur, puis phase 8 |
| 2026-12-19 | Revue avant la 1.0 | Relecture complète des quatre crates et du workflow de publication. **Corrigés** : (1) après un changement de groupe d'espace, « Reference » et « Last refined » gardaient des mailles de l'ancien groupe, refusées sans message, et V/V₀ restait relatif à l'ancienne référence : la référence devient la maille du nouveau groupe, la dernière maille affinée est oubliée (`SessionCrystal::change_group`, test) ; (2) un fit ou une série pouvait démarrer pendant l'ouverture d'un projet, et son résultat arrivait sur la nouvelle session avec les indices de l'ancienne : bloqués tant que le projet s'ouvre ou s'enregistre (test) ; (3) l'export CIF gardait l'indice du cristal pendant que le dialogue était ouvert : le CIF est écrit au moment de la demande (test) ; (4) un échec au démarrage (pas de pilote graphique, bureau à distance) restait invisible sans console (`.exe`, AppImage) : boîte de dialogue d'erreur ; (5) AppImage compilée sur Ubuntu 22.04 (glibc 2.35), donc inutilisable sur RHEL/AlmaLinux 8 et 9 : compilée dans un conteneur AlmaLinux 8 (glibc 2.28), vérifiée par le workflow ; actions d'artefacts en Node 24. Guide : dépannage (portail XDG pour les dialogues de fichiers sous Linux, pilote graphique). Rien d'autre trouvé : lecture `.xy`, conversions d'axes, solveur, fits, affinement, projets (indices validés à la lecture), séries, retraits de profils et de cristaux. Prochaine tâche : tag v1.0.0 à la demande de l'utilisateur |
| 2026-12-19 | Retouches | Grille du graphique principal moins dense (lignes à partir de 25 px d'écart) et moins opaque (×0,5). Croix du panneau Fit placée dans une ligne de titre : sur un petit écran, la ligne de réglages la recouvrait (test `fit_panel_closes_on_a_small_screen`). AppImage : commande `file` ajoutée au conteneur AlmaLinux 8. |
| 2026-12-19 | **Version 1.0.0 publiée** | Tag `v1.0.0` (c991c15) : https://github.com/AHilberer/Ringo/releases/tag/v1.0.0, avec `Ringo-1.0.0-x86_64.AppImage` et `Ringo-1.0.0-windows-x86_64.exe`. CI Linux et Windows vertes. Reste : phase 8 (T8.1 Phase Finder en premier), et ce qui est reporté (T6.2, phase 7). |
| 2026-12-19 | Plan Le Bail | Branche `le-bail` créée. Plan d'attaque rédigé (phase 10, décision 14) : modèle, stratégie automatique, interface, tâches T10.1 à T10.5, tests. Décision 12 corrigée (AppImage sous AlmaLinux 8, glibc ≥ 2.28). Reste : confirmer les poids par défaut et une éventuelle référence GSAS-II/FullProf, puis T10.1. |
| 2026-12-19 | T10.1 Modèle Le Bail | `ringo-core::chebyshev` (fond de Tchebychev, base orthogonale sur la plage) et `ringo-cryst::lebail` : `LeBailModel` (λ, fond, phases, fenêtre de ±20 FWHM par pic), `LeBailPhase` (maille contrainte, `PeakWidth` Caglioti U, V, W + η₀, η₁, familles de réflexions avec intensité propre, conservée quand la liste est régénérée), `LeBailParameter` (termes du fond, paramètres de maille libres, largeurs). Profil calculé, profil d'une famille seule (pour l'extraction), jacobien analytique (chaîne maille → d → 2θ, avec la dépendance de H et η en 2θ). H² ≤ 0 → profil NaN (pas rejeté par le solveur). Tests : polynômes explicites, position et aire d'un pic, troncature de fenêtre, symétrie des paramètres, somme des familles = modèle, jacobien contre différences finies sur trois phases (cubique, hexagonale, monoclinique). Reste : T10.2 (moteur : extraction, stratégie par étapes, poids 1/y_obs, incertitudes, R). |
| 2026-12-19 | T10.2 Moteur Le Bail | `ringo-cryst::lebail` devient un dossier (`model.rs`, `refine.rs`). Extraction de Le Bail sous forme de rapport (un modèle juste reste inchangé, même pour un pic coupé par la fenêtre). `LeBailData` (points gardés, poids 1/σ², 1/y_obs avec plancher à la médiane de \|y_obs\|, ou uniformes), `LeBailStatistics` (Rwp, Rp, Rexp, χ²), `LeBailStage` (fond → mailles → W → U, V, η₀ → tout), `refine_le_bail` (cycles extraction + Levenberg-Marquardt, arrêt sur Rwp, progression et arrêt par rappel, paramètres fixés), `estimate_background`. Tests synthétiques bruités : une phase cubique, deux phases qui se recouvrent (Au + Re), une monoclinique : mailles retrouvées à 4σ près, χ² ≈ 1. Or réel : a = 3.97818 ± 0.00006 Å, Rwp ≈ 25 % : les raies n'ont pas de maille commune (200 : 3.9817 Å, 422 : 3.9742 Å ; contrainte non hydrostatique), détail dans `REFERENCE.md`. Installation de GSAS-II bloquée par le mode automatique : T10.2b en attente de l'accord de l'utilisateur. Reste : T10.2b, T10.3 (interface). |
| 2026-12-19 | T10.3 Interface Le Bail | Interrupteur « Peaks / Le Bail » à droite de la barre d'outils (ouvre le panneau du bas). Module `ringo-app/src/lebail.rs` : réglages (termes du fond, poids, FWHM initiale, cases « Free: cells / widths »), tâche de fond avec progression par cycle (étape, cycle, Rwp) et bouton Stop, panneau de résultats (maille ± σ et V par phase, U V W η, Rwp, Rp, Rexp, χ²ᵣ, « Apply to crystal », Copy). Phases = cristaux visibles ; profil sur 2θ, d ou q (λ requise). Courbe calculée et différence tracées comme celles des fits de pics ; barres des phases déjà dessinées dans leur couleur. Ctrl+F lance le mode courant. Pendant l'affinement, rien ne peut décaler les indices (retraits, projet, annulation bloqués). Tests : même maille sur les axes 2θ et d ; parcours complet dans l'interface (basculer, Refine, Apply, revenir). Le résultat Le Bail n'est pas encore dans l'historique d'annulation ni dans les projets (effacé à l'annulation, au retrait d'un profil ou d'un cristal) : T10.4. Reste : T10.2b, T10.4, T10.5. |
| 2026-12-19 | Retouches Le Bail | Panneau : bouton et état sur la première ligne, options sur la deuxième (demande de l'utilisateur), groupe « Free: cells / widths / Shared widths » insécable. Modèle : `shared_widths` (largeurs de la première phase pour toutes) et `max_fwhm` (1° par défaut, au-delà le pas est rejeté) : sur la série Au + W + Ne de l'utilisateur, les largeurs d'une phase s'emballaient à partir du 19ᵉ diffractogramme. Lecteur `.xy` : en-tête `lambda = … A` (et `clé = valeur`). Test sur le scan 15 de cette série (`tests/data/xy/au_w_neon_scan_015.xy`, trois phases, détail dans `REFERENCE.md`). Tests compilés avec `opt-level = 2` (`[profile.test]`) : la suite passe de ~3 min à ~11 s d'exécution. Reste : T10.2b, T10.4, T10.5. |
| 2026-12-19 | T10.4 (début) Plage 2θ Le Bail | Case « 2θ range » dans le panneau : l'ajustement (points, fond de Tchebychev, raies générées à ±1°) se limite à une fenêtre 2θ, réglée à la main ou par « From view » (vue du graphique, bornée au profil) ; cocher la case prend la vue. Le graphique voile tout ce qui est hors de la fenêtre et trace ses deux bornes (axes 2θ, d ou q, avec la λ du profil sélectionné). La plage est un réglage du panneau, pas encore enregistrée dans les projets. Tests : ajustement restreint sur l'or (points, fond, maille) et fenêtre presque vide ; case dans l'interface. Reste de T10.4 : zones exclues, export CSV, projet, annulation. |
| 2026-12-19 | Infobulles des indicateurs | Demande de l'utilisateur : infobulles sur Rwp, Rp, Rexp et χ²ᵣ du panneau Le Bail (définition et lecture), sur l'en-tête « R (%) » des fits de pics (résidu relatif de PDIndexer) et sur le χ²ᵣ de l'affinement de maille. |
| 2026-12-19 | T10.4 Zones exclues Le Bail | Bouton « Exclude regions » du panneau : sur le graphique, glisser trace une zone exclue (pas de zoom), cliquer dans une zone la retire, Échap ou le bouton termine ; zones en 2θ, communes à tous les profils, fusionnées si elles se chevauchent, listées dans le panneau (× pour en retirer une, Clear). Les points des zones ne comptent ni dans l'ajustement ni dans les indices ; la différence s'interrompt sur les zones, voilées en teinte d'avertissement. Moteur : une raie dans les données dont le cœur (± 1 FWHM) a moins de `CORE_POINTS` = 3 points n'est plus extraite de ses queues : intensité nulle, listée dans les résultats (« Not fitted (excluded): Au 200 ») ; les raies hors de la plage restent extraites par leur queue. Tests : extraction avec un cœur exclu, fusion des zones, ajustement de l'or avec 200 exclue, tracé et retrait à la souris. Reste de T10.4 : export CSV des raies, plage et zones dans le projet, annulation. |
| 2026-12-19 | Correctif Le Bail : raies bloquées à zéro | Signalé par l'utilisateur sur le scan 24 de sa série (W 200 et 220 non ajustées). Cause : quand le fond est encore au-dessus des données en début d'affinement, l'extraction donnait une intensité négative ramenée à 0, et la mise à jour étant un produit, la raie ne repartait jamais. Correctif : plancher `INTENSITY_FLOOR` = 10⁻⁶ × la plus grande intensité (aussi pour les raies au cœur exclu). Scan 24 : Rwp 5.6 % → 2.5 %, W 200 et 220 ajustées ; scan 15 : Rwp 3.9 % → 3.3 %, a(Ne) 3.352 → 3.327 Å (3.337 attendu par sa 111). Test : une raie écrasée par un fond trop haut revient quand le fond est juste. |
| 2026-12-19 | T10.4 Projet et annulation Le Bail | Le projet enregistre le mode du panneau (Peaks / Le Bail), les réglages Le Bail (termes du fond, poids, FWHM initiale, cases, plage 2θ, zones exclues) et le résultat : modèle affiné complet (fond de Tchebychev, mailles, largeurs, intensités de chaque famille), σ, indices, Rwp par étape, groupe d'espace de chaque phase (symbole de Hall, pour ses contraintes), plage et zones de l'affinement ; les courbes, points exclus et raies non ajustées sont recalculés à l'ouverture (`LeBailSession::rebuild`). Champs optionnels, format toujours en version 1 : un projet 1.0 s'ouvre avec les réglages par défaut. L'historique d'annulation couvre réglages et résultat (une zone tracée, une plage réglée, un affinement = une étape chacun) ; le résultat n'est plus effacé par l'annulation. Tests : enregistrement et réouverture à l'identique (courbes comprises), annulation et rétablissement, projet sans Le Bail. Reste de T10.4 : export CSV des raies. |
| 2026-12-19 | Erreurs Le Bail : facteur de corrélation | Question de l'utilisateur (σ « ridiculement petites » sur le scan 24 : σ(a) Au ≈ 0.00008 Å contre 0.0019 Å en pic par pic et un écart type de 0.0056 Å entre raies). `LeBailStatistics::correlation_factor` : k = √(1 + 2 Σ ρⱼ) sur l'autocorrélation des résidus pondérés (sommée tant que ρⱼ > 0, paires de part et d'autre d'un trou non comptées), dans l'esprit de Bérar & Lelann, J. Appl. Cryst. 24, 1–5 (1991), doi 10.1107/S002188989000841X ; formule exacte de l'article non vérifiée (texte non accessible), celle-ci redonne √((1+ρ)/(1−ρ)) pour des résidus AR(1). Panneau : ligne k, colonnes σ et k·σ avec infobulles (σ statistique, borne basse) ; Copy donne k et k·σ ; projet : k enregistré (inconnu pour les résultats plus anciens). Guide : section « Le Bail fit / Reading the errors ». k ≈ 2.7 sur le scan 15, 4.7 sur l'or réel. Tests : bruit blanc (k ≈ 1), AR(1) ρ = 0.8 (k = 3), trous ignorés. |
| 2026-12-19 | Résultats Le Bail plus denses | Demande de l'utilisateur (résultats peu clairs). Une ligne d'indices (Rwp, Rp, Rexp, χ²ᵣ, k, points, paramètres, Copy) avec infobulles, puis un tableau rayé, une ligne par phase : paramètres de maille libres (colonnes communes à toutes les phases), valeur avec k·σ en notation compacte (3.88148(26), choix de l'utilisateur ; σ et k·σ dans l'infobulle), V, plage de FWHM et η moyen des raies dans la plage de l'ajustement (choix de l'utilisateur ; U V W η₀ η₁ dans l'infobulle), bouton « Apply ». Copy : ligne « volume » au lieu de « V » (confondu avec le V de Caglioti). Aperçu `main_window_lebail.png` (scan 15) ajouté à `render_preview`. Test de la notation compacte. |
| 2026-12-19 | Réglages Le Bail réorganisés | Demande de l'utilisateur (agencement peu élégant). Sous le bouton et l'état, une grille à trois lignes titrées : « Range » (case 2θ range, bornes, From view, puis zones exclues), « Model » (Background n terms, Initial FWHM, Weights), « Free » (cells, widths, shared by all phases, cette dernière grisée si les largeurs sont fixées). Mêmes réglages, une ligne de moins. |
| 2026-12-19 | Inspecteur plus dense | Demande de l'utilisateur (grands espaces verticaux). Dans le panneau Inspector seulement : 2 px entre les lignes, hauteur minimale des champs 16 px, rembourrage vertical des boutons 1 px, espaces supplémentaires retirés ; la grille de maille prend l'espacement du panneau (l'éditeur de structure garde 4 px). Le contenu occupe environ un tiers de hauteur en moins. |
| 2026-12-19 | Densité ajustée, éditeur de structure | Demande de l'utilisateur (densification un peu excessive, environ 30 % de moins) : `crystals::dense_spacing` (3 px entre lignes, champs de 17 px, rembourrage vertical 2 px), partagé par l'inspecteur et la fenêtre Structure, et la grille de maille des deux. |
| 2026-12-19 | T10.4 terminée | Export CSV des raies Le Bail abandonné (décision de l'utilisateur : sans réajustement individuel, les positions se déduisent de la maille et seules les largeurs s'y ajouteraient). Réajustement raie par raie noté comme idée pour après la 1.1. Reste : T10.2b (en attente), T10.5. |
| 2026-12-19 | Builds de développement optimisés | L'utilisateur trouvait les fits plus lents qu'hier : même code de fit que la 1.0, mais `cargo run` compilait sans optimisation (fit + maille de l'or : 1,15 s en debug, 0,03 s optimisé, identique sur `main` et `le-bail`). `[profile.dev]` opt-level 1, dépendances opt-level 3 (accord de l'utilisateur) : compilation complète 134 s → 461 s, recompilations de 2 à 5 s inchangées. |
| 2026-12-20 | Fenêtres : titres et séparateur des séries | Demandes de l'utilisateur. Barres de titre des fenêtres (Structure, Series, Crystal library, Help, Space Group Browser) moins épaisses : style « Heading » d'egui à 14 px au lieu de 18 (il dimensionne les barres de titre), marge verticale du cadre de titre 3 px (`window_title_frame`) ; les titres de panneaux et de pages gardent 18 px (`panel_heading`). Fenêtre Series : graphiques et tableau séparés par un séparateur déplaçable (panneau haut redimensionnable), pour agrandir les graphiques. |
| 2026-12-20 | Correctif : séparateur des séries | Signalé par l'utilisateur : relâché, le séparateur revenait tout seul. Cause : le panneau garde d'une image à l'autre la taille de son contenu, et les graphiques étaient dessinés 8 px plus petits que lui, d'où un rétrécissement de 8 px par image. Le contenu remplit maintenant exactement le panneau. Test : le séparateur glissé reste en place sur les 10 images suivantes. |
| 2026-12-20 | T10.5 Aide, guide, README | Aide intégrée : page « Le Bail fit » (principe, étapes, réglages, résultats, lecture des erreurs, pas de décalage de zéro), mention dans « Getting started », « Projects and undo » et les raccourcis (Ctrl+F, Échap). Guide : section « Le Bail fit » complète (lancer un ajustement, réglages, résultats, lecture des erreurs), sommaire, session type, projets et annulation, souris et clavier. README : le mode Le Bail dans la présentation. Reste de T10.5 : CI Windows, version 1.1.0, fusion dans `main` et tag (sur accord de l'utilisateur). |
| 2026-12-20 | Revue du code depuis la 1.0 | Demande de l'utilisateur. Trois corrections : (1) η = η₀ + η₁·2θ n'était pas borné dans le modèle : hors de [0, 1] le pseudo-Voigt avait une part lorentzienne négative (cas du néon du scan 24 : η₀ = 0, η₁ < 0) ; η est maintenant tenu à la borne, sans dérivée ; (2) « Initial FWHM » acceptait jusqu'à 5° alors qu'un pic ne peut dépasser 1° : l'affinement échouait aussitôt avec un message trompeur ; limité à 1° (panneau et projets) et message d'erreur complété ; (3) le facteur de corrélation était recalculé à chaque cycle (coût en N × décalages) : seul Rwp l'est, les statistiques complètes une fois à la fin. Résultats du scan 15 inchangés au 10⁻⁵ Å près. Test : η tenu à 0 donne la gaussienne, dérivées nulles. |
| 2026-12-20 | Série sur les profils cochés | Demande de l'utilisateur : « Fit series » ne porte plus sur tous les profils mais sur les profils cochés (visibles), dans l'ordre de la liste ; décocher les premiers fait partir la série d'un profil choisi. Il faut au moins deux profils cochés. Infobulle, aide et guide mis à jour. Tests : série sur 5 des 8 profils (0, 1 et 5 décochés), refus avec un seul profil coché ; le test de projet tient compte du profil masqué. |
| 2026-12-20 | T10.5 Version 1.1.0 | CI Linux et Windows vertes sur `le-bail` (bf06ed6). Version 1.1.0, fusion de `le-bail` dans `main` (avance rapide) et tag `v1.1.0` (accord de l'utilisateur) : la release publie l'AppImage et l'exe. **Phase 10 terminée** (T10.2b, référence GSAS-II, reste en attente de l'accord pour l'installation). |
| 2026-12-20 | Règle : pull requests | Décision de l'utilisateur : une branche par fonction et une pull request vers `main` en fin de fonction (CI dessus, fusion après validation), consignée dans `CLAUDE.md`. Branche `le-bail` supprimée (entièrement dans `main`). |
| 2026-12-20 | Plan nettoyé | Demande de l'utilisateur : tout ce qui reste ouvert est regroupé en tête du §3 dans « Reste à faire » (à faire, en attente, reporté, abandonné), sans les anciens numéros ; les cases ouvertes des phases 5, 6, 8 et 10 et l'ancienne section « Reporté à une version ultérieure » y sont fondues. Consigne de reprise de session mise à jour (ici et dans `CLAUDE.md`). |
| 2026-12-20 | Export JSON du Le Bail | Demande de l'utilisateur, branche `le-bail-export`. Bouton « Export… » du panneau Le Bail : fichier JSON (format `ringo-le-bail`, version 1) avec profil, réglages (pondération désormais gardée dans le résultat et le projet, champ facultatif), indices R (en %), χ²ᵣ, k, fond de Tchebychev, et par phase groupe d'espace, maille et volume, largeurs (σ et k·σ), réflexions (hkl, d, 2θ, FWHM, η, intensité) ; courbes sur 2θ : observé, calculé, fond, chaque phase, différence (`null` dans les régions exclues). σ(V) propagée par les contraintes de symétrie, corrélations négligées. Script `scripts/plot_le_bail.py` (numpy, matplotlib) : figure de style publication, axes 2θ/d/q. Test : cohérence calculé = fond + phase, σ(V) = 3a²σ(a) pour l'or, réflexion exclue signalée. Validé par l'utilisateur dans l'application ; CI Linux et Windows vertes ; version 1.2.0, PR #1 fusionnée, tag `v1.2.0` (accord de l'utilisateur). |
