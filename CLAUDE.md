# Ringo — consignes pour Claude

Application de bureau Rust/egui qui remplace PDIndexer pour **ajuster des pics de diffraction X
synchrotron déjà intégrés, affiner une maille** et, plus tard, en déduire la pression.

## Démarrer une session
1. Lire `PLAN.md` : « Reste à faire » (début du §3), périmètre (§1), décisions (§4), journal (§5).
   Prendre le premier point « À faire », sauf demande contraire.
2. En fin de tâche : mettre à jour « Reste à faire », ajouter une ligne au journal (date, tâche,
   ce qui reste), commiter (un commit par tâche), pousser si l'utilisateur l'a demandé, vérifier
   la CI.
3. Les valeurs de référence pour les tests sont dans `tests/data/REFERENCE.md`.

## Langues
- Conversation, `PLAN.md`, `tests/data/REFERENCE.md`, ce fichier : **français**.
- Code, commentaires, doc rustdoc, textes de l'interface, messages de commit, README : **anglais**.

## Règles métier (non négociables)
- **Jamais de décalage de zéro en 2θ** (ni paramètre affiné, ni option) : sur des données haute
  pression il est corrélé à la maille et fausse la pression. La 2θ vient de la calibration de
  l'intégration.
- Données : X synchrotron monochromatique, intégré, fichiers `.xy` (pyFAI, Dioptas), axe 2θ ou d.
  Pas de prétraitement (fond, lissage, Kα2…). Le fond n'existe que comme fond **local** dans le
  modèle de chaque pic.
- Fits pic par pic, comme PDIndexer : c'est le mode par défaut. Un mode **Le Bail** multiphase existe
  depuis la 1.1 (phase 10 de `PLAN.md`) ; même règle, pas de décalage de zéro ni de déplacement
  d'échantillon. Rietveld : hors périmètre.
- Comportement par défaut = celui de PDIndexer quand il est connu (ex. affinement de maille sur
  1/d² avec poids 1/sin²(2θ), voir `REFERENCE.md`) ; les améliorations sont des options.
- Priorités : fit de maille, passage rapide d'une structure à l'autre, réglage manuel de la maille
  (first guess). Les équations d'état viennent après.

## Unités et conventions numériques
- `f64` partout.
- Longueurs en **Å** (λ, d, a, b, c), volumes en **Å³**, q en **Å⁻¹** (q = 2π/d = 4π sin θ / λ),
  angles en **degrés** dans les types publics et les fichiers (2θ, α, β, γ), radians seulement à
  l'intérieur des calculs. Pression en **GPa**.
- λ lue dans les fichiers est en mètres (pyFAI, Dioptas) : convertir à la lecture.
- Noms explicites : `two_theta`, `d_spacing`, `wavelength`, pas d'abréviations obscures.

## Architecture
- `crates/ringo-core` (profils, axes, fits, EOS), `ringo-cryst` (maille, symétrie, CIF),
  `ringo-io` (lecture `.xy`, export) : **aucune dépendance graphique**.
- `crates/ringo-app` : seule crate qui dépend d'egui/eframe. Les calculs longs tournent hors du
  thread de l'interface.
- Bibliothèques : erreurs typées avec `thiserror`, pas de `panic!`/`unwrap` sur une entrée
  utilisateur ou un fichier. `anyhow` seulement dans l'application.
- Dépendances déclarées dans `[workspace.dependencies]` du `Cargo.toml` racine, puis
  `foo.workspace = true` dans les crates.
- `unsafe` interdit (lint du workspace).
- Données (base de cristaux, étalons EOS, facteurs de diffusion) dans `data/*.toml`, intégrées
  avec `include_str!`.

## Tests
- Toute fonction scientifique a un test : valeurs publiées, cas analytiques, ou valeurs PDIndexer
  du corpus (`tests/data/`). Comparaisons flottantes avec `approx` et une tolérance justifiée.
- Fichiers de test lus via `env!("CARGO_MANIFEST_DIR")` + chemin relatif vers `tests/data/`.

## Branches et pull requests
- Une branche par fonction (ex. `le-bail` pour la 1.1), jamais de développement de fonction
  directement sur `main`. Les petites retouches demandées en passant peuvent aller sur la branche
  en cours.
- Fin de fonction : ouvrir une **pull request** vers `main` (`gh pr create`) avec un résumé de la
  fonction et des tests ; lancer la CI dessus (Windows compris si fichiers, chemins ou fenêtres
  sont touchés) ; attendre la validation de l'utilisateur avant de fusionner.
- Après la fusion : supprimer la branche (locale et distante), puis tag de version si
  l'utilisateur le demande.

## Commandes
Si `cargo` est introuvable : `. "$HOME/.cargo/env"`.

```sh
cargo fmt --all
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
cargo run -p ringo-app
# Aperçu de l'interface en PNG (clair et sombre), sans ouvrir de fenêtre ; GPU nécessaire :
RINGO_PREVIEW_DIR=<dossier> cargo test -p ringo-app -- --ignored render_preview
```

Les trois premières doivent passer avant chaque commit. Les tests sont compilés optimisés
(`[profile.test] opt-level = 2` dans le `Cargo.toml` racine) : calculs numériques beaucoup plus
rapides, compilation un peu plus longue. Les builds de développement aussi (`[profile.dev]`
opt-level 1, dépendances opt-level 3) : `cargo run` est presque aussi rapide que la release
(fits ~40× plus rapides qu'en debug pur) ; première compilation ~8 min, recompilations de
quelques secondes. La CI (GitHub Actions) refait les mêmes
vérifications **sous Linux seulement** à chaque push sur `main` qui touche le code (les `.md` seuls
ne la déclenchent pas). Windows est lent (~11 min, minutes comptées double) : il ne tourne qu'à la
demande (`gh workflow run ci.yml`) et sur les tags de version `v*`. Le lancer avant une diffusion
ou après un changement qui touche aux fichiers, chemins ou fenêtres. Publier une version : monter
`version` dans `[workspace.package]`, commiter, puis pousser le tag `vX.Y.Z` ; les tags `vX.Y.0`
déclenchent `release.yml` (AppImage + `.exe` sur la page Releases), les versions correctives non.
Messages de commit en anglais, terminés par la ligne `Co-Authored-By` demandée par le système.