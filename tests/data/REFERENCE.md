# Corpus de test — description et valeurs de référence

Fichiers fournis le 2026-12-17 (copiés depuis `~/Documents/example_diff/`). Même échantillon d'or
comprimé, mesuré au synchrotron sur un Eiger2 CdTe 9M, λ = 0.3738 Å.

## Profils (`xy/`)

| Fichier | Origine | Axe | Points | Plage | Particularités de format |
|---|---|---|---|---|---|
| `gold_dioptas.xy` | Dioptas (version Rust, « native backend ») | 2θ (°) | 3913 | 5.433 → 29.384° (pas 0.00612°) | En-tête `# wavelength_m: 3.738e-11` puis `# 2th_deg<TAB>I` ; séparateur **tabulation** ; flottants au format Rust `5.43e0`, `2.93e1` ; **intensités négatives** (fond déjà soustrait par Dioptas) |
| `gold_pyFAI.xy` | pyFAI | 2θ (°) | 2000 | 0.0079 → 31.688° (pas 0.01585°) | En-tête = géométrie PONI en JSON commenté (`"wavelength": 3.738e-11` en m), facteur de polarisation 0.99 ; ligne d'unité `#2th_deg        I` ; séparateur espaces, colonnes alignées |
| `gold_pyFAI_d.xy` | pyFAI | d (Å) | 2000 | 1.348 → 5388.8 Å (pas **2.695 Å**) | Même en-tête, ligne d'unité `#d_A            I` |

Fins de ligne LF dans les trois fichiers ; aucune colonne d'erreur.

### ⚠️ `gold_pyFAI_d.xy` n'est pas exploitable pour un fit
pyFAI a réparti 2000 points **uniformément en d** entre 0 et ~5400 Å (la limite des très petits
angles) : un point tous les 2.7 Å. Tous les pics de l'or (d de 0.68 à 2.30 Å) tombent dans le
**premier point**. Le fichier reste utile pour tester la lecture de l'en-tête `d_A`, et Ringo
devra **avertir** quand le pas en d est trop grossier par rapport aux pics attendus. Pour un vrai
test en d, il faut réintégrer avec une plage limitée (`radial_range`, par ex. 0.6 → 3 Å).

### Conséquences pour le lecteur `.xy` (T1.3)
- Deux sources de λ : `# wavelength_m: …` (Dioptas) et `"wavelength": …` dans le JSON PONI (pyFAI),
  toutes deux **en mètres**.
- Unité d'axe lue sur la dernière ligne de commentaire : `2th_deg`, `d_A` (prévoir aussi `q_nm^-1`,
  `q_A^-1`, `2th_rad` que pyFAI peut écrire).
- Séparateurs tabulation ou espaces multiples ; notation scientifique avec ou sans signe d'exposant.
- Intensités négatives possibles : σ = √I ne marche pas tel quel (voir T1.1, choix de la pondération).

## Structure (`cif/Au.cif`)
CIF minimal : a = 4.0782 Å (pression nulle), `F m -3 m` (n° 225), un atome Au en (0, 0, 0), pas de
liste d'opérations de symétrie ni de facteur de Debye-Waller : le groupe doit être reconstruit à
partir de son symbole. Bon cas test pour T3.0 / T3.4.

## Résultats PDIndexer (`pdindexer/`)

Fichiers : `res_pdindexer_gold.csv` (export « Save as CSV », version du 2026-12-17 15:00) et
`pdindexer_gold_fit.png` (capture de la fenêtre de fit).

### Réglages
| Réglage | Valeur |
|---|---|
| Profil | **`gold_dioptas.xy`** |
| λ | 0.3738 Å |
| Fonction | pseudo-Voigt symétrique (« Sym PV ») |
| Search Range | 0.1000 (°, 2θ) |
| Initial FWHM | non utilisé (case décochée, 0.1000) |
| Pattern decomposition | désactivée |
| Raies affinées | 9 : 111, 200, 220, 311, 222, 400, 331, 420, 422 (**511+333 décochée**) |

### Valeurs de référence
| Grandeur | PDIndexer |
|---|---|
| a | **3.976715 ± 0.000644 Å** |
| V | **62.888799 ± 0.030573 Å³** |
| P (Au, Fratanduono21, 300 K) | **16.033 GPa** |

Positions, erreurs, FWHM et intensités par raie : voir le CSV (« Observed X », 1σ). La colonne
« Calculated X » correspond à a = 3.976715 Å (maille appliquée au cristal après l'affinement).

### Algorithme d'affinement de PDIndexer (reproduit exactement)
Moindres carrés **pondérés sur Q = 1/d²** (cubique : Q = (h² + k² + l²) / a²), avec
- poids **w = 1 / sin²(2θ_obs)** (colonne « Weight » de la fenêtre ; vérifié à 10⁻⁵ près sur les
  9 raies) : cela revient à supposer la **même incertitude en 2θ pour toutes les raies**, propagée
  en Q. Les erreurs ajustées sur chaque position (« X Err ») ne sont **pas** utilisées ;
- erreur sur les paramètres = covariance × χ²_réduit (résidus pondérés / (n − p)), d'où
  σ(a) = 0.000644 Å, dominée par la dispersion entre raies ;
- σ(V) = 3a²·σ(a) en cubique.

Recalcul indépendant (Python) : a = 3.976715 ± 0.000644 Å, V = 62.888798 ± 0.030573 Å³. Ringo
doit retrouver ces valeurs à partir des positions du CSV (test de T4.4), et des positions proches
à partir de ses propres fits sur `gold_dioptas.xy` (test de T4.3).

Pistes d'amélioration à proposer dans Ringo (sans changer le comportement par défaut) :
pondération par 1/σ² des positions ajustées. Variantes testées sur ces données :
a = 3.977111 ± 0.000519 Å avec 1/σ_Q², σ_Q propagé depuis « X Err » (σ_Q = 2σ_d/d³,
σ_d = d·cot θ·σ_θ), ce qui revient au poids de PDIndexer × 1/σ(2θ)² (test de T4.4).
*Correction du 2026-12-17 : la valeur 3.976252 ± 0.000528 Å notée auparavant appliquait
1/σ(2θ)² directement sur Q, sans propagation, ce qui n'est pas cohérent.* La raie 200 tire la maille vers le haut (a = 3.9817 Å
seule), probablement par contrainte non hydrostatique.

### Fits de pics de Ringo comparés à PDIndexer (T4.3)
Mêmes réglages (pseudo-Voigt symétrique, fenêtre = position calculée du CSV ± 0,1°, fond linéaire,
poids uniformes). Écart Ringo − PDIndexer sur les positions :

| Raie | 111 | 200 | 220 | 311 | 222 | 400 | 331 | 420 | 422 |
|---|---|---|---|---|---|---|---|---|---|
| Δx (10⁻³ °) | +0,02 | +0,65 | +0,02 | +2,4 | +0,36 | +7,9 | +1,2 | +0,69 | +1,5 |
| Résidu relatif Ringo / PDIndexer (%) | 0,033 / 0,17 | 0,010 / 0,92 | 0,017 / 0,063 | 0,027 / 0,26 | 0,020 / 0,056 | 0,022 / 0,055 | 0,0016 / 0,025 | 0,013 / 0,058 | 0,0032 / 0,019 |

- 111 et 220 (fortes, isolées) : identiques à l'erreur près.
- Ailleurs, le critère de PDIndexer lui-même (« Mean squared relative residual », indépendant de
  l'échelle des intensités) est **plus bas pour Ringo sur toutes les raies** : PDIndexer garde le
  premier de ses onze jeux de valeurs initiales jugé suffisant, pas le meilleur. Sa fenêtre était
  aussi centrée sur la maille du moment, inconnue, et non sur la maille affinée du CSV.
- La colonne « Intensity » de PDIndexer n'est pas dans les unités du fichier (100 à 230 fois l'aire
  ajustée sur `gold_dioptas.xy`), et sa capture montre des pics deux fois plus hauts que le fichier
  (220 : ~6000 contre 2956) : PDIndexer transforme probablement le profil au chargement. Non élucidé ;
  les intensités ne sont pas comparées.

### Chaîne complète Ringo (T4.4)
Maille de départ a = 3.977 Å (réglage manuel), fits Ringo des 9 raies (réglages de PDIndexer),
puis affinement par défaut (1/sin²2θ) : **a = 3.976359 ± 0.000591 Å, V = 62.8719 ± 0.0280 Å³**,
soit 0,55 σ sous PDIndexer. L'écart vient des positions des raies faibles ou larges (voir T4.3).

### Ajustement Le Bail de l'or (T10.2)
Même profil, plage 5,6 → 29,2°, a = 3.977 Å et FWHM = 0,03° au départ, fond de Tchebychev à 6
termes, poids 1/y_obs (plancher : médiane de |y_obs|), stratégie complète :
**a = 3.97818 ± 0.00006 Å, Rwp ≈ 24,6 %, χ²_réduit ≈ 8,7** (poids uniformes : a = 3.97800 Å ;
départ à FWHM = 0,08° : même résultat). L'écart au pic par pic (+0,0015 Å) n'est pas une erreur du
moteur, juste sur profils synthétiques : **les raies n'ont pas une maille commune**. Maille
apparente de chaque raie, a(hkl) = d·√(h² + k² + l²), d'après les fits de pics de Ringo :

| Raie | 111 | 200 | 220 | 311 | 222 | 400 | 331 | 420 | 422 |
|---|---|---|---|---|---|---|---|---|---|
| a(hkl) (Å) | 3.97755 | 3.98174 | 3.97835 | 3.97795 | 3.97705 | 3.97723 | 3.97587 | 3.97552 | 3.97418 |
| FWHM (°) | 0.058 | 0.090 | 0.098 | 0.113 | 0.090 | 0.195 | 0.171 | 0.144 | 0.164 |

Les raies h00 sont décalées vers les grands a et plus larges : contrainte non hydrostatique. Une
maille unique et des largeurs de Caglioti isotropes ne peuvent pas suivre, d'où le Rwp élevé ; la
valeur Le Bail dépend alors de la pondération des raies (le profil pèse surtout les raies fortes
et larges, PDIndexer favorise les petits angles). Un modèle de largeurs anisotropes (Stephens) ou
de déformation de réseau dépendant de hkl corrigerait cela ; hors de la 1.1.

### Or, tungstène et néon : `au_w_neon_scan_015.xy` (T10.2)
Diffractogramme **synthétique** fourni par l'utilisateur (15ᵉ d'une série de 30 : compression d'un
grain d'or et d'un morceau de tungstène dans du néon jusqu'à ~50 GPa, issue d'un TP ; λ = 0.3738 Å,
en-tête `# lambda = 0.3738 A`, 2θ de 0 à 31.7°). Le néon, solide à partir du 4ᵉ ou 5ᵉ
diffractogramme, est très faible : seule sa raie 111 (11.133°) ressort, d'où a(Ne) ≈ 3.337 Å.
Dans le TP, la série est affinée en Le Bail avec `rietx` (Au + W, néon non modélisé, largeurs
U V W communes à l'instrument, plage 5–31.5°), la pression vient du volume de l'or (Vinet,
V₀ = 67.850 Å³, K₀ = 167.0 GPa, K₀′ = 5.9) et l'équation d'état du W attendue est V₀ ≈ 31.68 Å³,
K₀ ≈ 312 ± 17 GPa, K₀′ ≈ 3.5 ± 0.8 (Dewaele et al. 2004 : 31.724 Å³, 296 GPa, 4.30).

Ringo sur le scan 15 (départ Au 3.937, W 3.092, Ne 3.33 Å ; FWHM 0.05° ; 6 termes de fond ;
poids 1/y) : **a(Au) = 3.93529 Å, a(W) = 3.09124 Å, a(Ne) = 3.327 Å, Rwp = 3.3 %, χ²ᵣ = 0.58**
(P(Au) ≈ 24.5 GPa). Sans le néon : Au et W inchangés à 10⁻⁴ Å près, Rwp = 3.8 %. (Avant le
plancher d'intensité, des raies restaient bloquées à zéro : Rwp 3.9 %, a(Ne) = 3.352 Å.) Avec des largeurs communes, Au et W identiques mais le néon s'accroche à une
mauvaise position (3.231 Å) : une phase aussi faible a besoin de ses propres largeurs.

Essai sur toute la série (non conservé dans le dépôt, trop long) : affinements séquentiels
corrects jusqu'au 18ᵉ ; ensuite les largeurs d'une phase s'emballaient (FWHM de 5 à 10°, η = 1)
et la phase devenait une bosse large qui absorbait le fond et le néon. D'où la FWHM maximale
(1° par défaut) et l'option de largeurs communes.

### Encore à préciser (pour T7.2)
- Paramètres exacts de Fratanduono21 pour Au dans PDIndexer (forme de l'EOS, V0 ou a0 utilisé) :
  à relever dans le manuel ou le code source de PDIndexer.

## Reste à faire (optionnel)
- [ ] `gold_pyFAI_d.xy` réintégré sur une plage en d limitée.
- [ ] Fit PDIndexer de `gold_pyFAI.xy` (même échantillon, autre intégration) pour comparer.
