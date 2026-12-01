# NOVA (SN68) — laboratoire hors ligne

Outils de recherche **sans GPU** pour préparer une participation au subnet 68
de Bittensor ([metanova-labs/nova](https://github.com/metanova-labs/nova)) avant
d'engager du matériel ou des TAO.

> **Si vous reprenez le projet, lisez `docs/ETAT.md` d'abord.** Il dit où nous
> en sommes, quels chiffres ne pas réestimer, quelles voies la mesure a déjà
> fermées, et quels pièges ont déjà coûté des heures de GPU. Ce README décrit
> l'outillage ; `docs/ETAT.md` décrit la situation. Le journal complet est
> `docs/FINDINGS.md`, chronologique.

## Idée

Le concours de petites molécules (60 % des récompenses, un seul gagnant par
époque de 361 blocs) note 20 molécules avec Boltz-2 :
`score = (affinity_probability_binary − affinity_pred_value) / nb_atomes_lourds`.

Les validateurs publient tous leurs scores Boltz-2 sur une API publique
(score sharing). On s'en sert pour entraîner un **modèle de substitution sur
CPU**, qui sert à explorer la base combinatoire et à proposer des candidats.
Boltz-2 sur GPU ne sert ensuite qu'à confirmer une courte liste.

## Installation

```bash
./setup.sh
source .venv/bin/activate
```

## Utilisation

| Étape | Commande |
|---|---|
| Paramètres de l'époque en cours (réaction imposée, gène V, longueur CDR3) | `python -m scripts.epoch_info` |
| Télécharger tous les scores publiés (~280k molécules, ~1 h) | `python -m scripts.fetch_scores` |
| Statistiques : niveau des gagnants, réactions favorables | `python -m scripts.analyze_scores` |
| Déchiffrer les soumissions passées de chaque mineur (nœud archive + drand) | `python -m scripts.fetch_submissions --last 50` |
| Scores exacts des gagnants par époque, qui gagne | `python -m scripts.analyze_winners` |
| Idem pour les nanobodies (classement par somme de rangs BoltzGen) | `python -m scripts.analyze_nanobodies` |
| Construire le jeu d'entraînement | `python -m scripts.build_dataset` |
| Entraîner et backtester le modèle | `python -m scripts.train_surrogate` |
| Proposer 20 molécules pour une réaction | `python -m scripts.propose_molecules --reaction rxn:41` |
| Noter un lot avec Boltz-2 comme les validateurs (GPU ; CPU trop lent : >1 h 30 par molécule) | `python -m scripts.boltz_score --file inputs/kaggle_batch.csv --accelerator gpu` |
| Idem sur GPU Kaggle gratuit (recherche uniquement) : notebook autonome à importer dans Kaggle | `python -m scripts.build_kaggle_notebook` puis importer `notebooks/kaggle_boltz.ipynb` |
| **Nanobodies** : vérifier des séquences candidates avant de soumettre (CPU) | `python -m scripts.check_nanobody --file candidats.txt` |
| **Nanobodies** : jeu d'entraînement depuis l'archive (~10 min) | `python -m scripts.build_nanobody_dataset` |
| **Nanobodies** : entraîner le modèle et le backtester | `python -m scripts.train_nanobody_surrogate` |
| **Nanobodies** : proposer des séquences pour l'époque | `python -m scripts.propose_nanobody` |
| **Nanobodies** : noter un lot avec la BoltzGen des validateurs (GPU) | `python -m scripts.boltzgen_score --file inputs/kaggle_nanobody_batch.csv` |
| Idem sur GPU Kaggle : notebook autonome (nécessite le clone amont) | `python -m scripts.build_boltzgen_notebook` puis importer `notebooks/kaggle_boltzgen.ipynb` |
| **Mineur en mode observation** : journaliser à chaque époque ce qu'on *aurait* soumis | `python -m scripts.observe --watch` |
| Rejouer des époques passées en observation | `python -m scripts.observe --epochs 25996-26006` |
| État du journal d'observation | `python -m scripts.observe --report` |
| Lot GPU unique couvrant toutes les époques journalisées | `python -m scripts.observe --combined-batch` |
| Verdict réel d'un lot d'observation noté par BoltzGen | `python -m scripts.review_observation data/observation/batches/...` |
| **Cette machine mesure-t-elle ce que mesure le validateur ?** (à lancer avant tout) | `python -m scripts.doctor` |
| **Nos portes disent-elles ce que le validateur a dit ?** (36 acceptées, 1 refusée) | `python -m scripts.preflight --calibrate` |
| Cribler des candidats avant de soumettre : portes déterministes, PSH, Aggrescan3D | `python -m scripts.preflight --file candidats.txt` |
| **Les règles ont-elles bougé ?** (cible, seuils, catégories V vs dépôt amont) | `python -m scripts.check_config` |
| **Le mineur** (essai à blanc : rien n'est envoyé) | `python -m scripts.mine --once --wallet mon --hotkey default` |
| Le mineur, pour de vrai (archive-edit) | `python -m scripts.mine --wallet mon --hotkey default --live --strategy archive_edit` |
| Le mineur, ancien générateur chimeric | `python -m scripts.mine --wallet mon --hotkey default --live --strategy chimeric` |
| Vérifier la parité avec le validateur | `python -m pytest tests -q` |

## Fidélité au validateur

`nova_lab/` réimplémente les règles du validateur (résolution des noms
`rxn:R:A:B`, filtres RDKit, compatibilité Boltz, entropie, nouveauté par
rapport à l'archive) à partir du code amont au commit indiqué dans
`nova_lab/__init__.py`. `tests/test_parity.py` vérifie que les SMILES calculés
sont identiques à ceux de l'archive publique des validateurs. **À revérifier à
chaque mise à jour du subnet** (`nova_lab/config.py` reprend `config.yaml`).

## Résultats Boltz-2 (Kaggle, `results/`)

`kaggle_batch1` (T4, 32 bits, 4,2 min/molécule) :
- **Calibration** : corrélation 0,976 (Spearman 0,988), écart moyen 0,012 avec les
  scores publiés → notre Boltz reproduit fidèlement celui des validateurs.
- **Proposition rxn:33 du générateur** : total réel **1,13** pour 2,93 prédit ;
  moyenne 0,05 par molécule, sous la moyenne des molécules soumises (0,10).
  Spearman prédiction/réel ≈ 0,08 sur les 40 candidats : hors de la zone des
  données d'entraînement, le modèle de substitution ne vaut rien. Or la règle de
  nouveauté (Tanimoto < 0,5 avec l'archive) oblige justement à sortir de cette zone.

## Stratégies observées (époques 25956–26025)

**Molécules** (`scripts.analyze_winners`) : `zeromaj/nova` gagne 41 époques sur 51.
Score moyen par molécule 0,132 contre 0,074 pour les autres, à taille égale
(~24 atomes lourds) et à distance de l'archive égale (Tanimoto max ~0,35).
Ni astuce de taille ni stratégie au bord de la limite de nouveauté : une bien
meilleure sélection, vraisemblablement beaucoup d'évaluations Boltz par époque.

**Nanobodies** (`scripts.analyze_nanobodies`) : `frankji-groundcontrol` gagne
30 époques sur 56 (71 % des époques où il soumet), avec un seul hotkey et
100 % de soumissions valides, alors que **52 % de toutes les soumissions sont
invalides**. Il fait évoluer une même lignée (identité ~0,87 d'une victoire à la
suivante, CDR2 conservé, CDR3 réadapté à la longueur imposée). Les gagnants se
distinguent surtout sur les métriques de confiance (design_iiptm 0,48 contre 0,26,
PAE d'interaction 14 contre 20). La règle de nouveauté est bien plus souple que pour
les molécules (rejet à ≥ 95 % d'identité globale ou ≥ 85 % sur le CDR3) : on peut
optimiser localement autour des meilleures séquences connues, là où un modèle
appris sur les 9 000 séquences notées de l'archive reste dans sa zone de validité.

## Vérificateur de validité nanobody (`nova_lab/nanobodies.py`)

52 % des soumissions nanobodies sont rejetées par les validateurs. Le
vérificateur reproduit hors ligne, sur CPU, tous les contrôles qui ne demandent
pas de prédiction de structure : jeton nul, longueur, acides aminés, homopolymères,
di-répétitions, peptide signal, identité germinale humaine V/J (ANARCI),
gène V imposé par l'époque, classification VHH avec les résidus marqueurs IMGT
(H49 ∈ {E,Q}, H50 = R), cystéines canoniques H23/H104, longueur de CDR3 imposée,
et les signaux rouges de développabilité calculables sur la séquence
(longueur totale des CDR, longueur du CDR3).

**Non couvert** : les contrôles de développabilité structuraux (TNP : surface
hydrophobe, plaques de charge, compacité du CDR3 ; Aggrescan3D), qui exigent
une prédiction de structure. Une séquence acceptée ici est donc « valide
sauf rejet de développabilité ».

**Nuance sur la similarité à l'archive** : nous comparons à toute l'archive,
alors que le validateur ne compare qu'aux candidats retenus par son pré-filtre
par k-mers. Nous sommes donc plus stricts que lui ; cette similarité est
rapportée comme avertissement, pas comme rejet.

Dépendances supplémentaires : `abnumber`, `anarci` et le binaire `hmmscan`
(paquet HMMER). `tests/test_nanobody_parity.py` confronte le vérificateur aux
verdicts réels des validateurs sur les soumissions déchiffrées.

## Générateur de nanobodies

**Le modèle a du signal, contrairement au cas des molécules.** Un modèle
LightGBM par métrique, sur des descripteurs par région IMGT (composition,
hydropathie, charge, identité germinale) :

| Évaluation | Spearman sur la somme de rangs |
|---|---|
| Aléatoire (optimiste) | 0,94 |
| **Au sein d'une lignée** (régime du générateur) | **0,70** |
| Temporelle stricte, dans l'époque | 0,55 |

En test temporel, choisir par prédiction aurait désigné le gagnant réel de
**8 époques sur 14** (place médiane 1 sur 22 ; au hasard : place 10,5).
**Nuance capitale** : le modèle choisit la séquence de frankji dans 10 époques
sur 10 où il soumet. Il reconnaît donc d'abord une bonne lignée. Les 0,70
au sein d'une lignée disent qu'il discrimine aussi à l'intérieur, ce dont le
générateur a besoin, mais c'est plus faible.

**Deux générateurs** (`scripts.propose_nanobody`) :

1. **`chimeric`** (ancien) : greffe un CDR3 de l'archive sur une charpente
   compatible, mute les CDR, filtre et classe. Best iiptm : 0,446.
2. **`archive_edit`** (actuel, `--strategy archive_edit`) : prend une séquence
   **entière** de l'archive comme donneur, permute l'intérieur du CDR3
   (positions 3:-j_tail), diversifie CDR1/CDR2 si nécessaire pour passer
   l'unicité. Best iiptm live : **0,634**. Trois soumissions on chain le
   1er décembre 2026 (epochs 26673-26675).

Enseignements tirés des mesures :

- **L'archive est trompeuse.** 6 227 des 8 578 séquences non datées sont sous
  les seuils germinaux actuels (antérieures à la règle) et scorent mieux que les
  conformes. Les charpentes doivent venir des ~1 000 séquences conformes.
- **La fin du CDR3 est codée par le gène J.** La muter faisait échouer 285
  candidats sur 800 ; en la protégeant, le rendement passe de 48 % à 79 %.
- **La cohérence framework-CDR3 compte.** L'archive-edit préserve le couple
  framework+CDR3 du donneur ; la greffe chimeric le détruit, d'où un iiptm
  plus bas de 0,19 en médiane.

Les quasi-doublons (≥ 95 % d'identité globale, ou CDR3 ≥ 85 %) sont écartés
comme rejets certains ; les règles plus subtiles restent des avertissements.

**Validé par BoltzGen** (`results/boltzgen_batch2_epoch26025.csv`, 11 séquences
notées sur 2×T4 en 21 min, soit **1,9 min/séquence** — le coût par séquence
baisse avec la taille du lot) :

| | |
|---|---|
| Fidélité : notre classement contre celui des validateurs (6 séquences de calibration) | **Spearman 1,00** |
| Nos 5 candidats, dans un panier de 11 | rangs **36 à 64** |
| Les 6 soumissions réelles de l'époque 26025 | rangs **27 à 80** |
| Notre meilleur candidat | **3ᵉ sur 11**, 9 points derrière le gagnant réel |
| Prédiction du modèle contre rang BoltzGen réel, sur ces 5 candidats | **Spearman 0,31** |

Trois conclusions nettes :

1. **L'outil de mesure est bon.** Notre BoltzGen ordonne les 6 séquences de
   calibration exactement comme les validateurs. Ce qu'il dit d'une séquence est
   fiable.
2. **Les candidats sont compétitifs, pas gagnants.** Ils battent 3 des
   6 soumissions réelles, mais pas les deux meilleures (`design_iiptm` 0,58 au
   mieux contre 0,72). Nous aurions perdu cette époque de peu.
3. **Le modèle de substitution ne sait pas classer ses propres candidats**
   (0,31 sur 5 points, donc peu concluant mais loin du 0,70 intra-lignée). Il
   amène dans la bonne zone ; il ne désigne pas le meilleur. C'est le même mode
   d'échec que pour les molécules, en moins brutal.

**Expérience du volume** (`results/boltzgen_batch3_epoch26025.csv`, 40 candidats
échantillonnés sur 5 strates de prédiction + les 6 mêmes ancres,
46 séquences en 74 min soit **1,6 min/séquence**) :

| | |
|---|---|
| Meilleur candidat sur 40 | **rang 33** |
| Meilleure soumission réelle de l'époque | rang 45 |
| Candidats battant la meilleure soumission réelle | **1 sur 40** |
| Candidats battant la soumission réelle médiane | 13 sur 40 |
| `design_iiptm` : notre meilleur / le leur | 0,683 / 0,707 |
| `interaction_pae` de notre meilleur | **10,02, le plus bas du lot** |

**Le meilleur d'un lot de 40 atteint le niveau des gagnants** : il bat les
6 soumissions réelles, dont celle qui a gagné l'époque 26025. Sa lignée est
une variante évoluée de celle de QTTECH (CDR3 `AKFMHRIKDFDY` contre
`AKFPHRYKDFDY`), ce qui valide la stratégie de mutation locale.

**Trois réserves, à ne pas perdre de vue :**

1. **Un seul tirage.** La fidélité de calibration tombe à 0,94 ici, et les deux
   meilleures séquences de QTTECH se sont inversées (rang réel 31 → notre 52,
   34 → notre 45). Notre avance de 12 points est du même ordre que ce bruit :
   « aurait gagné » est plausible, pas établi. Il faut des répliques.
2. **Un sur 40, c'est mince.** La médiane des candidats est à 119, loin derrière.
   Le pipeline ne produit pas des gagnants, il produit un gagnant *possible*
   par lot de 40 — à rejouer sur plusieurs époques pour savoir si ça tient.
3. **Le modèle de substitution ne sert pas à choisir** (Spearman 0,26 sur
   40 points ; le meilleur candidat venait de la strate médiane). Les 40 points
   mesurés sont en revanche de quoi le réentraîner sur son angle mort.

**Réplique indépendante** (`results/boltzgen_batch3_rep2_epoch26025.csv`,
même lot de 46, nouveau tirage, 67,9 min soit 1,5 min/séquence) :

| | Tirage 1 | Tirage 2 |
|---|---|---|
| Fidélité au classement des validateurs (6 ancres) | 0,94 | **1,00** |
| Meilleure soumission réelle | 45 | 45 |
| **Notre meilleur candidat** | **33** | **34** |
| Candidats devant *toutes* les soumissions réelles | 1 | **2** |
| `design_iiptm` de notre meilleur | 0,683 | 0,719 |

**Le résultat tient.** Notre meilleur candidat (CDR3 `AKFMHRIKDFDY`) reste
premier du lot aux deux tirages, devant les six soumissions réelles dont celle
qui a gagné l'époque. Au second tirage son `design_iiptm` monte à 0,719, soit
le niveau du gagnant (0,714), et un deuxième candidat passe aussi devant tout
le monde.

**L'inversion du tirage 1 était bien du bruit** : au tirage 2, notre classement
reproduit exactement celui des validateurs sur les ancres (Spearman 1,00).

**Bruit de BoltzGen mesuré** sur les 46 séquences : Spearman 0,95 entre les deux
tirages, écart moyen de 14,5 places sur la somme de rangs, 0,028 sur
`design_iiptm` (jusqu'à 0,25 dans les cas extrêmes). C'est pourquoi les
validateurs moyennent plusieurs runs ; pour choisir entre candidats proches, il
faudra répliquer.

**Le modèle de substitution reste inutile pour trier** : Spearman 0,26 aux deux
tirages, à l'identique. Ce n'est donc pas du bruit, c'est une limite réelle.

**Conséquence opérationnelle** : 40 évaluations tiennent dans une époque de
72 min sur 2 GPU modestes (1,6 min/séquence, et le coût baisse encore avec la
taille du lot). Le concours nanobody est donc techniquement jouable avec un
matériel accessible — ce qui n'était pas le cas des molécules.

### Notebook BoltzGen (`scripts.build_boltzgen_notebook`)

Le scoring utilise **la BoltzGen embarquée par les validateurs**, pas celle de
PyPI, avec leur structure cible (8AOK, chaîne A, résidus 1..115), leur site de
liaison, leur protocole `nanobody-anything` et leurs échelles (step 2.0,
noise 0.88). Le notebook embarque cette source (~300 Ko compressés), la
structure et le code ; la MSA vient de jsDelivr vérifiée par empreinte, les
poids (~6 Go) de Hugging Face. Les noyaux cuEquivariance se désactivent d'eux-
mêmes sur T4 (capacité 7.5 < 8). Les 103 dépendances épinglées se résolvent.

**Exécuté sur Kaggle (2×T4) : 3,7 min/séquence.** Trois obstacles
d'environnement levés au passage : `MPLBACKEND` imposé par Kaggle, l'import de
`bittensor` par la BoltzGen de NOVA (substitut dans `kaggle/bittensor.py`), et
le `TOP` qui ne prenait que les premières lignes du lot.

**Fidélité mesurée** (`results/boltzgen_batch1_calibration.csv`, 2 séquences
dont on connaît les métriques publiées) :

| Métriques | Écart à la valeur publiée |
|---|---|
| `liability_score`, `liability_num_violations` | exact |
| confiance (`design_ptm`, `design_to_target_iptm`, `interaction_pae`, PAE min) | 0,004 à 0,18 |
| `design_iiptm` | ±0,02 à 0,05 |
| `plip_hbonds_refolded` | −4 sur les deux séquences |
| `plip_saltbridge_refolded`, `delta_sasa_refolded` | 0 à −3 ; −65 à +13 |

Les métriques d'interaction se calculent sur la **structure prédite**, et
l'étape de conception de BoltzGen est stochastique (aucune graine dans la
config du subnet). Notre run est donc un tirage de la même distribution,
là où les valeurs publiées sont une moyenne sur plusieurs validateurs — ce qui
explique que les métriques robustes (confiance, développabilité) collent et que
les métriques de comptage (PLIP, SASA) s'écartent. Ce sont précisément les
trois que le modèle de substitution prédit le moins bien. Pour classer des
candidats sérieusement, il faudra répliquer ou accepter ce bruit.

## Économie du subnet (`results/economics.txt`, mesuré le 1ᵉʳ nov. 2026)

Chiffres on-chain : 1 alpha émis par bloc, répartition 41 % mineurs / 41 %
validateurs / 18 % propriétaire (confirmée par le métagraphe, mineurs et
validateurs exactement à égalité), alpha à 0,0166 TAO, enregistrement à
0,026 TAO.

| | Par époque (72 min) |
|---|---|
| Pool des mineurs | 148 alpha |
| **Gagnant nanobody (40 %)** | **59,2 alpha = 0,985 TAO** |
| Gagnant molécules (60 %) | 88,8 alpha = 1,477 TAO |

Revenu du concours nanobody selon le taux de victoire, et coût GPU (40 évaluations
BoltzGen par époque demandent ~64 min de 2×T4, donc 2 GPU en continu) :

| Taux de victoire | TAO/jour | Coût GPU 2×RTX4090 | Coût GPU 2×A100 |
|---|---|---|---|
| 10 % | 2,0 | 0,06 TAO/jour | 0,19 TAO/jour |
| 30 % | 5,9 | idem | idem |
| 71 % (niveau de frankji) | 13,9 | idem | idem |

**Le seuil de rentabilité est à 0,3 % de victoires** (2×RTX4090) ou **1 %**
(2×A100) : une victoire tous les trois jours suffit à payer le calcul. Le coût
GPU est négligeable devant la récompense, quel que soit le prix du TAO.

**Trois réserves sérieuses :**

1. **La valeur est au prix de marché, pas garantie.** Le subnet émet
   7 184 alpha/jour mais ne reçoit que 16,5 TAO/jour. Le prix tient parce que
   les détenteurs conservent leur alpha, pas grâce à un flux entrant. Vendre une
   victoire (59 alpha) ne déplace le prix que de 0,0025 %, mais l'ensemble des
   mineurs vendant chaque jour représenterait 0,3 % du pool par jour.
2. **Le prix du TAO est incertain** : mes recherches donnent 250–260 $ fin
   octobre 2026, sans cotation fiable du jour. À vérifier avant de décider.
3. **Les versements passent par une API** (`payout.enabled`, UID 42) : les
   validateurs mettent tout le poids sur un UID relais, et Metanova reverse
   ensuite l'alpha à la coldkey du gagnant. Cela ajoute une dépendance à un
   tiers que nous n'avons pas auditée.

## Quelles tâches le subnet tire-t-il ? (`scripts.epoch_tasks`)

Le couple (gène V, longueur CDR3) sort du hash de bloc via `random.Random`, donc
sa loi découle de l'algorithme : une catégorie parmi quatre, puis un gène dans
la catégorie, puis une longueur uniforme dans 5..23. Vérifié sur 200 000 tirages
simulés.

| Gène V imposé | Fréquence | Charpentes conformes en archive |
|---|---|---|
| IGHV3-23 | 25 % | 392 |
| IGHV3-66 | 25 % | 298 |
| IGHV3-74 | 25 % | 177 |
| IGHV3-53 | 4,2 % | 77 |
| IGHV3-7 | 4,2 % | 50 |
| IGHV3-11 | 4,2 % | 52 |
| IGHV3-48 | 4,2 % | 44 |
| IGHV3-64 | 4,2 % | 23 |
| **IGHV3-43** | **4,2 %** | **4** |

Trois gènes occupent chacun une catégorie entière et sortent donc un quart du
temps ; les six de la catégorie V4 se partagent le dernier quart. La longueur de
CDR3 est uniforme (5,26 % par valeur).

**Nous sommes équipés pour 95,8 % des époques** (au moins 10 charpentes et
5 CDR3 de la bonne longueur). Le seul trou est **IGHV3-43**, tiré une époque sur
24, pour lequel l'archive ne contient que 4 séquences conformes. La fréquence
réelle observée sur mes 56 époques colle à la théorie (IGHV3-23 18 fois,
IGHV3-43 une seule).

Table complète par combinaison : `data/submissions/Q9NZQ7_epoch_coverage.csv`.

### Test sur le pire cas (époque 25989, IGHV3-43, CDR3 de 15)

4 charpentes seulement, combinaison marquée « non équipée ». Résultat :
**1 658 candidats valides sur 4 000** (41 %, contre 81 % sur une époque bien
couverte). **Le nombre de charpentes n'est donc pas la contrainte** : la
variation vient du CDR3, et 4 charpentes suffisent à en produire des milliers.
Mon seuil de 10 charpentes était mal choisi.

Deux différences réelles apparaissent en revanche :

- **Plus de collisions de CDR3** : 1 110 rejets pour CDR3 ≥ 85 % identique à
  l'archive, parce que seuls 79 CDR3 de longueur 15 existent et que les muter
  les ramène souvent sur un voisin connu.
- **Aucune marge germinale** : tous les candidats sortent à 82,8–83,8 %
  d'identité V, pour un seuil à 82. Les charpentes IGHV3-43 de l'archive sont
  elles-mêmes à la limite, donc la moindre mutation fait basculer.

**Verdict BoltzGen** (`results/boltzgen_batch4_epoch25989.csv`, 24 séquences
en 40,6 min) :

| | |
|---|---|
| Gagnant réel (frankji, rang vrai 15) | rang 27, `design_iiptm` 0,561 |
| **Notre meilleur candidat** | **rang 25**, `design_iiptm` 0,588 |
| Candidats devant *toutes* les soumissions réelles | 1 sur 20 |
| Candidats devant la médiane réelle | 14 sur 20 |

**C'est une égalité, pas une victoire.** Notre candidat passe devant, mais de
**2 places**, alors que le bruit de BoltzGen mesuré sur deux tirages est de
14,5 places en moyenne. Sur l'époque 26025 l'avance était de 11 à 12 places et
se reproduisait sur deux tirages ; ici nous n'avons qu'un tirage et un écart
dans le bruit. La conclusion honnête : **à parité avec le gagnant sur une époque
mal couverte**, ce qui reste un bon résultat mais n'est pas une victoire
démontrée.

Trois observations utiles :

- **La tâche était dure pour tout le monde** : frankji gagne cette époque avec
  0,561 de `design_iiptm`, contre 0,714 pour le gagnant de l'époque 26025. Le
  niveau requis baisse avec la difficulté, donc s'abstenir serait une erreur.
- **Diversité de charpente très faible** : 18 de nos 20 candidats partagent la
  même charpente (3 distinctes sur 4 disponibles). Si cette charpente avait été
  mauvaise, tout le lot l'aurait été. C'est le vrai risque de ces époques, et il
  ne se voit pas dans le rendement de validité.
- **Aucune marge germinale** : 82,8–83,8 % d'identité V pour un seuil à 82.
- Le modèle de substitution tombe à Spearman 0,13 ici (contre 0,26), confirmant
  qu'il ne sert pas à trier.

## Quand la configuration et la cible changent (`scripts.check_config`)

La cible **n'est pas tirée par époque** : elle est écrite en dur dans
`config/config.yaml` du dépôt amont, et seule l'équipe du subnet la change.
Les validateurs tournent avec un auto-updater qui tire `main` **toutes les
heures** (`auto_updater.py`, `UPDATE_INTERVAL = 3600`), donc un commit amont
devient la règle en vigueur dans l'heure, sans vote ni annonce on-chain.

Ce qui tourne par époque, c'est seulement la réaction imposée, le gène V et la
longueur du CDR3, dérivés du hash du premier bloc.

Historique réel des changements de cible nanobody (`git log` de
`config/config.yaml`, avril → octobre 2026) :

| Date | Cible nanobody | Jours depuis le précédent |
|---|---|---|
| 2026-04-10 | Q9NZQ7 | — |
| 2026-05-18 | P05231 | 38 |
| 2026-06-08 | P20809 | 21 |
| 2026-07-06 | P01584 | 28 |
| 2026-07-20 | P20809 | 14 |
| 2026-07-27 | P05231 | 7 |
| 2026-09-01 | P20809 | 36 |
| 2026-10-24 | **Q9NZQ7** (actuelle) | 53 |

Médiane 28 jours, extrêmes 7 et 53. La cible actuelle est en place depuis le
24 octobre 2026. La clé s'appelait `weekly_target` à l'origine et `docs/MINER.md`
dit « announced approximately 24 hours before change on NOVA's Discord channel
and are kept until further notice » : le rythme hebdomadaire d'origine s'est
nettement relâché, mais **le préavis utile reste le Discord, pas le dépôt**.

`scripts.check_config` compare notre configuration épinglée à celle du dépôt
amont et sort en code 1 dès qu'une valeur dont nous dépendons a bougé. À lancer
avant toute session GPU : si la cible nanobody change, l'archive, la MSA, le jeu
de données et tous les lots deviennent du matériel pour la mauvaise protéine.

## Mineur en mode observation (`scripts.observe`)

Avant d'engager du TAO, le mineur tourne à vide. `scripts.observe` ne touche
**ni portefeuille, ni chaîne, ni dépôt GitHub** : il lit les paramètres de
l'époque, fait tourner le générateur sur CPU, et écrit dans
`data/observation/journal.jsonl` ce qu'il aurait soumis (séquence, empreinte,
gène V imposé, rendement de validité, causes de rejet). Le champ `submitted`
vaut toujours `false` ; le chiffrement, la publication GitHub et l'ancrage sur
la chaîne ne sont volontairement pas dans ce fichier.

Chaque époque produit aussi un lot GPU (`data/observation/batches/`) qui
**entrelace nos candidats et les soumissions réelles de cette époque**. C'est le
point clé : BoltzGen est stochastique, et l'écart mesuré entre deux tirages des
mêmes séquences atteint une quinzaine de places sur 46 — des métriques venant de
deux runs différents ne sont pas comparables. Il faut donc noter les deux camps
dans le même run. Pour une époque en cours, les concurrents sont encore
chiffrés : le lot part avec nos seuls candidats, et
`scripts.observe --rebuild-batches` y réinjecte les rivaux une fois
`scripts.fetch_submissions` et `scripts.analyze_nanobodies` passés.

La cible ne change jamais (Q9NZQ7 / 8AOK), donc 21 runs Kaggle séparés seraient
du gâchis : `--combined-batch` réunit toutes les époques journalisées en un seul
lot, avec une colonne `epoch` que le scorer conserve. Les lignes y sont rangées
par profondeur et non par époque — premier tour : le meilleur candidat et le
meilleur rival de chaque époque ; deuxième tour : les deuxièmes. Un run
interrompu donne donc un verdict peu profond sur **toutes** les époques plutôt
qu'un verdict complet sur les premières. À profondeur 2, les 21 époques tiennent
en 84 séquences, soit ~5 h sur 2×T4 : une seule session Kaggle.

`scripts.review_observation` prend les scores BoltzGen d'un lot, applique le
classement du validateur (rang dense par métrique, somme des rangs) sur le pool
réellement noté, et dit à quelle place notre candidat serait arrivé. Il classe
**chaque époque séparément** quand le lot en couvre plusieurs, comme le fait un
validateur. `--summary` agrège les époques déjà jugées.

### Marche à suivre sur Kaggle

1. `python -m scripts.observe --combined-batch` puis
   `python -m scripts.build_boltzgen_notebook --batch data/observation/batches/Q9NZQ7_combined.csv --run observation_combined`
2. Importer `notebooks/kaggle_boltzgen.ipynb` dans Kaggle, régler *Accelerator*
   sur **GPU T4 x2** et *Internet* sur **On**.
3. Test rapide dans l'éditeur : mettre `TOP = 4` et **Run All** (~15 min, vérifie
   que les poids se téléchargent et que BoltzGen tourne).
4. Lot complet : remettre `TOP = None`, puis **Save Version → Save & Run All
   (Commit)**. Compter ~5 h ; le quota Kaggle est de 30 h de GPU par semaine et
   12 h par session, donc le lot passe en une fois.
5. Récupérer `scores_nanobody_observation_combined.csv` dans les *Output* du run,
   le placer dans `results/`, puis
   `python -m scripts.review_observation results/scores_nanobody_observation_combined.csv`
   et `python -m scripts.review_observation --summary`.

Pour approfondir : `--depth 4` donne 168 séquences. Le débit réel mesuré est
**1,5 min/séquence** (127,8 min pour 84 sur 2×T4) et non les 3,7 min d'un test
à 2 séquences dominé par le démarrage, donc le lot complet tient en **~4 h 20,
une seule session**. Un `RUN` différent est **obligatoire** à chaque lot,
BoltzGen reprenant sinon les résultats du répertoire existant au lieu de
recalculer.

Ce que cette boucle ne peut pas dire :

- la présélection dans le lot vient du modèle de substitution, qui ne trie pas
  (Spearman ~0,2) : notre meilleur candidat n'est probablement pas dans les
  4 envoyés au GPU ;
- seuls les rivaux portés dans le lot sont dans le pool, et seulement ceux que
  le validateur a lui-même acceptés ;
- la développabilité structurale reste invisible hors ligne, donc un candidat
  « valide » peut encore être refusé.

## Premier verdict BoltzGen sur 20 époques (`results/scores_nanobody_observation_combined.csv`)

84 séquences (2 candidats + les 2 meilleures soumissions réelles par époque),
notées en un seul run de 126 min sur 2×T4. BoltzGen a dédupliqué 2 séquences
identiques, d'où 82 notées et 20 époques jugeables.

**La mesure elle-même est fiable.** Chaque époque portait ses deux meilleures
soumissions réelles avec leur rang officiel : notre run les ordonne comme les
validateurs sur **17 paires sur 20 (85 %, p = 0,001)**. La ligne « Spearman
0,23 » du journal est un artefact de la calibration de `scripts.boltzgen_score`,
qui compare des sommes de rangs d'époques différentes, donc incomparables.

**Chiffres bruts :** 5 victoires nettes, 1 égalité, 14 défaites — 25 %,
IC 95 % [9 %, 49 %].

**Et ils sont faux.** En rejeu, le générateur voyait l'archive d'aujourd'hui,
donc des séquences soumises *après* l'époque observée :

- médiane ~40 % des donneurs de charpente réellement sélectionnés venaient de
  l'époque observée ou plus tard ;
- **23 des 40 candidats portent un CDR3 à 0,70–0,84 d'identité avec une séquence
  qui n'existait pas encore**, et plus proche du futur que de tout le passé. À
  0,84 on est juste sous le seuil de doublon de 0,85 : c'est de la copie.

Pour les cinq victoires :

| Époque | CDR3 du candidat | Identité au futur | Au passé | Verdict |
|---|---|---|---|---|
| 25998 | AGPSKGNTNFQH | 0,75 (ép. 25998) | 0,33 | contaminée |
| 25999 | GRLNIWIHQNMDV | 0,69 (ép. 25999) | 0,38 | contaminée |
| 26000 | SQTPFRYTPQFSFDY | 0,80 (ép. 26022) | 0,47 | contaminée |
| 26017 | DRYPYRYFPTQGMHEHFDY | 0,84 (ép. 26017) | 0,63 | contaminée |
| 26022 | AGPYYEGNRHNYFDY | 0,40 | 0,80 | **propre** |

**Taux de victoire honnête : 1 sur 20, soit 5 %, IC 95 % [0,2 %, 25 %].** La
mesure ne tranche plus rien : elle chevauche le seuil de rentabilité (0,3–1 %)
au lieu de le dominer. `propose()` prend désormais un `archive_cutoff` que
`scripts.observe` applique automatiquement en rejeu, et il faut une seconde
session GPU sur le lot non biaisé avant de conclure quoi que ce soit.

Effet mesuré de la troncature sur le second balayage des mêmes 21 époques :
candidats plus proches d'une séquence future que de tout le passé **3 sur 42
contre 24 sur 40** auparavant, et identité médiane au futur 0,38 contre 0,79 au
passé. Les trois restants ne peuvent plus être de la copie — le générateur
n'avait pas accès à ces séquences — c'est de la convergence fortuite. Le vivier
se resserre comme prévu : les donneurs de CDR3 de longueur 23 de l'époque 25997
tombent de 11 à 3, et le rendement de validité médian de 743 à 789 sur 1500
(stable), mais sur une base de donneurs bien plus étroite.

Deux détails trouvés au passage : une seconde collision d'époques (25998 et
26025 partagent aussi IGHV3-23/12, donc 26025 a perdu ses candidats à la
déduplication) ; et une fausse alerte sur `filter_cysteine`, les soumissions
réelles acceptées portant aussi des cystéines surnuméraires.

## Verdict sans biais sur 21 époques (`results/scores_nanobody_observation_cutoff.csv`)

Même protocole, archive tronquée à l'époque observée. 84 séquences notées en
127,8 min sur 2×T4, 84 sur 84 métriques calculées, 21 époques jugées.

**L'accord avec les validateurs se reproduit à l'identique : 17 paires sur 20
(85 %, p = 0,001)**, exactement comme sur le lot contaminé. L'outil de mesure
est stable.

**Victoires nettes : 5 sur 21, soit 24 %** (6 sur 21, 29 %, en comptant
l'égalité de l'époque 26019). IC 95 % [8,2 %, 47 %].

Le point décisif : **ce chiffre est le même que les 25 % du lot contaminé.**
La contamination gonflait les CDR3 individuels, pas le taux de victoire. Et les
cinq victoires sont propres, chacune plus proche de l'archive antérieure que de
toute séquence postérieure :

| Époque | CDR3 du candidat | Identité au passé | Au futur |
|---|---|---|---|
| 25998 | FTGRRGYQYFDY | 0,83 | 0,42 |
| 26003 | ARYGRPDIAVDRFDY | 0,73 | 0,47 |
| 26016 | ARQSSGTASANTETKFNQNFDY | 0,82 | 0,27 |
| 26020 | ATTGIFKSTGHTENGFDY | 0,78 | 0,33 |
| 26022 | LHGRYPHEKAEHFDY | 0,73 | 0,40 |
| 26019 (égalité) | SRYAYRYQPNQGSHHHFDY | 0,84 | 0,47 |

**Ce que gagne le générateur, c'est la variation serrée sur une lignée
existante** : 0,73 à 0,84 d'identité au passé, jamais une conception nouvelle.
C'était l'hypothèse formulée après la première victoire propre ; elle est
maintenant mesurée sur cinq.

Face au seuil de rentabilité de 0,3–1 % (`results/economics.txt`), même la
borne basse de l'intervalle, 8,2 %, est huit fois au-dessus.

Ce que ce chiffre ne prouve pas :

- le pool noté par époque ne contient que les **deux meilleures** soumissions
  réelles, pas le champ complet d'environ 30. Battre le n°1 et le n°2 au sens
  des rangs est un bon indice de victoire — nos métriques ordonnent comme les
  validateurs 85 % du temps, et les ~28 autres sont moins bien classés par les
  validateurs eux-mêmes — mais ce n'est pas une preuve ;
- la somme des rangs dans un pool de 4 n'est pas celle du champ complet ;
- c'est un **plancher** : 2 candidats sur ~800 valides, choisis par un modèle à
  Spearman 0,2 ;
- la développabilité structurale reste invérifiable hors ligne ;
- 21 époques, c'est peu.

## Le piège du modèle de substitution : il généralise dans le temps, pas d'un générateur à l'autre

Coûts d'entraînement mesurés : **1 min 45 s**, les deux backtests compris. Ce
n'était donc jamais le goulot — les ~20 min venaient du jeu de données (~10 min)
et du cache des régions (~10 min, désormais 0,6 s par rafraîchissement).

Et son backtest est très flatteur. Sur le **découpage temporel strict**
(entraînement sur les 9181 séquences d'avant l'époque 26002) :

- Spearman de 0,30 à 0,84 par époque, moyenne **0,55**
- son choix arrive en **place médiane 1 sur 22**
- il gagne **8 époques sur 14**, là où un tirage au hasard tomberait en place 10,5

Sur **nos candidats générés**, c'est l'inverse : Spearman **−0,20**, et son n°1
est notre meilleur candidat 4 fois sur 21 — moins bien que le hasard.

Les deux mesures sont justes, et la réconciliation est le point important : le
découpage temporel teste sur **les soumissions d'autres mineurs**, qui viennent
de la même distribution que l'entraînement. Nos candidats sont des greffes
mutées avec des CDR3 nouveaux, donc une autre distribution. Le modèle
**généralise dans le temps mais pas d'un générateur à l'autre**, exactement le
mode d'échec que le docstring du script signalait déjà pour les molécules
(« looked fine on a backtest and collapsed out of distribution »).

Conséquence : **ne jamais juger ce modèle sur son backtest.** Il reste un
pré-filtre de validité ; BoltzGen classe.

## Trois tests avant d'engager de l'argent — et le chiffre tombe de 48 % à 14–29 %

### 1. Aggrescan3D : le dernier verrou, et il mord (`data/aggrescan/aggrescan_results.csv`)

L'étape de développabilité du validateur exige **TNP *et* Aggrescan3D**
(`aggrescan_rejection` dans `utils/aggrescan3d.py`). A3D note la structure que
TNP a déjà produite, avec deux bornes : `a3d_average <= -0,68002724866200` et
`a3d_maximum <= 1,58023066762925`. Le scorer est celui vendu dans le dépôt du
filtre, compilé avec son FreeSASA 2.0.1 épinglé.

| | Rejets | Moyenne médiane | Pic médian | Pire pic |
|---|---|---|---|---|
| Soumissions réelles (contrôle) | **3/84 = 4 %** | −0,815 | 1,256 | 1,586 |
| Nos candidats | **33/84 = 39 %** | −0,790 | 1,342 | **3,209** |

Le contrôle est propre, donc le test est valide. **Nous échouons presque toujours
sur le pic** (31 cas sur 33), avec un pire cas à 3,209 contre un plafond à 1,580,
là où les soumissions réelles frôlent la borne sans la franchir. C'est la porte
que j'avais laissée non testée, et c'est la plus coûteuse.

### 2. Le champ complet, pas les quatre meilleurs

Les 48 % venaient d'un pool de 8 séquences. Le validateur classe le champ entier
— médiane 17 soumissions valides par époque, jusqu'à 35. Les métriques
officielles de **342 soumissions** sur nos 21 époques sont en cache, donc le
test est faisable hors ligne.

Le biais run-à-run est mesurable, puisque 84 rivaux ont été notés des deux
côtés : **quasi nul sur les métriques de confiance** (iptm, ptm, pae) et
légèrement **à notre désavantage** sur les liaisons hydrogène (−1 en médiane).

| Protocole | Victoires | IC 95 % |
|---|---|---|
| Pool de 8, sans porte (le chiffre précédent) | 10/21 = 48 % | [26 %, 70 %] |
| Champ complet, sans porte, brut | 7/21 = 33 % | [15 %, 57 %] |
| Champ complet, sans porte, biais corrigé | 9/21 = 43 % | [22 %, 66 %] |
| **Champ complet + les 2 portes, brut** | **3/21 = 14 %** | [3 %, 36 %] |
| **Champ complet + les 2 portes, biais corrigé** | **6/21 = 29 %** | [11 %, 52 %] |

**Le chiffre défendable est 14 à 29 %**, pas 48 %. Place médiane : 2ᵉ sur 18, et
**top 3 du champ dans 81 % des époques** — la compétitivité est systématique,
mais la première place ne suit pas toujours. Une époque sur 21 ne laisse aucun
candidat passer les deux portes.

Face au seuil de rentabilité de 0,3–1 %, même la borne basse de 14 % reste 14
fois au-dessus. Le projet tient, mais l'espérance de revenu se divise par deux
à trois.

### 3. Où nous perdons : les CDR3 courts

| Longueur CDR3 | Époques | Victoires | Place médiane |
|---|---|---|---|
| Court (≤8) | 3 | 1 | **9** |
| Moyen (9–16) | 9 | 2 | 2 |
| Long (≥17) | 9 | 6 | **1** |

Corrélation longueur/place : **−0,53**. Les CDR3 courts sont tirés environ une
époque sur cinq et nous y sommes mauvais. C'est la piste d'amélioration la plus
claire, et elle se mesure sans GPU.

## Le mineur (`scripts.mine`)

La boucle, dans l'ordre que les mesures imposent :

1. résoudre le gène V et la longueur de CDR3 de l'époque depuis la chaîne ;
2. **refuser de soumettre si la configuration du subnet a bougé**
   (`scripts.check_config`) — une cible changée rend tout candidat sans valeur,
   et les validateurs se mettent à jour toutes les heures ;
3. générer et garder ce que le vérificateur hors ligne accepte ;
4. écrémer par TNP, la porte de développabilité que le validateur applique
   avant de noter ;
5. **classer avec BoltzGen, pas avec le modèle de substitution.** `--scorer
   surrogate` reste possible mais journalise son coût : 14 % de victoires contre
   48 %, et 23 % pour un tirage au hasard ;
6. chiffrer en timelock vers le round qui s'ouvre à la limite de soumission,
   engager le pointeur sur la chaîne, puis publier le fichier sur GitHub.

**Le temps est une barrière dure** : la limite est la fin d'époque moins les 10
blocs sans soumission, moins 12 blocs de marge pour le chiffrement, le PUT
GitHub et l'extrinsic. Passé ce point l'époque est sautée, pas soumise dans le
vide.

**Rien ne quitte la machine sans `--live`.** Par défaut le mineur exécute tout,
écrit le fichier qu'il publierait, et s'arrête avant la chaîne et GitHub. En
mode réel il **publie d'abord, engage ensuite** : l'inverse du mineur de
référence, et l'inverse de ce que ce paragraphe disait jusqu'au 13 novembre.
L'époque 26172 a été perdue exactement comme ça — pointeur engagé, puis
HTTP 404 au PUT, donc une référence morte. Un fichier publié que rien ne
désigne est au contraire inoffensif.

Variables d'environnement, mêmes noms que le mineur de référence :
`GITHUB_REPO_OWNER`, `GITHUB_REPO_NAME`, `GITHUB_REPO_BRANCH`,
`GITHUB_REPO_PATH`, `GITHUB_TOKEN`.

### Quel GPU louer (`results/economics.txt`)

Mesuré : 3,18 GPU-min par séquence sur 2×T4. La capability du T4 est 7,5, donc
les noyaux cuEquivariance de BoltzGen se désactivent d'eux-mêmes (« Using
kernels: False ») ; à partir de 8.0 ils s'activent. BoltzGen prend **toutes** les
cartes visibles (`devices = torch.cuda.device_count()`) et les séquences sont
indépendantes, donc le débit monte linéairement avec le nombre de GPU.

Une époque fait 72 min, dont 66 utilisables après génération et marge de
soumission. Les facteurs de vitesse ci-dessous sont des **estimations** (FLOPs +
noyaux), pas des mesures : la première machine louée doit les mesurer.

| Configuration | Facteur | Candidats/époque | $/h | $/jour |
|---|---|---|---|---|
| 2×T4 (mesuré) | 1× | 41 | — | — |
| 2×RTX 4090 (mesuré live) | 3× | ~15/epoch | 0,88 | 21 |
| 4×RTX 4090 | 3× | 248 | 1,36 | 33 |
| 2×L40S | 4× | 166 | 1,98 | 48 |
| 2×A100 80 Go | 4× | 166 | 2,38 | 57 |
| 2×H100 SXM | 8× | 331 | 4,80 | 115 |

À 48 % de victoires, 20 époques par jour donnent ~2 400 $/jour : **la facture GPU
pèse de 0,7 % à 4,8 % du revenu.** Le coût par séquence n'est donc pas la bonne
variable à optimiser.

Ce qui compte, c'est la fiabilité : **une époque manquée coûte 120 $ en
espérance**, plus qu'une journée entière de l'écart de prix entre un hôte
bon marché non vérifié et un hôte fiable.

Et la vraie inconnue n'est pas le débit mais si les candidats au-delà du
quatrième servent. La courbe mesurée (meilleur de N contre les 4 meilleures
soumissions réelles) fait 14 % à N=1, 33 % à N=2, 33 % à N=3, 48 % à N=4 —
encore croissante, mais nos candidats partagent donneurs et lignée, donc elle
s'aplatit quelque part qu'on n'a pas mesuré. Acheter 331 candidats par époque
peut ne rien rapporter par rapport à 40.

### Le format de soumission, vérifié

`bittensor_drand.encrypt_at_round` renvoie l'enveloppe SCALE `UserData` complète
alors que le fichier doit contenir le ciphertext **nu** ; `nova_lab.timelock.encrypt`
retire donc l'enveloppe, ce qui le rend symétrique de `decrypt` — la fonction
qui a déjà ouvert de vraies soumissions de mineurs. `tests/test_timelock.py`
fait l'aller-retour complet : `ast.literal_eval`, `parse_file` (notre
reproduction de la validation du validateur), puis déchiffrement.

Essai à blanc sur l'époque 26133 : 600 candidats générés, 268 valides, 0 rejet
TNP, pointeur `.../bfd7e87d97281e67749a.txt` produit. Et le verrou tient —
drand répond **HTTP 425 « trop tôt »** sur le round de révélation, donc la
soumission est illisible par quiconque avant la limite.

## La porte de développabilité : testée, et elle ne nous bloque pas (`data/tnp/tnp_results.csv`)

**Correction d'une affirmation que j'ai répétée tout au long de ce dépôt.**
J'ai écrit que cette porte était « invérifiable hors ligne » et « nécessitait un
pipeline GPU ». C'est faux. Le filtre du validateur appelle TNP (Therapeutic
Nanobody Profiler, OPIG Oxford, BSD-3-Clause, installable par pip), qui prédit
la structure dont il a besoin avec NanoBodyBuilder2 — sur CPU, quelques secondes
par séquence. Les 168 séquences ont été profilées ici en une dizaine de minutes
sur 4 cœurs. Cette vérification était possible depuis le début, et les « 52 % de
rejets inconnaissables » que j'invoquais étaient mesurables tout du long.

Les seuils rouges de TNP correspondent exactement à la configuration du
validateur (L 20/39, L3 5/23, C 0,5634/1,6132, PSH 73,4039/155,4699, PPC 1,1853,
PNC 1,8838) : c'est la porte réelle, pas une approximation.

> **Le chiffre de PSH de cette section et des suivantes est à jeter**
> (§43 de `docs/FINDINGS.md`). Il a été mesuré par une installation dont
> l'étape DSSP échouait : TNP imprime une ligne d'erreur et rend une PSH
> calculée autrement. Sur l'installation que le validateur fait tourner —
> TNP au commit 29dcac7, le correctif `process_pdb` du filtre, `mkdssp` 3.1.4
> depuis `cmbi/dssp` — les 36 soumissions qu'il a acceptées à l'époque 26174
> lisent **toutes** sous son seuil de 89 (médiane 83,5, maximum 88,9), et
> l'écart-type d'une mesure est 1,74 et non 4,01. `python -m scripts.doctor`
> vérifie l'installation ; `python -m scripts.preflight --calibrate` vérifie
> qu'elle lit bien comme eux.

**Contrôle positif — les 84 soumissions réelles que les validateurs ont
acceptées : 0 rejet sur 84.** Le dispositif est donc valide, et ce qui suit veut
dire quelque chose.

**Nos 84 candidats : 2 rejets, soit 2,4 %.**

| Métrique | Drapeaux rouges (candidats) | (réels) | Médiane (candidats) | (réels) |
|---|---|---|---|---|
| Longueur CDR totale | 0 % | 0 % | 31 | 31 |
| Longueur CDR3 | 0 % | 0 % | 15 | 15 |
| Compacité CDR3 | 1,2 % | 0 % | 1,21 | 1,25 |
| Patches hydrophobes | 1,2 % | 0 % | 98,1 | 90,0 |
| Charge positive | 0 % | 0 % | 0,00 | 0,02 |
| Charge négative | 0 % | 0 % | 0,04 | 0,00 |

Les deux rejets sont `ARTHTGCASQGRGTTSNQQFDY` (compacité 1,65 > 1,61) et
`ARYPTYHERQRSFDY` (PSH 69,7 < 73,4). **Ni l'un ni l'autre n'était le meilleur
candidat de son époque**, donc le taux de victoire est inchangé : **48 % avant
comme après la porte**.

Le seul signal à surveiller est l'hydrophobicité de surface : notre médiane est
à 98,1 contre 90,0 pour les soumissions réelles, et 11 % de nos candidats sont à
moins de 10 % du seuil rouge contre 6 % des réels. La marge est réelle mais plus
mince que celle des concurrents.

Conséquence pratique : **passer les candidats par TNP avant de soumettre**, pour
4 s de CPU par séquence. Ça élimine gratuitement les ~2,4 % qui seraient rejetés.

## Confirmation à profondeur 4 : le goulot est le tri, pas la génération

168 séquences (4 candidats + les **4 meilleures** soumissions réelles par
époque), 267 min sur 2×T4, 168 sur 168 notées, 21 époques jugées.
`results/scores_nanobody_observation_depth4.csv`.

**L'accord avec les validateurs est maintenant solidement établi :** 4 rivaux
par époque donnent 118 paires comparables, et notre run les ordonne comme eux
sur **102, soit 86 % (p = 1,7×10⁻¹⁶, IC 95 % [79 %, 92 %])**. Troisième run
indépendant à donner 85–86 %.

**Taux de victoire selon le nombre de hotkeys** (pool re-classé à chaque fois,
candidats pris dans l'ordre du modèle de substitution, face aux 4 meilleurs
réels) :

| Entrées | Victoires | Taux | IC 95 % |
|---|---|---|---|
| 1 | 3/21 | 14 % | [3 %, 36 %] |
| 2 | 7/21 | 33 % | [15 %, 57 %] |
| 3 | 7/21 | 33 % | — |
| 4 | 10/21 | **48 %** | [26 %, 70 %] |

Et ce, **face à plus de rivaux qu'à profondeur 2** (top-4 au lieu du top-2) :
le taux monte de 24 % à 48 % alors que l'opposition s'est durcie. Le plateau à
k=3 est du bruit d'échantillon (±10 points à n=21) ; l'énoncé robuste est une
croissance monotone de 14 % à 48 % entre 1 et 4 entrées, **sans signe de
saturation**.

Les 10 victoires sont propres : chaque CDR3 gagnant est à 0,73–0,84 d'identité
de l'archive antérieure et à 0,23–0,58 de tout ce qui suit. La signature
« variation serrée sur une lignée existante » tient maintenant sur dix cas.

**Le résultat le plus important n'est pas le 48 %.** En décomposant :

| Sélecteur d'un candidat unique | Victoires |
|---|---|
| modèle de substitution | 14 % |
| tirage au hasard parmi nos 4 | 23 % |
| le meilleur des 4 selon BoltzGen | 48 % |

Le modèle de substitution choisit **moins bien que le hasard** : son n°1 est
notre meilleur candidat 4 fois sur 21 (19 %, contre 25 % attendu au hasard), et
le Spearman médian entre sa prédiction et la vérité au sein des 4 candidats est
**−0,20**. Il est légèrement nuisible comme sélecteur.

Donc **le générateur produit un candidat gagnant dans 48 % des époques, et notre
tri n'en trouve que 14.** L'écart n'est pas un problème de génération mais de
classement — et il se répare avec du GPU, pas avec des hotkeys : noter 4
candidats coûte 4 × 1,6 = 6,4 min de 2×T4 sur un budget d'époque de ~72 min, et
le budget permet d'en noter une quarantaine.

Ce que ça ne prouve toujours pas : le pool ne contient que les **4 meilleures**
soumissions réelles, pas le champ complet d'environ 30 ; la somme des rangs sur
8 séquences n'est pas celle du champ complet ; les 4 candidats sortent toujours
d'une présélection aveugle parmi ~800 valides ; la développabilité structurale
reste invérifiable hors ligne ; et 21 époques restent peu.

## Plusieurs hotkeys sous un même coldkey : quel avantage ?

**Mécaniquement, chaque hotkey est une entrée de plus.** `num_sequences: 1` et
les séquences en trop sont tronquées (`nanobody_validity.py`), l'engagement est
par hotkey, et le coldkey n'apparaît **que** comme destination de paiement
(`payouts.py`, résolu depuis le hotkey gagnant). Aucune déduplication ni
pénalité par coldkey. Donc k hotkeys = k séquences par époque = k tickets dans
un tirage où le gagnant prend tout.

**Et la valeur marginale est réelle, mesurée sur nos propres scores BoltzGen :**

| Entrées | Victoires | Taux |
|---|---|---|
| 1 (le choix du modèle de substitution) | 2/21 | 10 % |
| 2 (le meilleur des deux) | 5/21 | 24 % |

+14 points pour une seule entrée de plus. La raison est notre faiblesse, pas
notre force : la présélection est aveugle (Spearman 0,2), donc le choix du
modèle n'est souvent pas notre meilleur candidat. **Un second hotkey achète une
assurance contre notre propre erreur de classement.**

**Mais sur le subnet réel, la quantité ne paie pas.** Mesuré sur 61 époques
déchiffrées et 56 gagnants identifiés :

| Opérateur | Hotkeys simultanés | Soumissions | Victoires | Par soumission |
|---|---|---|---|---|
| uchiha0818 | 20 | 587 | 1 | 0,17 % |
| thomasvangurp | 13 | 384 | 5 | 1,3 % |
| bitty-labs | 9 | 194 | 2 | 1,0 % |
| saon-miner | 8 | 302 | 3 | 1,0 % |
| QTTECH2023 | 5 | 103 | 10 | 9,7 % |
| bboldpilot | 1 | 41 | 3 | 7,3 % |
| **frankji-groundcontrol** | **1** | **54** | **30** | **55,6 %** |

Corrélation entre hotkeys par époque et victoires : **−0,38**.

Ce n'est pas que leurs entrées soient gaspillées : vérifié, **tous les
opérateurs soumettent des séquences distinctes sur chaque hotkey** (ratio
unique/soumissions = 1,00 partout). Les 10 tirages par époque d'uchiha0818 sont
dix vrais tirages — et donnent une victoire en 58 époques. L'écart de qualité
par entrée face à frankji est d'un facteur **326**. Pour égaler par le volume
seul, il faudrait **476 entrées par époque** là où le subnet n'offre que
57 places de mineur.

Attention à la causalité : cette corrélation négative est confondue. Ceux qui
multiplient les hotkeys sont ceux qui n'ont pas de bon générateur et compensent
par le volume. Cela ne veut **pas** dire qu'ajouter un hotkey à un bon mineur
nuit — pour un mineur donné, k entrées valent toujours mieux qu'une.

**La vraie contrainte est que le subnet est plein.** `MaxAllowedUids = 64`,
`SubnetworkN = 64`, dont 7 validateurs, soit ~57 places de mineur.
S'enregistrer coûte **τ0,04** (trivial) mais déloge quelqu'un. L'immunité est de
5000 blocs ≈ 16,7 h ≈ 14 époques ; passé ce délai, comme le gagnant prend tout,
**une seule UID sur 64 a une incentive non nulle à un instant donné** (mesuré),
donc un hotkey qui ne gagne pas est une cible de désenregistrement. Le churn
observé le confirme : uchiha0818 n'a que 20 hotkeys mais a occupé 36 UIDs
distinctes, et même le hotkey unique de frankji est passé par 3 UIDs. (Le
tie-break exact du pruning est de la logique Bittensor cœur, non vérifiée ici.)

**Ce qui borne vraiment, c'est le GPU.** Une époque fait 361 blocs × 12 s ≈
72 min, moins la fenêtre de 10 blocs sans soumission. À 1,5 min/séquence sur
2×T4, on note ~40 candidats par époque. Des hotkeys en plus ne servent que si
l'on a autant de **bons candidats distincts** à y mettre, et ça s'achète en GPU,
pas en enregistrements. Nos candidats étant corrélés (mêmes donneurs, même
lignée), le k-ième meilleur rapporte de moins en moins.

Conclusion, maintenant que le lot `--depth 4` a répondu : la courbe monte de
14 % à 48 % entre 1 et 4 entrées sans saturer, donc les hotkeys supplémentaires
paient. **Mais ils ne font que contourner un sélecteur cassé.** Noter les
candidats sur GPU au lieu de les trier avec le modèle de substitution porte une
entrée unique de 14 % à 48 % pour 6,4 min de 2×T4 par époque. Réparer le tri
d'abord, multiplier les hotkeys ensuite — pas l'inverse.

## Le verdict du 15 novembre : le retard est de 0,21 d'iiptm, et il se mesure

**95 séquences notées par BoltzGen dans un seul run sur les époques
26299-26306 : 32 candidats greffés, 31 humanisés, et les 32 meilleures
soumissions réelles du champ.**

| bras | n | design_iiptm médian | interaction_pae médian |
|---|---|---|---|
| nos candidats (greffés, vivier frais) | 32 | **0,499** | 13,8 |
| humanisés depuis l'archive (piste 2) | 31 | **0,185** | 22,3 |
| le champ (4 meilleures par époque) | 32 | **0,710** | 9,2 |

Le vivier frais a fait passer nos candidats de 0,416 à **0,499** de médiane et
de 0,621 à 0,696 de maximum (§48-49 de `docs/FINDINGS.md`) : le seul levier
gratuit qui ait jamais produit un gain mesurable. L'humanisation de l'archive,
elle, est **réfutée** : elle ne conserve que 28 % de la liaison du donneur, et
la corrélation donneur → résultat est de +0,027.

Il reste **0,211 ± 0,007 d'iiptm** entre nous et le champ, soit 30 σ : c'est
hors de tout doute, et c'est le chiffre à battre.

**Mise à jour du 15 novembre (§51).** Un rafraîchissement complet du vivier
porte le nombre de donneurs **conformes** liant à 0,72 ou mieux de 20 à
**256**, la couverture des longueurs de CDR3 de 8 à **15 sur 19**, et le
meilleur donneur conforme de 0,65 à **0,788** — au-dessus du maximum du champ
dans le run ci-dessus. Sept des huit époques rejouées ont maintenant un donneur
au niveau du champ. Le mineur fait ce rafraîchissement lui-même avant de
générer (7,6 min sur les 72 d'une époque) au lieu de refuser l'époque. Ce que
cela change est le point de départ, pas le rendement de la greffe : le bras
`grafted` partait déjà de ce vivier, en moins frais, et perdait l'essentiel.

**Un avertissement sur la façon de lire ces runs.** Les comptages de victoires
par époque qu'affichaient les versions précédentes de ce fichier
(« 8 époques sur 8, dernière place ») ne sont **pas mesurables** : en notant
les mêmes 32 rivaux dans deux runs, le bruit d'une mesure d'iiptm ressort à
σ = 0,028, alors que deux rivaux voisins d'une même époque ne sont séparés que
de 0,014 — et nos deux runs ne s'ordonnent eux-mêmes que dans 60 % des paires.
Seules les médianes de bras, sur 31-32 séquences, portent une conclusion.

Ce n'est pas un problème de classement : `design_iiptm` est absolu, et les deux
distributions ne se chevauchent presque pas. Trois suspects sont écartés par les
données du run (§46 de `docs/FINDINGS.md`) : ce n'est **pas** la porte PSH
(Spearman +0,19, p = 0,30 entre PSH et liaison), **pas** le sélecteur (un oracle
parfait sur nos 32 candidats perdrait aussi les 8 époques), **pas** le budget
GPU (47 candidats tiennent dans une époque, nous en avons noté 4 par choix).

**C'est le générateur qui ne lie pas.** Et c'était déjà écrit au §40 : le taux de
production mesuré était de 1 sur 182 pour atteindre le niveau des gagnants ;
32 tirages donnent 0,18 gagnant attendu, et zéro est le résultat prévu.

**Les « 14 à 29 % » annoncés plus bas dans ce fichier sont donc faux** et n'ont
pas encore été retirés des sections qui les citent. Ils ont été mesurés sur les
époques 25996-26025, dont les gagnants lisaient 0,56 à 0,71, contre des
candidats issus de la lignée qu'on optimisait depuis des mois. Aujourd'hui le
*quatrième* rival de chaque époque lit 0,67 à 0,79.

Ce qui reste acquis : la porte de développabilité est fidèle, et les
8 candidats retenus seraient **acceptés** là où les onze soumissions de
production étaient toutes refusées. C'était la condition nécessaire. Mais être
accepté et finir dernier rapporte autant qu'être refusé.

## La porte PSH, réparée — et ce qu'elle change au choix du candidat

**La PSH n'était pas bruitée : notre DSSP ne tournait pas.** Détail complet au
§43 de `docs/FINDINGS.md`. Le résumé opérationnel :

- `mkdssp` 4.x refuse les modèles de NanoBodyBuilder2 ; TNP imprime une ligne
  d'erreur et rend quand même une PSH, calculée autrement. Le validateur
  construit la **3.1.4** depuis `cmbi/dssp` et applique à TNP le correctif
  `process_pdb` du filtre.
- Sur cette installation, les **36 soumissions acceptées** à l'époque 26174
  lisent toutes **sous le seuil de 89** (médiane 83,5, maximum 88,9, aucune
  au-dessus). L'écart-type d'une mesure est **1,74**, pas 4,01.
- Validé sur 296 soumissions dont on connaît le verdict (époques 26299-26306) :
  36 % des refusées dépassent 89 contre 8 % des acceptées, et le rapport est
  maximal **au seuil que le validateur utilise** (4,6× à 89 contre 2,3× à 87).
- Donc le plafond maison à 96 disparaît du mineur. La PSH est un **coût**, pas
  une porte : on mesure, on price P(refus), et on multiplie par la qualité
  prédite.

**Et le candidat recommandé change.** Re-mesurés sur 6 plis et deux runs
indépendants (`results/psh_candidates_v8v9.csv`, §45) :

| variante | run 1 | run 2 | moyenne | P(refus) | design_iiptm | espérance |
|---|---|---|---|---|---|---|
| **FR211Q→E** | 84,4 | 83,4 | **83,9** | **14 %** | 0,776 | **0,664** |
| FR320S→T+FR213D→E | 85,0 | 84,7 | 84,9 | 23 % | 0,691 | 0,530 |
| FR11Q→E | 88,1 | 83,2 | 85,7 | 32 % | 0,779 | 0,528 |
| FR210Q→K | 87,2 | 86,8 | 87,0 | 50 % | 0,780 | 0,390 |
| FR213D→E *(recommandé au §42)* | 88,6 | 88,7 | 88,7 | **66 %** | 0,784 | 0,267 |

Le candidat sur lequel ce dépôt s'était arrêté a **deux chances sur trois d'être
refusé avant d'être noté**. `FR211Q→E` offre la même liaison à 0,008 près — moins
d'un écart-type de mesure — pour 14 %, et c'est le seul qui lise bas aux deux
runs.

**Deux mises en garde sur ces chiffres.** Notre PSH lit **2 à 3 points sous**
celle du validateur (trois estimations concordantes, §45), donc un biais de +2
est appliqué partout où notre lecture rencontre un de leurs seuils. Et
l'écart-type d'une mesure est **2,7**, pas 1,74 : à trois plis la moyenne a un
écart-type de 1,6, donc **cette porte sépare « sûr » de « condamné » et ne
sépare pas 84 de 86**. Deux runs des mêmes 20 candidats s'accordent à
Spearman 0,64.

**Ce qui reste cassé, et que rien de tout ça ne répare :** à CDR3 18 le candidat
médian du générateur lit **100,6** là où le champ accepté lit 83,5, donc 15 %
seulement passent. Biaiser les mutations vers les résidus polaires a été
implémenté, mesuré, et **ne marche pas** : 14/100 contre 13/100 sous le seuil
(`results/psh_generator_ab_cdr3_18.csv`). La PSH est un score de *patch* sur une
structure prédite, pas une somme d'hydropathie. Le seul levier qui reste à CDR3
long est de mesurer plus de candidats et de prendre la queue — le meilleur de
ces 100 lit 74,7.

## Limites

- **Un outil présent et faux est pire qu'un outil absent.** Six pannes
  silencieuses ont été trouvées le 13 novembre, chacune ayant duré d'une semaine
  à un mois sans jamais produire de message d'erreur (§43). `scripts.doctor`
  existe pour ça et sort en code 1 ; à lancer avant toute session.
- Le modèle de substitution n'est pas Boltz-2 et ne généralise pas aux molécules nouvelles (voir ci-dessus).
- Le backtest ne choisit que parmi des molécules déjà soumises (et déjà
  plutôt bonnes) : c'est une indication, pas une preuve.
- Nanobodies : hors des lots déjà notés, la sortie du générateur est une
  prédiction, pas un score.
- **Tout rejeu sans `archive_cutoff` est optimiste** : le générateur grafte alors
  depuis des séquences postérieures à l'époque, ce qui a produit 4 des 5
  victoires apparentes du premier lot. Le seul taux de victoire exploitable est
  mesuré avec la troncature.
- La développabilité structurale **est** vérifiable hors ligne, sur CPU, et
  l'était depuis le début (TNP + Aggrescan3D, ~3,5 s par séquence). Ce que nous
  ne savons toujours pas, c'est pourquoi 64 % des refus du champ tombent : la
  PSH n'en explique que 36 %.
