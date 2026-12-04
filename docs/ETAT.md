# Où en est le projet

> **Pour l'état des connaissances (ce qui est établi, ce qui a été retiré), lire
> d'abord [`SYNTHESE.md`](SYNTHESE.md).** Ce fichier-ci est la passation technique :
> environnement, pièges, code. Il a été corrigé le 4 décembre sur les points où il
> reprenait des valeurs prédites pour des mesures (§95-§97).

Passation pour le prochain agent. Mis à jour le 2026-12-03, branche
`claude/eloquent-feynman-ipdup2`.

**Sur l'état des tests, et ne pas s'y laisser prendre.** Dans un conteneur neuf
(dépôt fraîchement cloné, `requirements.txt` installé, rien d'autre) :
218 passent, 20 échouent, 15 en erreur. **Aucun de ces rouges n'est une
régression du code** : ils viennent tous de ce que `.gitignore` exclut `data/*`,
donc le cache d'archive (`data/archive/<cible>_regions.csv`) et les pièces de
nativité (`hmmscan`, `internal_data/human`) sont absents après chaque
reconstruction. Les modules touchés : `test_ptm_batch`, `test_calibration_batch`,
`test_learning_batch`, `test_regions_cache`, `test_analyze_target`,
`test_nativeness`, `test_repair_binder`, `test_parity`, `test_esm_surrogate`.
Le « 206 tests verts » des passations précédentes supposait une machine où ces
données avaient été régénérées. **Avant de conclure qu'un test est cassé, lire
son erreur : « No such file or directory: data/archive/… » n'est pas un bug.**
Et `scripts.nativeness.available()` d'abord, toujours (§6).

`docs/FINDINGS.md` est le journal complet, 108 sections, dans l'ordre
chronologique.

**§100 : « les gagnants font du hill-climbing » n'est pas soutenu sur la cible
vivante.** Mesuré sur 26 époques : les gagnants ne sont pas plus proches d'un
ancêtre que les non-gagnants (+0,000) et leur ancêtre n'est jamais leur propre
soumission. La prémisse du §94 tombe. Et la règle de doublon CDR3 ≥ 0,85 que le
générateur applique ne correspond à aucune falaise observée (≥ 0,95 : 86 %
notées pour 82 % de base) — cause inconnue, à trancher en exécutant le moteur de
recherche du filtre amont avant de rien relâcher.

**§99 : la couverture « 26/26 » du §96 est un artefact de validation.** Avec les
vraies portes, le repli chimeric rend de 0 à 1 221 candidats légaux (6 en 26663,
**0 en 26679**) ; 15 époques sur 23 seulement sont jouables par le chemin
éprouvé. Le lot `inputs/kaggle_replay_check.csv` (70 séquences, carnet
`notebooks/kaggle_replay_check.ipynb`, run `replay_check`) attend son passage GPU.

**Avant d'agir sur les replays (§95-§97) : lire le §98.** Leur `design_iiptm`
est la valeur *prédite* du meilleur de ~3 000 candidats, pas une mesure. Test
prospectif sur 3 330 séquences du champ : de N = 10 à N = 1000 la valeur
prédite monte de +0,034 et la valeur réelle de −0,0025 ; le gain réel du
surrogate (+0,013) est acquis dès N ≈ 30. « Gap fermé » et « 4 wins sur 26 »
ne sont donc pas établis. La mesure qui tranche : BoltzGen sur le lot
`gpu_batch.csv` du commit `3498067`, lecture écrite au §98.

**À lire avant tout le reste : les §91 et §92.** L'instrument n'avait jamais été
étalonné depuis la bascule de cible du 20 novembre ; il l'est depuis le
27 novembre, et **il est exact**. Sur sept séquences d'archive conformes aux
planchers, notre notation reproduit celle des validateurs à ρ = +1,000, décalage
médian −0,010, de 0,29 à 0,78, avec une `interaction_pae` qui colle à 0,03 près.
Conséquence : le « résultat central » du §2 est **rétabli**, et le verrou est
bien le générateur — des séquences soumettables de l'archive atteignent 0,787
quand les nôtres s'arrêtent à 0,446. Ce fichier-ci n'en est pas un résumé neutre : c'est ce qu'il faut
savoir pour ne pas refaire un travail déjà fermé par la mesure.

---

## 1. Le contexte en dix lignes

Laboratoire hors ligne (CPU) pour miner le sous-réseau Bittensor 68
(`metanova-labs/nova`), concours nanobody. Une époque dure 361 blocs (~72 min),
le gagnant prend tout, les soumissions ferment 10 blocs avant la fin.
`num_sequences: 1` — **une seule séquence par soumission**, donc rien à
diversifier à l'intérieur d'une soumission.

Une soumission franchit deux barrières puis est notée :

1. **Couche 1**, lue dans `config/config.yaml` amont : longueur 90-150, acides
   aminés valides, homopolymères ≤ 6, di-répétitions ≤ 4, pas de peptide signal,
   `enforce_vhh_hallmarks: true` (E/Q en IMGT 49, R en 50),
   `min_human_v_identity: 82`, `min_human_j_identity: 86`, gène V et longueur de
   CDR3 imposés par l'époque, unicité globale.
2. **Couche 2**, le filtre NOVA-nanobody-filter : diversité (Jaccard 5-mer < 0,9
   contre le top 50), nativité, développabilité.
3. **Notation** BoltzGen : rang-somme sur dix métriques.

**Le 1er décembre, le mineur a soumis pour la première fois.** Cinq
soumissions on chain (epochs 26673-26675 le 1er déc, 26685-26686 le 2 déc)
depuis un pod Lium 2×RTX4090, UID 48, stratégie `archive_edit`. Meilleur
iiptm soumis : 0,754 (epoch 26686, CDR3 21). **Le 3 décembre, le miner est
deregistered** — UID 48 perdu, pod Lium arrêté. Les résultats du validateur
pour 26685-26686 ne sont pas encore scorés (dernier epoch scoré du champ :
26684). Un jeton GitHub ne doit jamais passer par la conversation
(`docs/DEPLOY.md`, `docs/LIUM_DEPLOY.md`).

---

## 2. Le résultat central, et il change tout

**Le score des validateurs ne mesure pas la liaison biologique** (§77).

> **Suspendu le 27 novembre, rétabli le même jour (§91, §92).** Le doute était
> légitime : l'instrument n'avait jamais été étalonné sur cette cible, et 61H7
> — le liant cristallographique de la structure que la config nomme — y note
> 0,178, sous 92,9 % des soumissions de l'archive. Quatorze requêtes ont
> tranché : sur les sept séquences d'archive **conformes aux planchers**, notre
> notation reproduit celle des validateurs à ρ = +1,000 et −0,010 de décalage,
> jusqu'à 0,787. L'instrument ne déprime rien. Le 0,178 de 61H7 est une vraie
> mesure, et ce résultat tient.

Nous reproduisons le score exactement : leur build de BoltzGen vendorisée, leur
`design.yaml`, leur protocole `nanobody-anything`, leurs dix métriques, leur
structure, leur MSA, leur site de liaison. Les deux couches de barrières sont
reproduites aussi, la seconde en exécutant le code du filtre lui-même. **Il n'y
a aucun critère du validateur que nous ne sachions calculer.**

Mais une échelle de calibration de six liants cristallographiques d'IL-6, de
8/8 à 0/8 de recouvrement avec l'épitope de la config, donne
`Spearman(recouvrement, iiptm) = −0,232` — le mauvais signe. Le liant prouvé de
l'épitope exact (61H7, 4O9H) note 0,178 et 9 des 15 non-liants le dépassent. Un
VHH qui lie **une autre protéine** (PD-L1) est la mieux notée des ancres.

Deux conséquences à garder en tête en permanence :

- **chercher un liant réel est hors sujet.** Quatre impasses — §50 (la liaison
  ne voyage pas avec le motif), §68 (la greffe cristallographique est le pire
  bras), §72 (la conformation ne prédit pas), §73/§77 (le liant prouvé note sous
  les non-liants) — ne sont pas quatre échecs mais un seul : elles posaient
  toutes une question que l'instrument n'entend pas ;
- **le rang-somme n'est pas dix métriques mais une mesure en quatre copies.**
  `design_to_target_iptm`, `design_iiptm`, `interaction_pae` et
  `min_design_to_target_pae` corrèlent de 0,90 à 0,94 avec le rang-somme et de
  0,87 à 0,96 entre elles ; les six autres sont sous 0,30. On ne peut donc pas
  moyenner le bruit sur dix métriques.

Le problème est **une optimisation d'un objectif coûteux à évaluer** (2,2 min
la requête GPU), pas de la biologie structurale. Attention au vocabulaire : les
dix métriques sont **documentées, nommées et calculables**, et le §87 les
décompose une par une. Ce qui est opaque, c'est la carte séquence → valeur
**sans lancer BoltzGen** — et pour `design_ptm` nous savons en partie la faire.
J'ai écrit « boîte noire » dans un sens trop large et cela a retardé la
décomposition qui a trouvé le levier du §87.

---

## 3. Les chiffres à ne pas réestimer

| grandeur | valeur | où |
|---|---|---|
| bruit d'une mesure **entre runs** | 0,0121 (ancienne cible, 248 répétitions) ; 0,0133 (cible vivante, 8 répétitions) | §78, §80 |
| biais entre runs | −0,0008 : les runs sont bruités, **pas** biaisés | §80 |
| bruit **à l'intérieur** d'un run | ≤ 0,006 | §77 bis |
| écart typique entre rivaux dans une époque | 0,014 | §49 |
| effet du choix du CDR3 à charpente fixe | écart-type 0,0218 | §77 |
| effet d'une **permutation** de l'intérieur du CDR3 | écart-type 0,0600, moyenne signée −0,004 (38 permutations) | §90 |
| meilleur iiptm jamais mesuré sur la cible vivante | 0,4457 sur 311 séquences uniques, **mais non soumettable** (V 79,6 < 82) | §90 |
| meilleur iiptm **soumettable** sur la cible vivante, par nous | **0,3869** | §90 |
| meilleur iiptm d'une séquence **conforme de l'archive**, vérifié par nous | **0,787** | §92 |
| fidélité de l'instrument sur la cible vivante, séquences conformes | ρ **+1,000**, décalage −0,010, pae +0,03 (n=7) | §92 |
| séquences conformes dans l'archive P05231 | **4 317**, médiane **0,724**, 61,5 % au-dessus de 0,70 | §91 |
| meilleur iiptm **soumis live** (archive-edit, CDR3 21) | **0,754** | 2 déc. |
| meilleur iiptm **soumis live** (archive-edit, CDR3 20) | **0,634** | 1er déc. |
| meilleur iiptm **soumis live** (archive-edit, CDR3 10) | **0,632** | 1er déc. |
| meilleur iiptm **soumis live** (archive-edit, CDR3 5) | **0,258** | 1er déc. |
| iiptm **validateur** epoch 26673, notre 1er score | **0,643** (rang 30/30) | §93 |
| winner moyen du champ (22 epochs) | **0,823** | §93 |
| médiane du champ (22 epochs) | **0,796** | §93 |
| top 3 repos : QTTECH, saon-miner, thomasvangurp | 6, 6, 5 wins sur 22 | §93 |
| **replay offline baseline** (22 epochs, mode cpu) | médiane **0,770** prédit, place médiane ~30, **0 wins** | §95 |
| **replay chimeric_v1** (26 epochs, fallback chimeric) | médiane **0,767**, **26/26 jouables**, meilleur place **7** | §96 |
| gap au champ (prédit surrogate) | **−0,031** | §95-96 |
| epochs inaccessibles au générateur (archive-edit seul) | **10 sur 22** (45 %) → **0** avec chimeric fallback | §95-96 |
| part du top 24 de la cible qui passe la couche 1 | **12 sur 24** | §90 |
| transfert entre cibles, métrique d'**interface** | **ρ = +0,003 ± 0,15** | §80 |
| transfert entre cibles, `design_ptm` (repliement du monomère) | **ρ = +0,487** | §87 |
| coût d'une requête | 2,0 à 2,2 min sur 2× T4 | §77, §80 |

**Tous les ρ de validation croisée de ce dépôt sont des majorants, pas des
estimations** (§89). Deux fois le prospectif a démenti la validation croisée, et
deux fois il a donné **le même 0,145** : §83 (croisée 0,260) et §89 (croisée
0,661). Le regroupement par Jaccard empêche les quasi-jumelles de traverser un
pli, mais pas la distribution d'entraînement de différer de celle du
déploiement — notre jeu est dominé par nos propres familles de candidats. **Ne
jamais agir sur un ρ croisé sans l'avoir confirmé en prospectif.**

**Comparer entre runs est beaucoup moins fiable qu'à l'intérieur d'un run.**
C'est pourquoi `scripts/build_arms_batch.py` impose que tout ce qu'on veut
comparer tienne dans un seul run. Ne pas contourner cette règle.

---

## 4. Le substitut : état et plan

`scripts/train_score_surrogate.py`. Il prédit `design_iiptm`, d'où le rang-somme
découle à ρ −0,92. Validation croisée **par grappes** (Jaccard 5-mer ≥ 0,80,
union-find) : une charpente entière est toujours d'un seul côté du pli.

**Le chiffre opératoire est ρ ≈ 0,145 en prospectif** — pas 0,25, et pas 0,58. Le §78 annonçait 0,580 sur
l'ancienne cible ; le §83 a montré que c'était de l'**amplitude**, pas de la
prédiction. Cette cible mélangeait des conceptions de novo (mauvaises) et des
donneurs d'archive (bons), d'où un rapport signal/bruit de 15,6 ; restreinte à
la bande réaliste elle donne ρ 0,243, et la cible vivante donne 0,260. Les deux
concordent.

| | requêtes | ρ (bande réaliste) | part de l'écart hasard→oracle captée sur 30 candidats |
|---|---|---|---|
| ancienne cible | 1 490 | 0,243 | — |
| cible vivante | 273 | **0,260** | **18 %**, soit +0,55 écart-type |

Et il **ne grandit presque pas** avec les requêtes : 0,235 à 132, 0,260 à 202.
La limite n'est pas la quantité de données, c'est que nos descripteurs ne
captent pas ce que fait l'oracle à l'intérieur d'une bande étroite. La « courbe
d'apprentissage » du §80 bis (200 requêtes → 0,42) est **invalidée** par le même
artefact d'amplitude.

Un **test prospectif** a été fait (§83) et il est négatif : 25 séquences choisies
par le substitut contre 45 choisies pour la couverture, p = 0,209, et
ρ(prédit, obtenu) = +0,145 sur 70 séquences réellement nouvelles. Les deux
meilleures du lot venaient du bras couverture. **Une validation croisée à 0,25
ne se traduit pas en choix fiables.**

Structure à retenir : le substitut prédit le couple (séquence, cible). La cible
change chaque **semaine** (§80 : transfert ρ +0,003 pour l'interface ; mais
§87 : ρ +0,487 pour `design_ptm`, qui n'implique pas la cible et se mutualise),
les contraintes d'époque
chaque **époque**. Il se rachète donc par semaine.

### Le levier dominant est le GPU, pas le substitut

Comparaison sur la distribution de la cible vivante, où l'écart typique entre
rivaux (0,014) vaut 0,35 écart-type :

| | gain |
|---|---|
| passer de 30 à 100 candidats interrogés | **+1,19 écart-type** (3,4 écarts-rivaux) |
| le substitut, 1 choisi parmi 30 | +0,55 écart-type (1,6 écart-rival) |

Le GPU vaut **environ deux fois** le substitut. Le §78 affirmait l'inverse (« un
facteur 100 ») : c'est faux, et c'était fondé sur le ρ gonflé.

## 5. La cible vivante

`nova_lab/config.py` : `P05231` (interleukine-6), structure `4O9H`, chaîne `A`,
`res_index 21..186`, site `24,77,80,82,131,184..186`. Vérifié par
`scripts/analyze_target.py` (§73, §75) :

- `label_seq_id = auth + 2`, décalage unique. **La config est en numérotation
  mmcif canonique**, qui est celle que BoltzGen attend pour `res_index` ;
- la fenêtre couvre exactement les 152 résidus observés, deux boucles
  désordonnées absentes (label 51-62 et 107-108), hors épitope ;
- **8/8 du site sont au contact** du Fab co-cristallisé, 2,67 à 4,00 Å ;
- le site est l'empreinte de la **chaîne lourde** : 6 des 8 touchés par H seule,
  et les 7 résidus que seule la chaîne légère touche sont exclus. La géométrie
  demandée est donc atteignable par un domaine unique.

`python -m scripts.analyze_target` refait toute cette analyse sur n'importe
quelle cible, plus le relevé PDB des liants connus et les mutations hors CDR qui
rendraient chacun soumettable. **À lancer en premier à chaque changement de
cible** — c'est le §5 du guide amont, et c'est gratuit.

---

## 6. Pièges qui ont déjà coûté

- **Une constante survit à un changement de cible, et ça a mordu deux fois.**
  La deuxième (§90) a coûté une heure de GPU : `build_scramble_batch.py` tirait
  ses donneurs d'une liste de fichiers nommée `LIVE_TARGET_RUNS`, écrite avant
  la bascule du 20 novembre et devenue fausse ce jour-là sans que rien ne le
  dise. Dix séquences du champ choisies pour leur iiptm de 0,715-0,795 **sur
  PD-L1** notaient 0,145-0,224 sur IL-6, et 40 des 56 séquences du lot ont été
  payées sur une prémisse vide. La cause racine : **les CSV de `results/`
  n'enregistraient pas la cible**. Désormais `boltzgen_score` écrit une colonne
  `target`, `nova_lab/provenance.py` porte la table des quinze fichiers
  antérieurs (établie sur deux signatures, pas sur la date de commit, qui ne
  prouve rien dans le sens utile), et `assert_current_target()` refuse tout
  fichier dont la cible n'est pas établie. **À appeler dans tout constructeur
  de lot qui puise une séquence, un score ou une ancre dans l'historique.**
- **Une constante survit à un changement de cible.** `TARGET = "Q9NZQ7"` était
  en dur dans `boltzgen_score.py` alors que quatre autres valeurs venaient de la
  config : 6 min de GPU perdues au milieu d'un run de 2 h, parce que le nom ne
  sert qu'à construire un chemin et ne casse rien en local.
  `verify_boltzgen_notebook` compare désormais le `TARGET` de la copie
  **embarquée** au `MSA_NAME` du carnet, et `tests/test_target_switch.py` scanne
  les fichiers de la charge utile.
- **BoltzGen nomme ses entrées par l'empreinte SHA-256 de la séquence.** Une
  séquence répétée dans un lot est **une** mesure payée deux fois. Mon premier
  lot de calibration avait 3 répliques par ancre et aurait gâché un tiers de
  l'heure GPU. `verify_boltzgen_notebook` le détecte.
- **`hmmscan` absent fait passer la couche 1 pour « indisponible » sans que
  rien ne s'arrête.** Le lot du §90 a été construit sans lui : ses 56 lignes
  `layer1` disent « ANARCI did not return exactly one heavy-chain domain », et
  personne n'a su avant le 27 novembre que son record (0,4457) avait une
  identité V de 79,6 pour un plancher à 82 — donc n'était pas soumettable, ni
  lui ni aucune permutation de sa charpente. Sur le top 24 de la cible,
  **12 séquences sur 24 ne passent pas la couche 1**. Un vivier trié sur
  l'iiptm seul est à moitié inutilisable. `apt-get install -y hmmer` après
  `apt-get update` remet `regions()` et `germline_identity()` en marche ; sans
  lui, **filtrer la couche 1 avant l'iiptm est impossible, et tout choix de
  donneur est suspect**.
- **Le filtre de nativité ne lève pas quand une pièce manque** : il répond
  `hard_reject=True` pour **tout**, y compris pour des soumissions acceptées.
  Arrivé deux fois (`internal_data/human` au §69, puis `abnumber`/`anarci` au
  §73). `scripts.nativeness.available()` vérifie chaque pièce par son nom.
  **Toujours l'appeler avant de conclure quoi que ce soit d'un refus.**
- **Le conteneur est éphémère** et perd tous les paquets pip.
  `pip install --ignore-installed wheel -r requirements.txt` (le drapeau est
  nécessaire : `wheel` vient de Debian sans fichier RECORD et pip abandonne
  sans lui). Détails dans `docs/DEPLOY.md`.
- **Jaccard 5-mer ≥ 0,90 est la règle du validateur, pas un seuil
  anti-fuite.** Deux permutations d'un même CDR3 sont à 0,854 : distinctes pour
  le subnet, jumelles pour une validation croisée. Un ρ de 0,627 est tombé à
  0,580 en passant le regroupement à 0,80.
- **La recherche RCSB rend une limitation de débit sous forme de résultat
  vide**, pas d'erreur — ce qui se lit « cette protéine n'a aucun liant connu ».
  `scripts/analyze_target.py` réessaie et rapporte un vide persistant comme un
  échec réseau.
- **Un échantillon pris dans une seule bande de score atténue par restriction
  d'étendue.** Le lot de transfert stratifie sur huit bandes pour cette raison,
  et un test le vérifie.

---

## 7. Discipline de mesure en vigueur

Elle a attrapé plusieurs de mes propres erreurs ; la garder.

- **Écrire les seuils de lecture avant le run**, dans le docstring du module qui
  construit le lot, et une fonction `analyse` / `verdict` testée sur un
  aller-retour synthétique. Voir `scripts/build_transfer_batch.py` : le verdict
  ne pouvait pas être choisi après coup. Fait de même aux §72, §74, §79.
- **Un témoin dans chaque lot.** Le bras `scramble` du §74 (même charpente, même
  composition de CDR3, ordre mélangé) a donné le bruit intra-run qu'on n'avait
  jamais mesuré. Le bras `repeat` du §79 a donné le bruit de la cible vivante.
- **Vérifier la provenance des séquences avant de construire le lot.** Tout
  score historique qui a servi à *choisir* une séquence doit porter la cible
  vivante : `nova_lab.provenance.assert_current_target(paths)`. C'est gratuit,
  et son absence a coûté une heure de GPU au §90. `verify_boltzgen_notebook` ne
  le fait pas : il vérifie la charge utile, pas la question posée. Un lot peut
  être techniquement parfait et poser une question qui n'existe plus.
- **Vérifier le carnet en local avant l'upload** :
  `python -m scripts.verify_boltzgen_notebook <carnet> --batch <lot> --run <nom>`.
  Il a attrapé les deux pannes les plus chères du projet.
- **Consigner les réfutations aussi soigneusement que les résultats.** Plusieurs
  sections de FINDINGS sont des retraits (§52, §57, §58, §61, §77 bis, §78).

---

## 8. Ce qui est fermé par la mesure — ne pas rouvrir sans raison neuve

| voie | verdict | où |
|---|---|---|
| conception BoltzGen de novo | borne 0,698, sous le vivier de donneurs | §64 |
| ODesign en de novo | fermé | §65 |
| greffe d'un motif cristallographique sur notre charpente | 0,338, le pire bras | §68 |
| crible conformationnel sur CPU | tous les \|ρ\| ≤ 0,041 | §72 |
| garder la charpente du liant, redessiner le CDR3 | non soutenu, p = 0,84 | §77 |
| descripteur unique prédisant le score | tous \|ρ\| ≤ 0,19 | §77 |
| réutiliser les requêtes d'une cible sur une autre, pour l'interface | ρ = +0,003 | §80, §82 |
| une représentation de séquence plus riche (ESM-2) | égale les 3-mers partout | §86 |
| `design_ptm` comme cible de substitution | prospectif ρ +0,145, iiptm en baisse | §89 |
| « permuter le CDR3 donne une jumelle diverse **au même score** » | faux : déplacement 10× le bruit intra-run, 29/38 permutations au-delà | §90 |
| la permutation du CDR3 à 0,70-0,79 | **impossible à poser** : 0 séquence sur 311 au-dessus de 0,45 sur cette cible | §90 |
| archive-edit avec CDR3 court (≤5) | iiptm 0,258 — le CDR3 est trop court pour lier | 1er déc. |
| archive-edit avec CDR3 moyen-long (10-20) | **ouvert** : iiptm 0,63-0,75 live, en dessous du champ (0,80) | 1-2 déc. |
| règle de doublon CDR3 ≥ 85 % de `cdr3_is_novel` | le moteur du validateur la condamne 49 fois sur 811 ; 82 % de ces soumissions sont notées comme les autres. **Ne pas relâcher sans mesure** (cause inconnue) | §101 |
| hill-climbing inter-epochs (lineage) | mécanisme en place, **efficacité non mesurée** (les deltas du replay sont des valeurs prédites) ; la prémisse « les gagnants le font » n'est **pas soutenue** sur la cible vivante | §98, §100 |
| replay offline du générateur | outil en place, mais **sans les portes du validateur** (HMMER absent) : ses valeurs sont prédites, pas mesurées | §98, §99 |
| CDR3 ≤ 7 / V genes rares | repli chimérique : **0 à 1 221 candidats légaux** sur 3 000 (6 en 26663, 0 en 26679) ; qualité réelle inconnue | §99 |

---

## 9. La suite, par ordre de rapport

1. **Fait, et négatif.** Les 70 requêtes du §81 ont été dépensées (§83) : le
   palier n'existe pas, le test prospectif est négatif, et le ρ 0,58 était de
   l'amplitude. Ne pas racheter de requêtes en espérant un meilleur substitut
   sans changer de représentation.
2. **Fermé par le §89.** Le levier `design_ptm` du §87 a été testé (lot de 60,
   dose-réponse sur quatre bandes) et il tombe au premier critère : le
   prédicteur ne généralise pas, ρ(prédit, mesuré) = **+0,145** là où il
   fallait 0,40. Le `ptm` réel est **plat** à 0,778 dans les quatre bandes
   alors que la prédiction s'étalait sur 0,058, et l'iiptm **baisse** quand le
   `ptm` prédit monte. La restriction d'étendue est écartée : le `ptm` mesuré a
   un écart-type de 0,0150, soit 4,4 fois le bruit.

3. **Fait : le générateur archive-edit.** Le vivier de donneurs est désormais
   l'archive publique (4 317 séquences conformes, médiane 0,724, max 0,787).
   `ArchiveEditGenerator` dans `nova_lab/cdr3_generators.py` prend une séquence
   entière de l'archive, permute l'intérieur du CDR3 (positions 3:-j_tail), et
   diversifie CDR1/CDR2 quand le CDR3 est trop court pour produire assez de
   mismatches. `propose_from_archive()` dans `scripts/propose_nanobody.py`
   orchestre le tout. `--strategy archive_edit` dans `scripts/mine.py` l'active.
   **Premiers résultats live (1er décembre 2026, 3 epochs, UID 48) :**

   | Epoch | CDR3 | Valides | BoltzGen scorés | Best iiptm | Soumis |
   |-------|------|---------|-----------------|------------|--------|
   | 26673 | 10 | 45 % (2270/5000) | 2 | 0,632 | ✓ |
   | 26674 | 20 | 100 % (5000/5000) | 15 | 0,634 | ✓ |
   | 26675 | 5 | 37 % (1835/5000) | 4 | 0,258 | ✓ |

   Les iiptm (0,26-0,63) sont au-dessus du plafond de l'ancien générateur
   chimeric (0,446) mais en dessous de la médiane archive (0,724). La
   permutation de CDR3 dégrade le score. Les CDR3 courts (5) ne lient pas.
   Les résultats du validateur ne sont pas encore disponibles.

4. **L'axe CDR1/CDR2 diversification, qui pose problème.** Sur CDR3 court (≤10),
   la diversification CDR1/CDR2 est nécessaire pour passer la règle d'unicité
   (< 95 % whole-sequence identity), mais elle dégrade la V identity : 55 % des
   candidats rejetés pour V identity < 82 % à CDR3=10. Idéalement les mutations
   devraient cibler les positions CDR qui n'affectent pas le calcul d'identité
   V germinale. C'est l'axe d'amélioration le plus clair.

5. **Fait (§93).** Les résultats du validateur sont analysés : notre premier
   score est 0,643 (rang 30/30), le champ moyen est 0,796, le winner moyen
   0,823. Le gap est de -0,153 avec la médiane, -0,180 avec le winner.

6. **Fait (§94) : hill-climbing inter-epochs.** `nova_lab/lineage.py` retient
   le meilleur `design_iiptm` par niche `(v_gene, cdr3_length)` dans un ledger
   JSONL. `propose_from_archive()` injecte le parent en position 0 des donneurs
   et biaise 70 % des tirages vers lui. `mine_epoch()` charge le parent, le
   passe au générateur, et met à jour le ledger après BoltzGen si amélioration.
   Testé live (2 déc, 2 epochs soumis), puis arrêté (pod stoppé, dereg).

7. **Fait, mais ses chiffres sont à lire avec le §98 et le §99 (§95-96) :
   replay offline + chimeric fallback.** `replay_epochs.py` rejoue les epochs en
   mode cpu et `archive_cutoff` empêche la triche. **Les « 26/26 jouables »,
   « médiane 0,767 » et « place 7 » sont des valeurs prédites par le surrogate,
   calculées sans `check_sequence`** : sans HMMER, `propose_from_archive` la saute
   et `featurize` rend NaN à l'identité V et J. Avec les vraies portes : 15 époques
   sur 23 par archive-edit, 8 par repli (pools de 6 à 1 221), 1 sans candidat.
   Bug `pool_by_framework = None` corrigé dans `propose_nanobody.py` (réel).

8. **Le GPU, confirmé par l'expérience.** 2×RTX4090 sur Lium ($1,04/h) scorent
   ~15 candidats par epoch en 4,5 min chacun (BoltzGen). Le pipeline complet
   (propose → PSH 3-fold → archive → developability → BoltzGen → submit) tient
   en 10-21 min selon la longueur de CDR3, largement dans le budget de 68 min
   d'une epoch. `docs/LIUM_DEPLOY.md` documente le déploiement complet avec
   tous les pièges rencontrés. **Bug critique** : le pod n'avait pas le
   surrogate iiptm, donc la sélection se faisait sur PSH seul (médiane 0,335
   vs 0,572 avec surrogate). À corriger avant redéploiement.

9. **Fait (§105) : le lot d'édition appariée est mesuré.** B (forme du champ) ne préserve pas
   le score sans sélection ; B0 (CDR3 intact) fait mieux (+0,053, 7/9 parents) mais reste sous
   le champ. Le levier est la profondeur de mesure : shadow mining sur Lium, à décider avec
   le propriétaire.
   **Gen1 mesurée (§108). À lancer : `notebooks/kaggle_evolution2.ipynb` (gen2, 72 séquences, ~2 h 30).** Lecture : `python -m scripts.build_evolution_batch --analyse --gen1 inputs/evolution_gen1.csv --scores1 results/scores_nanobody_evolution1.csv --gen2 inputs/evolution_gen2.csv --scores2 results/scores_nanobody_evolution2.csv`.
   **En réserve (§106) : `notebooks/kaggle_shadow.ipynb` / `inputs/shadow_batch.csv`** ; lecture :
   `python -m scripts.build_shadow_batch --analyse results/scores_nanobody_shadow.csv --batch inputs/shadow_batch.csv`.

   **Fait (§102) : le lot `replay_check` a été mesuré. Prochaine étape : le shadow
   mining sur Lium, sans se réinscrire.** Résultat : prédit 0,806 → mesuré 0,714 ;
   meilleur des 2-3 mesures par époque à **−0,062** de la médiane du champ, 0 win ;
   le surrogate **écarte les ratages** (6/6) mais **ne classe pas le haut** (8/17,
   p = 0,46). La suite, qui n'engage aucun TAO : rejouer des époques passées sur un pod
   avec la pile complète, **mesurer 30-60 candidats par époque** et les comparer, dans le
   même run BoltzGen, aux vraies soumissions des concurrents. `scripts/observe.py` le
   prévoit (il ne touche jamais au portefeuille) mais appelle l'ancien générateur
   `propose` : à repointer sur `propose_from_archive` avant le pod. Leviers ci-dessous :
   aucun n'est démontré.
   - **Inclure le surrogate iiptm dans le déploiement** : il manquait sur le pod, donc
     la sélection se faisait sur la PSH seule. Le §102 précise son rôle : **écrémeur**
     (il évite les ratages, 6 sur 6), pas sélecteur du haut. Il doit donc réduire le
     pool à une liste de 30 à 60 candidats, **que BoltzGen mesure tous**, plutôt que
     de désigner un vainqueur.
   - **Intégrer le chimeric fallback dans `mine_epoch()`** pour le pipeline
     live : archive-edit d'abord, chimeric si échec. Risque : le J pairing
     échoue pour CDR3 ≤ 8 et les candidats pourraient être rejetés par
     `check_sequence()` on-chain. À mesurer sur le pod avec HMMER.
   - **Ne pas se réinscrire sur le critère « win rate > 0 en replay »** : ce
     critère est rempli par une valeur prédite (§98). Se réinscrire engage du
     TAO, ce qui est la décision du propriétaire.

---

## 10. Repères de code

| fichier | rôle |
|---|---|
| `docs/SYNTHESE.md` | **à lire en premier** : l'état, ce qui est établi, ce qui est retiré |
| `docs/FINDINGS.md` | le journal, 108 sections, chronologique, erreurs conservées |
| `docs/DEPLOY.md` | remonter l'environnement local, secrets |
| `docs/LIUM_DEPLOY.md` | déployer sur un pod Lium GPU (2×RTX4090), pièges documentés |
| `nova_lab/config.py` | cible, structure, site, seuils ; `PREVIOUS_NANOBODY` garde l'ancienne |
| `nova_lab/provenance.py` | **contre quelle cible chaque fichier de `results/` a été noté** ; `assert_current_target` avant tout lot |
| `nova_lab/lineage.py` | ledger inter-epochs : meilleur `design_iiptm` par niche `(v_gene, cdr3_length)` |
| `nova_lab/cdr3_generators.py` | générateurs CDR3 : `ChimericGenerator`, `ArchiveEditGenerator` |
| `nova_lab/nanobodies.py` | couche 1 (`check_sequence`), régions, germinal, `is_vhh` |
| `nova_lab/structures.py` | lecture mmCIF, deux numérotations, contacts |
| `scripts/nativeness.py` | exécute le **vrai** filtre du validateur ; `available()` d'abord |
| `scripts/analyze_target.py` | l'analyse de cible complète, à lancer à chaque changement |
| `scripts/boltzgen_score.py` | la notation, telle que les validateurs la font |
| `scripts/build_boltzgen_notebook.py` | carnet Kaggle autonome (< 1 Mo) |
| `scripts/verify_boltzgen_notebook.py` | **à passer avant tout upload** |
| `scripts/build_arms_batch.py` | plusieurs bras dans **un seul** run |
| `scripts/train_score_surrogate.py` | le substitut, validation par grappes |
| `scripts/build_transfer_batch.py` | le lot du §80, et le motif « lecture écrite avant le run » |
| `scripts/mine.py` | le mineur : timelock, GitHub, on-chain |
| `scripts/replay_epochs.py` | replay offline d'epochs avec hill-climbing simulé |
| `results/` | tous les scores GPU payés, un fichier par run |

Développer et pousser **uniquement** sur `claude/eloquent-feynman-ipdup2`. Ne
pas créer de pull request sans demande explicite.
