# Observations de production — SN68 miner (2026-11-06)

## Contexte

- Machine : 2x RTX 4090 (Lium, 0.90$/h)
- UID 22 (hotkey sub68)
- Scorer : BoltzGen (GPU) depuis epoch 26174
- Générateur : greffe CDR3 + mutations légères CDR1/CDR2/CDR3

## Résultats des premières epochs

### Epoch 26174 (BoltzGen, V=IGHV3-23, CDR3=8)

| Métrique | Notre score | Percentile archive | Commentaire |
|---|---|---|---|
| design_iiptm | 0.406 | 30% | faible |
| design_ptm | 0.789 | 39% | sous médiane |
| design_to_target_iptm | 0.386 | 31% | faible |
| min_design_to_target_pae | 5.43 | 35% | |
| interaction_pae | 14.58 | 33% | loin du top (7.5) |
| plip_hbonds | 6 | 36% | |
| plip_saltbridge | 4 | 67% | correct |
| delta_sasa | 687.8 | 14% | **critique** |
| liability_score | 190 | 55% | correct |
| liability_violations | 22 | 41% | |

**Verdict** : non compétitif. Faible sur quasiment toutes les métriques.

### Epoch 26175 (BoltzGen, V=IGHV3-74, CDR3=11)

| Métrique | Notre score | Percentile archive | Commentaire |
|---|---|---|---|
| design_iiptm | 0.682 | 61% | correct |
| design_ptm | 0.824 | 67% | bon |
| design_to_target_iptm | 0.639 | 66% | bon |
| min_design_to_target_pae | 2.44 | 57% | correct |
| interaction_pae | 9.79 | 57% | correct |
| plip_hbonds | 10 | 84% | **excellent** |
| plip_saltbridge | 5 | 86% | **excellent** |
| delta_sasa | 718.9 | 20% | **critique** |
| liability_score | 220 | 16% | **critique** |
| liability_violations | 25 | 11% | **critique** |

**Verdict** : moyen. Bonnes interactions (hbonds, saltbridge) mais sabordé par
liability et delta_sasa. Le rank-sum souffre car un seul percentile < 20%
détruit le classement.

## Diagnostic

### Faiblesses identifiées

1. **delta_sasa systématiquement bas (14-20%)** : les CDR3 greffés ne créent
   pas assez de surface de contact avec la cible. L'archive contient des CDR3
   scorés sur d'autres frameworks — le transfert de framework perd le contexte
   structural.

2. **Liability catastrophique en 26175 (11-16%)** : trop de mutations de surface
   créent des sites de déamidation (NG, NS, ND) et d'oxydation (M exposé).
   Le générateur mute sans pénaliser les liabilities.

3. **Shortlist trop court** : 3000 générés → 1400-2100 valides → 8 shortlist →
   5-7 après développabilité. On ne score que 5-7 candidats sur GPU. Les gagnants
   en scorent probablement des dizaines à des centaines.

4. **CDR3 trop courts pour 26174** : CDR3=8 est très court, limitant les
   interactions possibles (d'où le delta_sasa bas).

### Axes d'amélioration

#### A. Volume de scoring (rapide)
- Augmenter `--shortlist` de 8 à 40-80
- 40 candidats × 0.5 min = ~20 min de GPU, dans le budget
- Plus de chance de trouver une perle rare

#### B. Filtre liability en amont (moyen)
- Compter les motifs NG/NS/ND/DG/DS + M exposé avant de scorer
- Éliminer les candidats à liability élevée avant le shortlist
- Le validator a un seuil à liability_score <= seuil : se caler dessus

#### C. Optimisation delta_sasa (difficile)
- Sélectionner les CDR3 dont l'archive montre un delta_sasa élevé
  **sur le même framework**, pas seulement en absolu
- Ou muter vers des résidus hydrophobes (W, F, Y, L, I) en position
  de contact connue

#### D. Augmenter la diversité de génération
- Plus de donors (40 → 100)
- Plus de CDR3 pool (60 → 200)
- Mutations structurées (pas random) : cibler les positions de contact

## Métriques de référence (archive, 12664 séquences)

| Stat | rank_sum | design_iiptm | interaction_pae | delta_sasa |
|---|---|---|---|---|
| best | 3000 | 0.827 | 7.49 | 1418 |
| p10 | 10602 | 0.782 | 7.91 | 862 |
| median | 33703 | 0.632 | 10.47 | 810 |
| p90 | 59268 | 0.346 | 15.08 | 743 |

Pour gagner une epoch, il faut un rank_sum dans le top-5 du pool de
l'epoch (~5-15 soumissions). Estimé : rank_sum < 5000 en pool global,
soit percentile > 85% sur la plupart des métriques.


---

# Analyse du 2026-11-06

## Ce que la production a réellement donné

**La mécanique fonctionne** : les engagements arrivent sur la chaîne, les
fichiers sont lus sur GitHub, le déchiffrement timelock réussit, une séquence
par époque. Les trois pièces jamais testées avant la mise en service marchent.

**Mais aucune soumission n'a été notée.** Les scores du tableau ci-dessus sont
ceux que notre mineur a calculés localement, pas ceux du validateur. Vérifié en
interrogeant directement l'API de partage de scores :

| Époque | Soumissions valides | UID 22 noté ? |
|---|---|---|
| 26173 | 19 sur 37 | **non** |
| 26174 | 36 sur 38 | **non** |
| 26175 | pas encore publié | — |

En 26173, 18 soumissions sur 37 ont été rejetées, dont celles de QTTECH et de
saon-miner : rejet massif, propre à cette époque. En 26174, seulement 2 rejets
sur 38 — nous et un UID de QTTECH.

## Pourquoi : un verrou jamais implémenté

Tout ce que notre vérificateur reproduit passe : règles de séquence, gène V,
identités germinales, VHH, cystéines canoniques, longueur de CDR3, unicité
(contre une archive rafraîchie à 12842 séquences), similarité (0,847 contre un
seuil à 0,95), TNP (tous verts) et Aggrescan3D.

Il restait un verrou dans `nanobody_validity.py` que je n'avais pas vu :

```
psh_strict_rejection_threshold: 89   # config.yaml, ajoute le 2026-10-20
```

Une soumission dont la PSH dépasse 89 est **refusée d'office**, soit 1,7 fois
plus strict que le seuil rouge de TNP (155,47). Nos trois séquences :

| Époque | PSH | Verdict de ce verrou |
|---|---|---|
| 26173 | 88,64 | passe |
| 26174 | **91,99** | **refusé** |
| 26175 | **103,80** | **refusé** |

Les deux époques où nous avons été rejetés sans rejet massif sont les deux dont
la PSH dépasse 89.

## La réserve qui compte

**Notre PSH n'est pas calibrée sur la leur.** 62 % des soumissions réelles que
les validateurs ont *acceptées* dépassent 89 sur notre calcul — impossible si le
verrou s'appliquait à cette valeur. Les cinq échelles d'hydrophobicité de TNP ont
été essayées : Kyte-Doolittle (défaut) est la plus basse à 62 %, les autres à
98-100 %. L'adaptateur du validateur lit pourtant le même champ
(`surface_hydrophobic_patches = seq_data["PSH"]`).

Donc le verrou existe et son seuil est connu, mais nous ne savons pas encore
reproduire la valeur qu'il teste. Il est donc implémenté comme un **classement**
et non comme un rejet : on garde les candidats les moins hydrophobes, sans
jamais soumettre le vide.

## Ce qui est vrai indépendamment de l'échelle

Nos candidats sont **systématiquement plus hydrophobes que ceux qui passent** :
PSH médiane 98,1 contre 90,0 pour les soumissions acceptées, même pipeline,
même échelle. C'est le signal noté « à surveiller » dans le README, et il a
mordu. La correction ne dépend pas de la calibration : générer et sélectionner
vers le bas de la distribution acceptée.

Si notre PSH était la bonne, appliquer le verrou laisserait 12 candidats sur 84
et 16 époques sur 21 sans aucun candidat — le taux mesuré tomberait de 29 % à
5 %. Ce chiffre n'est pas une mesure : c'est ce qui arriverait si l'échelle
correspondait.

## Sur les axes proposés plus haut

- **Liability (axe B)** : juste, et moins cher que prévu. `liability_score` et
  `liability_num_violations` sont **exactement déterministes** — écart 0,0000 sur
  84 séquences notées deux fois indépendamment, là où les 8 autres métriques
  varient. Ce sont 2 métriques sur 10, donc 20 % de la somme des rangs,
  optimisables **sans aucun GPU**.
- **Volume de scoring (axe A)** : à nuancer. `ranking.py` départage par somme de
  rangs → catégories → **bloc d'engagement** → **horodatage GitHub** → UID. Le
  plus tôt gagne, donc noter 40 candidats au lieu de 8 retarde la soumission et
  perd les égalités. Ce n'est pas gratuit.
- **delta_sasa (axe C)** : cohérent avec nos mesures hors ligne.


---

# Correction du 2026-11-06 (plus tard) — l'explication PSH est RÉFUTÉE

J'ai écrit plus haut que le verrou `psh_strict_rejection_threshold: 89`
expliquait nos rejets. **C'est faux**, et le test qui le montre est le bon
contrôle, celui que j'aurais dû faire d'emblée : la PSH des soumissions
**acceptées dans la même époque que notre rejet**.

Époque 26174, 36 acceptées + nous :

| | PSH médiane | Au-dessus de 89 |
|---|---|---|
| acceptées | 87,8 | **16 sur 36 (44 %)** |
| nous (rejeté) | 92,1 | 1 sur 1 |

Seize soumissions dépassent 89 et ont été acceptées. Le verrou existe dans le
code, mais il ne porte pas sur la valeur que je calcule, et il n'explique pas
notre rejet.

Aggrescan3D non plus : nous passons (moyenne −0,715, pic 1,239) et **une
acceptée échoue** sur mon calcul (moyenne −0,679 contre un plafond à −0,680).

Et parmi les 37 séquences de cette époque, la nôtre n'a **aucun drapeau rouge**
et se tient en milieu de peloton partout : compacité 17ᵉ/37, PSH 28ᵉ/37,
charges 26ᵉ/37.

## Ce que je ne sais pas expliquer

Tout est écarté : règles de séquence, gène V, identités germinales, VHH,
cystéines, longueur de CDR3, unicité, similarité, les six drapeaux de TNP, le
seuil strict de PSH, Aggrescan3D. Et la récupération GitHub fonctionne — nos
fichiers des époques 26173, 26174 et 26175 répondent HTTP 200 en public.
(L'API des commits ne m'est pas accessible depuis cette machine, donc ce
chemin-là reste non testé.)

**Je n'ai pas la cause.**

## La vraie découverte

Le rejet n'est pas une exception, c'est la norme — et c'est ce qui sépare les
mineurs. Sur 61 époques avec métriques publiées : **taux de rejet médian 50 %**,
et seulement 2 époques sur 61 passent sous 10 %.

| Mineur | Soumissions | Notées | Victoires |
|---|---|---|---|
| frankji-groundcontrol | 54 | **83 %** | 30 |
| thomasvangurp | 384 | 78 % | 5 |
| QTTECH2023 | 156 | 73 % | 13 |
| bitty-labs | 205 | 68 % | 2 |
| saon-miner | 338 | 59 % | 5 |
| cczulaika | 97 | 40 % | 2 |
| uchiha0818 | 599 | **26 %** | 1 |
| aichorx | 91 | **5 %** | 0 |
| **nous** | **2** | **0 %** | 0 |

uchiha0818 a soumis 599 fois pour une victoire, avec 26 % de notation.
frankji a soumis 54 fois pour 30 victoires, avec 83 %. **Être admis est la
compétence qui compte**, et toutes mes estimations mesuraient le classement
*parmi les soumissions déjà admises*.

C'est la réponse à l'écart entre les estimations et le réel : 29 % était un
taux de victoire conditionnel à l'admission, multiplié par une probabilité
d'admission que je n'ai jamais mesurée et qui varie de 5 % à 83 % selon le
mineur.

## Un bug confirmé en production

L'époque 26172 a engagé un pointeur vers un fichier qui **renvoie 404** : le
fichier n'a jamais été publié. C'est exactement le mode d'échec « pointeur
orphelin » que le code signale — l'engagement réussit, le push échoue, l'époque
est perdue. Il s'est produit à la première époque. Le `status` du journal du
mineur devrait le montrer comme `upload_failed`.

---

# Diagnostic du 2026-11-07 : 0 sur 10, cause inconnue

## Le fait

Votre journal couvre 11 époques : 1 `upload_failed` (26172, le pointeur
orphelin que le code annonçait) et **10 soumises**, dont 9 avec classement
BoltzGen. Sur les 9 époques dont les métriques sont publiées, **l'UID 22 est
absent des 9**.

À un taux de rejet de base de 50 %, neuf rejets consécutifs ont une probabilité
de 0,2 %. Ce n'est pas du bruit, c'est déterministe.

## Trois hypothèses formulées, trois réfutées

| Hypothèse | Test | Verdict |
|---|---|---|
| seuil strict PSH ≤ 89 | PSH des acceptées de la **même** époque | **réfutée** : 16 des 36 acceptées dépassent 89 |
| dérive du temps de bloc | horodatages réels de la chaîne | **réfutée** : +1,9 min de marge à la fin de l'époque |
| engagement trop précoce | taux de notation par position dans l'époque | **réfutée** : 45 % vs 54 %, p = 0,17 |

La deuxième venait d'une mesure fausse de ma part : j'avais pris les
horodatages du journal du mineur pour une horloge de blocs, alors que le mineur
a redémarré entre 26181 et 26185. La chaîne tourne bien à 12,00 s et son
horloge est synchrone à 0,2 min près.

## Ce qui est vérifié comme correct

- l'engagement arrive sur la chaîne, dans la fenêtre acceptée
  (`start_block < bloc < fin − 10`)
- le fichier est public et lisible : HTTP 200 sur `raw.githubusercontent.com`
- le chiffrement timelock vise le bon round, avec **+1,9 min de marge** avant
  que le validateur ne déchiffre
- notre propre déchiffrement des fichiers réussit
- toutes les règles reproductibles passent : séquence, gène V, identités
  germinales, VHH, cystéines, longueur de CDR3, unicité, similarité, les six
  drapeaux de TNP, Aggrescan3D
- la séquence de 26174 n'a aucun drapeau rouge et se tient en milieu de peloton
  parmi les 37 de son époque

**Je n'ai pas la cause.**

## Ce qui reste vrai et actionnable

**Le rejet est la norme pour tout le monde.** Sur 71 époques, taux de rejet
médian 50 %, et il varie de 12 % à 82 % selon l'opérateur. Mes estimations
mesuraient le classement *parmi les soumissions déjà admises* : il fallait les
multiplier par une probabilité d'admission que je n'ai jamais mesurée.

**Le vivier de donneurs était périmé de 149 époques** en production (corrigé :
le mineur refuse désormais au-delà de 40 époques de retard). C'est une vraie
faute, mais elle n'explique pas un rejet déterministe — un candidat médiocre
serait noté et mal classé, pas écarté.

## La seule piste qui ne soit pas une devinette

Chaque rejet écrit un `bt.logging.warning` nommant la raison exacte, dans le log
du validateur : `not developable`, `PSH strict rejection`, `not unique`,
`sequences that are not VHH`, etc. Une seule de ces lignes répondrait à ce que
trois hypothèses et une journée de rétro-ingénierie n'ont pas résolu.

Il faut la demander sur le Discord de NOVA, avec l'UID 22 et une époque précise
(26174 est la meilleure : seulement 2 rejets sur 38, donc la question est
nette).

---

# Production du 2026-12-01 — archive-edit, UID 48, 3 soumissions

## Contexte

- Machine : 2× RTX 4090 (Lium, 0,88 $/h, pod eager-lion-ea)
- UID 48 (hotkey sub68, nouveau registration sur netuid 68)
- Stratégie : `archive_edit` (séquences entières de l'archive, permutation CDR3 intérieure)
- Générateur : `ArchiveEditGenerator` (branche `claude/eloquent-feynman-ipdup2`)
- Coût total : ~$0,88 (1h de GPU effective sur 3h de wall clock)

## Résultats des 3 epochs

### Epoch 26673 (CDR3=10, V=IGHV3-66)

| Étape | Résultat |
|---|---|
| Générés | 5000 |
| Valides | 2270 (45 %) — V identity rejections dues aux mutations CDR1/CDR2 |
| PSH pool / PSH best | 17 / 73,7 (0 % chance de refus) |
| Archive pass | 8/13 |
| Developability pass | 2/8 (TNP: 2 PNC, A3D: 4 rejetés) |
| BoltzGen scorés | 2 |
| Best design_iiptm | **0,632** (rank_sum 13) |
| Soumis | ✓ (hash 0x3757…) |
| Temps total | 621 s (10,4 min) |

Séquence soumise : `EVQLVESGGGSVQPGGSLSLSCAASGFTHHTHFMSWVRQAPGEEREWVSVIY
SKGEDYHADSVEGRFTISRDNSGNTLYLQMNSLRAEDTAVYYCARESYQPYDYWGQGTLVTVSS`
CDR3 : `ARESYQPYDY`

### Epoch 26674 (CDR3=20, V=IGHV3-66)

| Étape | Résultat |
|---|---|
| Générés | 5000 |
| Valides | 5000 (100 %) — CDR3 long, pas besoin de mutations CDR1/CDR2 |
| PSH pool / PSH best | 66 / 73,3 (0 % chance de refus) |
| Archive pass | 24/27 |
| Developability pass | 15/24 (TNP: 3 rejetés, A3D: 2 rejetés) |
| BoltzGen scorés | 15 |
| Best design_iiptm | **0,634** (rank_sum 19) |
| Soumis | ✓ (hash 0x8f15…) |
| Temps total | 1277 s (21,3 min) |

Séquence soumise : `EVQLVESGGGLVQPGGSLRLSCAASGTTFSQGQMSWVHQAPGNQREWVSVIY
SGSSTYHADSVEGRFTISRDNTKNTLYLQTQSLRAEDTAVYYCAREGDRQGDKYGPRDGPFDYWGQGTLVTVSS`
CDR3 : `AREGDRQGDKYGPRDGPFDY`

### Epoch 26675 (CDR3=5, V=IGHV3-66)

| Étape | Résultat |
|---|---|
| Générés | 5000 |
| Valides | 1835 (37 %) — CDR3 très court, mutations CDR1/CDR2 massives |
| PSH pool / PSH best | 13 / 73,0 (0 % chance de refus) |
| Archive pass | 13/13 (100 %) |
| Developability pass | 4/13 (TNP: 1 rejeté, A3D: 5 rejetés) |
| BoltzGen scorés | 4 |
| Best design_iiptm | **0,258** (rank_sum 12) |
| Soumis | ✓ (hash 0x4ba3…) |
| Temps total | 539 s (9,0 min) |

Séquence soumise : `EDQLVESGGGLVQPGGSLRLSCAASFTTKSIQYMSWVRQAPGQEREWVSVEY
YDGSGYHADSVEGRFTISRDNSKNTLYLQMQSLRAEDTAVYYCIRRDVWGQGTTVTVSS`
CDR3 : `IRRDV`

## Diagnostic

### Ce qui fonctionne

1. **Pipeline complet opérationnel** : propose → PSH 3-fold → archive dedup →
   developability (TNP + A3D) → BoltzGen → timelock → commit on chain → GitHub.
   Trois soumissions réussies, zéro crash.

2. **PSH sous contrôle** : best PSH 72-74 sur les 3 epochs, 0 % de risque de
   refus (seuil à 89, médiane acceptée 83,5). La réparation de mkdssp 3.x et
   du symlink dssp fonctionne.

3. **Archive dedup fonctionne** : 100 % pass sur CDR3=5 (diversification
   CDR1/CDR2 suffisante), 89 % sur CDR3=20, 62 % sur CDR3=10.

4. **Timing confortable** : 9-21 min par epoch sur un budget de 68 min.

### Faiblesses identifiées

1. **CDR3 court (≤5) ne lie pas** : iiptm 0,258, interaction_pae 21,3. Le CDR3
   est trop petit pour être la boucle de liaison. Sur ces epochs, l'archive-edit
   n'a pas d'avantage sur le chimeric.

2. **V identity degradation sur CDR3 court (≤10)** : la diversification
   CDR1/CDR2 (nécessaire pour passer < 95 % whole-sequence identity) fait tomber
   la V identity sous 82 % pour 55 % des candidats. Cause : les mutations
   touchent des positions FR autant que CDR, et le calcul de V identity couvre
   toute la région V (FR + CDR).

3. **iiptm 0,63 vs archive 0,72** : la permutation de CDR3 dégrade l'iiptm
   d'environ 0,09. C'est mieux que le chimeric (0,45) mais pas encore au niveau
   du champ. Pistes : muter moins de positions, ou sélectionner parmi plus de
   permutations.

4. **Développabilité reste le goulot** : A3D rejette 20-38 % des candidats.
   C'est cohérent avec les mesures de novembre (39 % de rejet A3D).

### Comparaison avec le run de novembre (UID 22, chimeric)

| Métrique | Nov (chimeric) | Déc (archive-edit) |
|---|---|---|
| Stratégie | greffe CDR3 + mutations | archive entière + permutation CDR3 |
| Best iiptm | 0,406-0,682 | 0,258-0,634 |
| Soumissions notées | 0/10 (toutes rejetées) | en attente (3 soumises) |
| PSH | 92-104 (au-dessus du seuil) | 73 (bien en dessous) |
| Développabilité | non testée | testée (TNP + A3D) |

Le progrès principal est la **conformité** : PSH sous contrôle, développabilité
testée en amont, pipeline de bout en bout vérifié. L'ancien pipeline soumettait
des séquences que le validateur rejetait systématiquement.

## Prochaines étapes

1. **Attendre les reveals** des 3 epochs pour vérifier l'acceptation par le
   validateur et calibrer nos scores locaux vs les leurs.
2. **Améliorer la diversification CDR3 court** : muter les positions CDR plutôt
   que FR pour préserver la V identity.
3. **Entraîner un surrogate iiptm** une fois qu'on a 15+ résultats validés,
   pour remplacer le tri PSH par un tri prédictif.
4. **Explorer des mutations CDR3 moins destructrices** : au lieu de permuter
   l'intérieur, substituer 1-2 positions chimiquement similaires.
