# Synthèse — où en est le projet, ce qui est établi, ce qui a été retiré

*Mise à jour le 4 décembre 2026. À lire en premier. `FINDINGS.md` reste le
journal complet (110 sections, chronologique, **les erreurs y sont conservées
exprès**) ; ce fichier-ci dit ce qui tient aujourd'hui. `ETAT.md` est la passation
technique (environnement, pièges, code).*

---

## 1. En bref

**Objectif.** Un mineur compétitif sur le sous-réseau Bittensor 68 (nanobodies).
Une époque dure 361 blocs (~72 min), le gagnant prend tout, une seule séquence par
soumission. La cible vivante est P05231 (interleukine-6, structure 4O9H) depuis le
20 novembre.

**Où on en est.** Le mineur n'est plus inscrit (UID 48 perdu, pod arrêté). Aucune
époque gagnée. Ce qui est **mesuré** :

| | valeur | source |
|---|---|---|
| soumissions on-chain | 5 (époques 26673-26675, 26685-26686) | §94 |
| notées par les validateurs | **1** : 26673 → **0,6432, rang 30/30** (gagnant 0,839) | §93 |
| refusées | 26674 et 26675 (jamais notées, **raison inconnue**) | §100 |
| meilleure mesure locale légale | 0,754 (26686, CDR3 21 ; pas de verdict validateur connu) | §95 |
| le champ (22 époques) | gagnant moyen **0,823** (0,811-0,839), médiane **0,796**, p10 0,772 | §93 |
| meilleur des 2-3 candidats **mesurés** par époque, contre la médiane du champ | médiane **−0,062** sur 20 époques ; **1** époque sur 20 au-dessus de la médiane ; **0 win** | §102 |
| … selon la longueur de CDR3 (exploratoire) | CDR3 6-13 : **−0,058** ; CDR3 ≥ 14 : **−0,162** | §102 |

**A-t-on avancé ?** Oui sur ce qui se mesure, non sur la compétitivité.

- **Avancé, mesuré.** (1) Le pipeline de novembre produisait des soumissions que le
  validateur refusait toutes (0 sur 10). Le pipeline `archive-edit` produit des
  soumissions légales, dont une est notée. (2) Le meilleur iiptm *légal* mesuré sur
  la cible vivante passe de **0,387** (§90) à **0,643-0,754** (live). (3) L'instrument
  de mesure est validé sur cette cible (§92). (4) Le pipeline complet tient en
  10-21 min pour un budget de 68.
- **Pas avancé.** Nous sommes toujours derniers du champ sur le seul score connu, à
  −0,07 au mieux de la médiane. **Aucun** gain supplémentaire n'est établi par la
  mesure : ni le surrogate, ni le hill-climbing, ni le repli chimérique.
- **Retiré.** Plusieurs « gains » annoncés les 2 et 3 décembre (§94-§97 : « gap
  fermé », « 26/26 époques jouables », « 4 wins sur 26 ») étaient des **valeurs
  prédites**, calculées sans les portes du validateur. Voir §4 ci-dessous.

---

## 2. Les règles du jeu

Une soumission franchit deux barrières puis est notée.

**Couche 1** (`config/config.yaml` amont) : longueur 90-150 ; acides aminés
valides ; homopolymères ≤ 6, di-répétitions ≤ 4 ; pas de peptide signal ;
hallmarks VHH (E/Q en IMGT 49, R en 50) ; **identité humaine V ≥ 82 %, J ≥ 86 %** ;
gène V et longueur de CDR3 **imposés par l'époque** (V parmi IGHV3-23/66/74/7/11/43/
48/53/64, CDR3 de 5 à 23) ; unicité globale de la séquence.

**Couche 2** (filtre NOVA-nanobody-filter) : diversité, nativité, développabilité
(PSH, TNP, Aggrescan3D). Le seuil de rejet PSH de la config est 89.

**Notation.** BoltzGen, rang-somme sur dix métriques. Ces dix métriques sont en
réalité **quatre copies d'une même mesure** (`design_to_target_iptm`, `design_iiptm`,
`interaction_pae`, `min_design_to_target_pae`, ρ 0,87-0,96 entre elles) et six
autres sous 0,30 : on ne moyenne pas du bruit sur dix axes (§77).

**Cible.** P05231, structure 4O9H chaîne A, `res_index 21..186`, site de liaison
`24,77,80,82,131,184..186` (identique à la config amont du 4 décembre, vérifié).

> **Deux pièges d'environnement qui ont déjà coûté cher.** (1) Sans `hmmscan`
> (HMMER), `regions()` et `germline_identity()` rendent `None` et la couche 1 est
> **sautée en silence** : le replay de décembre a tourné ainsi. `apt-get update`
> *puis* `apt-get install -y hmmer`. (2) Sans HMMER, l'identité V et J valent `NaN`
> dans les traits du surrogate, donc il ne les voit pas (§99).

---

## 3. Ce qui est établi

Chaque ligne dit sur quelle cible elle a été mesurée. **Les chiffres de la cible
précédente (Q9NZQ7) ne se transfèrent pas** (ρ = +0,003 pour l'interface, §80) :
ils servent de méthode, pas de valeur.

### Notre instrument de mesure

| fait | valeur | § |
|---|---|---|
| notre reproduction du score est **exacte sur la cible vivante** | ρ **+1,000** sur 7 séquences d'archive conformes (0,29 → 0,78), décalage médian −0,010, `interaction_pae` à 0,03 près | §92 |
| … et en production | 26673 : prédite 0,632 → notée par le validateur **0,6432** (+0,011, sous le bruit) | §98 |
| … et sur l'ancienne cible | ρ +0,984 sur 84 séquences | §91 |
| bruit d'une mesure | **≤ 0,006** dans un run ; **0,012-0,013** entre runs ; écart typique entre rivaux d'une époque **0,014** | §49, §77 bis, §80 |
| conséquence de méthode | tout ce qu'on compare tient dans **un seul run** | ETAT §3 |
| le score ne mesure pas la liaison | le liant cristallographique de l'épitope exact (61H7) note **0,178** ; ρ(recouvrement d'épitope, iiptm) = −0,232 | §77, rétabli §92 |
| pas de transfert d'une cible à l'autre | métrique d'interface ρ = +0,003 ; `design_ptm` transfère (+0,487) mais ne se prédit pas (§89) | §80, §87, §89 |

*Réserve (§92).* Quatre séquences d'archive d'une même famille (CDR3 `NRFPxRYVN…`,
hors planchers) mesurent 0,16-0,20 chez nous contre 0,41-0,65 dans l'archive, avec
une `interaction_pae` +8,9 plus haute : cause inconnue (archive fausse sur cette
famille, ou famille bimodale).

### La prédiction

| fait | valeur | § |
|---|---|---|
| les ρ de validation croisée sont des **majorants** | croisé 0,26 et 0,66 → prospectif **0,145** les deux fois | §83, §89 |
| surrogate entraîné sur l'archive, test sur 3 330 séquences du champ | ρ prospectif **0,28** (0,25-0,32 ; 0,34 sur toute l'archive) | §98 |
| sur les **choix du replay**, mesurés par BoltzGen | prédit **0,806** → mesuré **0,714** ; ρ +0,299 (IC 95 % −0,07 à +0,62) ; sur les 70 séquences ρ +0,477 | §102 |
| **le surrogate est un écrémeur, pas un sélecteur** | quand le hasard tombe sur un ratage (< 0,5) il gagne 6/6 (+0,267) ; quand le hasard est correct il ne bat pas le hasard (8/17, −0,010, p = 0,46). *Exploratoire* | §102 |
| **valeur réelle du meilleur de N** selon ce surrogate | +0,013 (+0,28 σ) dès N ≈ 30, puis **décroît** (+0,010 à N = 1000) ; la valeur *prédite*, elle, monte de +0,034 | §98 |

*Portée du §98.* Le test est dans la distribution du **champ** (σ 0,047, tout au-dessus
de 0,70), pas dans celle des candidats du générateur, plus large, où le surrogate sait
sans doute écarter les mauvais (ρ 0,569 en novembre, ancienne cible). Tranché par le
lot `replay_check` (§5).

### Le générateur

| fait | valeur | § |
|---|---|---|
| `archive-edit` (séquence entière d'archive, intérieur du CDR3 permuté, CDR1/2 diversifiés) rend des soumissions **légales** | iiptm 0,63-0,75 live, contre 0,387 pour le meilleur légal d'avant | §90, §94 |
| permuter l'intérieur d'un CDR3 est **réel mais sans direction** | σ = 0,060 (10× le bruit), moyenne signée −0,004 (38 permutations) | §90 |
| le repli chimérique, avec les vraies portes, n'est pas le maillon faible | CDR3 6-7 : choix mesurés **0,70-0,78** (26663, 26665, 26667, 26669), comparables à l'archive-edit moyen ; mais pools de 6 à 523 et grande variance (26675 : 0,31 contre 0,71 pour le hasard) | §102 |
| avec les **vraies portes** (HMMER), pools de 3 000 candidats | archive-edit : **2 294-3 000 valides** (15 époques) ; repli chimérique : **0-1 221** (6 en 26663, **0 en 26679**) | §99 |
| donc la couverture réelle | **15 époques sur 23** par le chemin éprouvé ; 8 de repli de qualité inconnue ; 1 sans aucun candidat légal | §99 |
| la porte V ≥ 82 ne coûte rien de mesurable | appariée par époque, +0,002 (n = 5) ; l'écart « brut » de +0,059 comparait des niches différentes | §102 |
| l'identité V est un levier à double tranchant | dans l'archive conforme, ρ(identité V, iiptm) = **−0,45** (V 82-84 : 0,737 ; 84-86 : 0,583 ; 86-90 : 0,290) | §92 |
| le plafond n'est pas la couche 1 | les 4 317 séquences d'archive **conformes** ont une médiane **0,724**, mieux que les non conformes (0,649) | §91 |

### Le champ

| fait | valeur | § |
|---|---|---|
| niveau | gagnant moyen 0,823, médiane 0,796, p10 0,772 ; ~30 mineurs actifs par époque | §93 |
| la difficulté varie par niche (gène V, longueur CDR3) | gagnant de 0,811 à 0,839 ; part du champ > 0,80 de 7 % à 78 % | §93 |
| qui gagne | 36 victoires sur 36 époques tiennent à **5 dépôts** mais **27 hotkeys** : peu d'opérateurs, plusieurs UIDs chacun | §100 |
| **les opérateurs soumettent des grappes de quasi-clones** | distance médiane au frère **2** substitutions (autre dépôt : 14) ; leurs écarts de score = le bruit de mesure ; gain du max sur la moyenne **0,019** pour 0,020 attendu : une loterie sur le bruit, ~**+0,02** pour k ≈ 7 | §103 |
| **les éditions du champ sont réparties sur toute la séquence et préservent le score** | 3 / 4 / 6 mutations en CDR3 / CDR1-2 / FR1-3 ; enfant − parent **−0,004, σ 0,037** ; identité V ≥ 82 dans 100 % des cas. **Les nôtres** : CDR3 seul, **−0,04 à −0,11, σ 0,13-0,16** | §103 |
| **les gagnants ne montent pas une lignée visible** | ne sont pas plus proches d'un ancêtre que les non-gagnants (écart **+0,000**) ; leur ancêtre n'est jamais leur propre soumission (0 % des 12) | §100 |
| **le contrôle de doublon du code du validateur ne prédit pas la notation** | son moteur condamne 49 soumissions sur 811 ; 82 % sont notées, comme les autres (p = 0,85) | §101 |
| le validateur refuse parfois des séquences saines | TNP échoue sous charge (`max_concurrent_tnp = 16`) ; **18 %** des soumissions déposées ne sont pas notées | §44, §100 |

---

## 4. Ce qui a été retiré, et par quoi

Chaque ligne est une affirmation qu'on a écrite et qui est fausse ou non soutenue.
La colonne de droite dit où lire la correction.

| affirmation | pourquoi elle tombe | corrigée par |
|---|---|---|
| « la PSH ne se calibre pas, rupture à 96 » (§3, §3 ter) | artefact d'installation : DSSP 4.x refusait les modèles et TNP continuait sans le dire | §43 |
| « la conception de novo est réfutée / bornée à 0,39 » (§11, §14, §52) | les 210 designs n'avaient aucune cystéine : protéines cassées | §55, puis §64 (bornée vers 0,70, sur une base saine) |
| « place 3 sur 5, 2 rivaux battus » (§57) | un candidat sur 120, ne se reproduit pas | §58, §61 |
| « nos portes refusent le milieu deux fois plus » (§30) | retrait | §30 |
| « la règle d'unicité est le plafond » (§19) | faux : c'était une généralisation hâtive | §20, §21 |
| « le substitut atteint ρ 0,58 ; le GPU vaut ×100 » (§78) | de l'amplitude, pas de la prédiction | §83, §84 |
| « `design_ptm` est le levier » (§87) | le prédicteur ne généralise pas (prospectif +0,145) | §89 |
| « permuter ne déplace pas le score » (§77, 0,004 sur un donneur) | sous-échantillonné : σ 0,060 sur 14 donneurs | §90 |
| « notre instrument déprime tout, il n'a jamais été étalonné » (§91) | l'instrument est exact sur les séquences conformes | §92 |
| « le record de la cible est 0,4457 » (§90) | identité V 79,6 < 82 : **non soumettable** ; le meilleur soumettable est 0,3869 | §90 (correction) |
| « les gagnants font du hill-climbing » (§20, §94) | non soutenu sur la cible vivante ; le contrôle du §20 comparait un plus proche voisin à une paire au hasard | §100 |
| « ~50 époques d'avance » (§94) | aucune source | §100 |
| « le validateur n'appelle jamais le moteur de recherche, la règle CDR3 ≥ 85 % n'existe pas » (§54) | sa conclusion pratique tient (aucune falaise), son raisonnement est faux : `nanobody_validity.py` l'appelle ; la règle est dans le code mais pas dans les verdicts | §101 |
| « 26/26 époques jouables » (§96) | validation légère sans HMMER ; 15/23 avec les vraies portes | §99 |
| « gap fermé de +0,040, 4 wins sur 26 » (§97) | valeurs *prédites* du meilleur de 3 000 ; les 4 wins échouent la couche 1 | §98, §99 |
| « la porte V ≥ 82 coûte du score » (lecture 5 du lot `replay_check`, p = 0,006) | **faux positif de ma lecture** : elle comparait 6 choix chimériques à CDR3 court à 18 choix dominés par des CDR3 longs. Appariée par époque : +0,002 | §102 |
| « le hill-climbing fonctionne (+0,008/pas) » (ETAT, §95) | écarts de valeurs prédites en replay ; non mesuré | §98 |
| « 26674 et 26675 : refusées pour identité ≥ 95 % » (§94) | venait d'un journal du pod ; leur identité entière est **0,944 et 0,937** et leur Jaccard 0,755 et 0,609 : aucune règle de diversité ne les explique | §100 |

---

## 5. Ce qui reste ouvert

**Le lot `replay_check` a tourné (§102).** 70 séquences, 135 min. Verdict des lectures
écrites d'avance : la valeur prédite du replay est **invalide** (0,806 prédit, 0,714
mesuré) ; nous sommes **non compétitifs** (−0,062 de la médiane pour le meilleur de 2-3
mesures, 0 win) ; le surrogate **n'est pas établi** comme sélecteur, et la décomposition
exploratoire dit qu'il écarte les ratages sans classer le haut. Une de mes lectures
(la porte V) était un faux positif. **Non répondu : ce que vaut un best-of-15 mesuré**, car
ce lot ne mesure que 2-3 candidats par époque.

**Ce que le §103 ajoute : un écart d'opérateur d'édition, à tester sans sélection.** Le champ mute CDR3, CDR1/2 et charpente (3 / 4 / 6) et garde le score ; nous ne mutons que le CDR3 et le perdons. La réserve : leurs enfants sont probablement choisis après mesure. Un lot apparié (mêmes parents, trois opérateurs, aucune sélection) le tranche.

**Le lot d'édition appariée (§104-§105) est mesuré.** Copier la forme des éditions du champ (B) ne préserve **pas** le score sans sélection (médiane −0,098, σ 0,174, 19 % d'effondrés) ; notre opérateur A est serré mais à −0,083 ; laisser le CDR3 intact (B0) coûte moins (−0,057 ; 7/9 parents). Hors effondrés, A et B sont identiques (−0,083). L'effondrement suit la difficulté de la porte V (post hoc). Conclusion : le levier est la profondeur de mesure, pas l'opérateur.

**Mesuré (§109) : verdict DEGRADE, la boucle mesurer-garder-muter B0 perd ~0,06 par génération, la sélection ne se distingue pas du bruit.** Texte antérieur, conservé : la boucle mesurer-garder-muter, gen1 (54 séquences, ~2 h)**, puis gen2 construite sur ses scores. Le lot `shadow` (§106) reste en réserve, à découper en morceaux de 3-4 h. Ancien texte : le lot `shadow` (298 séquences, 19 époques, réglage/test séparés).** Sans réinscription ; la réinscription n'est nécessaire ni pour améliorer le miner ni pour le mesurer.

**La suite qui découle des données, sans TAO : le « shadow mining » (§102).** Rejouer des
époques passées sur un pod Lium avec la pile complète, mesurer 30 à 60 candidats par époque
et les comparer, **dans le même run BoltzGen**, aux vraies soumissions des concurrents
(`scripts/observe.py` sait le faire, mais il appelle l'ancien générateur `propose`, pas
`archive-edit`). Ce montage répond aux deux questions ouvertes (la profondeur de mesure,
et les niches où l'on peut gagner) sans se réinscrire.

**La règle de doublon : le code du validateur ne s'applique pas dans ses verdicts.**
Le guide amont dit « Jaccard 5-mer ≥ 0,9 contre les ~50 meilleures » ; le code que les
validateurs exécutent (`nanobody_validity.py`) indexe *toutes* les séquences et applique
`is_duplicate` (CDR3 ≥ 85 % = « même clonotype »). **Exécuté sur 811 soumissions
déposées** (§101), ce moteur en condamne 49 ; **81,6 % d'entre elles ont été notées,
comme les 82,3 % des autres** (p = 0,85). Il ne voit en outre que 58 % des jumeaux de CDR3
présents dans son index, à cause de son plafond de 500 voisins. Cause inconnue (contrôle
historique désactivé ? autre version ? autre index ?). Notre `cdr3_is_novel`, qui rejette
~23 % du pool, applique donc une règle que les verdicts n'appliquent pas. **Ne pas la
relâcher sans mesure** : voir §101 pour l'ordre des deux étapes.

**Autres questions sans réponse.** Pourquoi 26674 et 26675 ont été refusées. Pourquoi
26672 (le meilleur résultat du §96) et 26673 manquent au fichier `gpu_batch.csv`.
La famille `NRFPxRYVN` (§92).

**Décision qui n'est pas technique.** Se réinscrire engage du TAO ; le dépôt a pour
règle de ne pas en engager pendant la recherche. C'est au propriétaire de trancher,
pas à un agent.

---

## 6. Les erreurs de méthode qui reviennent

Elles ont chacune coûté au moins une heure de GPU ou une section retirée.

1. **Prédit n'est pas mesuré.** La valeur prédite du meilleur de N monte avec N, que
   le prédicteur sache classer ou non (§83, §89, §98). Toute affirmation de score
   doit dire si BoltzGen l'a mesurée.
2. **Un contrôle doit être du même genre que ce qu'il contrôle.** « Plus proche voisin
   contre paire au hasard » (§20) ; un échantillon pris dans une seule bande de score
   (§80 : restriction d'étendue) ; une médiane de 6 contre 18 séquences (§99).
3. **Écrire la lecture avant le run**, seuils compris, et la tester sur réponse
   plantée *avant* de lancer le GPU. Elle a attrapé deux défauts de mes propres
   lectures cette semaine.
4. **Vérifier d'où viennent les données d'un lot.** Un lot a pris ses donneurs dans
   des runs d'une autre cible (§90) ; `nova_lab/provenance.py` refuse maintenant tout
   fichier dont la cible n'est pas établie.
5. **Un outil qui échoue en silence est pire qu'un outil qui plante** : DSSP (§43),
   `hmmscan` (§99), TNP sous charge (§44), le filtre de nativité (§6 d'ETAT).
6. **Ne pas répéter une conclusion qu'on n'a pas vérifiée**, y compris la sienne
   (§100). Le journal est plein de ma propre « n-ième erreur de généralisation ».
7. **Un calcul parallèle muet est un calcul qu'on ne peut pas surveiller** : un pool
   `fork` après OpenMP s'est figé 42 minutes sans qu'aucun log ne le dise.

---

## 7. Carte des sections de FINDINGS

Légende : ✅ tient · ⛔ retirée ou remplacée (voir §4) · 🕘 mesurée sur l'ancienne cible
(la méthode vaut, les chiffres ne se transfèrent pas) · 🧭 bilan ou chronique.
*Les sections 🕘 ont été classées d'après leur titre et les retraits explicites du
texte, pas relues en entier.*

| sections | sujet | statut |
|---|---|---|
| §0-§2 | admission, pourquoi les 11 premières soumissions ont été refusées | 🕘 |
| §3, §3 bis, §3 ter | la PSH et son seuil | ⛔ (§43) |
| §4, §5, §5 ter | verrous du validateur, vivier périmé, interpréteurs | ✅ (règles) / 🕘 |
| §6-§8 | hypothèses fausses, mesures qui tiennent, budget d'époque, greffon J | ✅ budget, ✅ J (§7 ter) |
| §9, §18, §25, §42 | bilans de nuit | 🧭 |
| §10-§13 | champ, conception contrainte, sélection | ⛔ §11 (§55) ; 🕘 |
| §14 | « trois CDR conçus : réfutation nette » | ⛔ (§55) |
| §15-§18 | où est le problème, perturbation minimale, PSH | 🕘 |
| §19 | « l'unicité est le plafond » | ⛔ (§20) |
| §20 | « les gagnants remontent une lignée » | ⛔ (§100) |
| §21-§29 | distance, mécanisme, volume de sélection, 2ᵉ tirage | 🕘 |
| §30 | retrait des portes | ⛔ |
| §31-§41 | position, répliques, taux de reproduction, tableau de décision | 🕘 ; §41 = 🧭 |
| §43 | **la PSH n'était pas bruitée : DSSP ne tournait pas** | ✅ |
| §44 | qui refuse le champ, PR 102 | ✅ |
| §45-§51 | faux refus, goulot, IgLM, pistes, vivier conforme | 🕘 ; ✅ §51 (vivier) |
| §52 | borne 0,39 | ⛔ (§55) |
| §53-§56 | run profond, **porte de nouveauté** (§54), BoltzGen original | §54 : conclusion pratique ✅, raisonnement ⛔ (§101) |
| §57, §58, §61 | « place 3 sur 5 » | ⛔ |
| §59, §60, §62-§66 | bloc confiance, designs, mille designs, ODesign, 8AOK | 🕘 ; conception bornée vers 0,70 (§64) |
| §67-§72 | **nouvelle cible P05231**, nativité, germinal, hypothèse conformationnelle | ✅ (règles) |
| §73-§77 | observation de la cible, calibration, instrument | ✅ §77 (rétabli §92) ; ⛔ 0,004 (§90) |
| §78 | substitut ρ 0,58 | ⛔ (§83) |
| §79-§86 | transfert nul, apprentissage, ESM | ✅ |
| §87-§89 | `design_ptm` | ⛔ (§89) |
| §90 | lot `scramble` | ✅ avec corrections internes |
| §91 | « l'instrument n'a jamais été étalonné » | ⛔ (§92) |
| §92 | **l'instrument est exact, le verrou est le générateur** | ✅ |
| §93 | analyse du champ live | ✅ |
| §94 | hill-climbing, lignée | ⛔ prémisse (§100) |
| §95, §96, §97 | replay, repli chimérique, « gap fermé » | ⛔ (§98, §99) |
| §98 | **valeur prédite contre valeur réelle** | ✅ |
| §99 | **les vraies portes vident le repli chimérique** | ✅ |
| §100 | **les gagnants ne montent pas de lignée visible** | ✅ |
| §101 | **le moteur du validateur, exécuté** | ✅ |
| §104 | le lot d'édition appariée : construit, trois faits de faisabilité, lecture écrite | ✅ |
| §108 | sélection dirigée, gen1 mesurée (reproduit §105) ; gen2 construite | ✅ |
| §110 | lot de profondeur B0 construit ; prédiction écrite : non compétitif (ancres sous le meilleur du champ 9/9) | 🕘 en attente de mesure |
| §109 | **sélection dirigée, gen2 mesurée : DEGRADE, la boucle B0 ne tient pas** | ✅ |
| §107 | **sélection dirigée par la mesure : lot gen1 construit (gen2 après), lectures écrites** | ✅ (en attente de mesure) |
| §106 | **shadow mining : lot de mesure profonde construit, lectures écrites, réglage/test séparés** | ✅ (en attente de mesure) |
| §105 | **le lot d'édition appariée mesuré : B ne préserve pas, CDR3 intact coûte moins** | ✅ (post hoc signalé) |
| §103 | **les grappes de quasi-clones, et les éditions réparties du champ** | ✅ (exploratoire ; réserve de sélection) |
| §102 | **le lot `replay_check` : écrémeur, pas sélecteur ; −0,06 du champ** | ✅ (lecture 5 : faux positif, corrigé dans la section) |

---

## 8. Où est quoi

| pour… | voir |
|---|---|
| comprendre l'environnement, les pièges | `ETAT.md`, `DEPLOY.md`, `LIUM_DEPLOY.md` |
| reproduire le score des validateurs | `scripts/boltzgen_score.py` |
| lancer un lot sur Kaggle | `scripts/build_boltzgen_notebook.py`, puis **`scripts/verify_boltzgen_notebook.py`** |
| construire le lot en attente | `scripts/build_replay_check_batch.py` (lectures écrites dans son docstring) |
| mesurer le surrogate en prospectif | `scripts/prospective_surrogate_check.py` |
| construire / lire le lot d'édition appariée | `scripts/build_edit_operators_batch.py` |
| mesurer le comportement du champ | `scripts/winners_behaviour.py`, `scripts/dup_rule_acceptance.py`, `scripts/edit_operators.py` |
| exécuter le moteur du validateur (résultat : `data/measurements/filter_search.csv`) | `scripts/run_filter_search.py` |
| savoir contre quelle cible un fichier de scores a été noté | `nova_lab/provenance.py` |
| les scores GPU payés | `results/` (un fichier par run, avec colonne `target`) |
