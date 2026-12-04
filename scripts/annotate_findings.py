"""Pose un bandeau de statut sous le titre des sections de FINDINGS retirees ou remplacees.

Le journal est chronologique et GARDE ses erreurs : c'est sa regle (ETAT §7, « consigner
les refutations aussi soigneusement que les resultats »). On ne supprime donc rien. On
ajoute, sous le titre, une ligne qui dit que la section est retiree ou remplacee et par
quoi, pour qu'un lecteur qui arrive par un lien ne prenne pas une erreur pour un fait.
La table d'ou vient chaque bandeau est docs/SYNTHESE.md §4.

Idempotent : un bandeau deja pose (marqueur `[statut]`) n'est pas repose.

Usage: python -m scripts.annotate_findings
"""
import re
from pathlib import Path

FINDINGS = Path(__file__).resolve().parent.parent / "docs" / "FINDINGS.md"
MARK = "[statut]"

# (debut du titre, texte du bandeau)
BANNERS = [
    ("## 3. ", "⛔ **Partiellement remplacé.** La mesure de PSH de cette section venait d'un DSSP qui ne tournait pas : notre échelle *est* celle du validateur, le bruit vaut 1,74 et non 4,01 (§43)."),
    ("## 3bis. ", "⛔ **Partiellement remplacé.** Mesures de PSH faites avec le DSSP cassé du §43."),
    ("## 3ter. ", "⛔ **Retiré.** « La PSH ne se calibre pas, rupture à 96 » était un artefact d'installation (§43)."),
    ("## 11. ", "⛔ **Retiré.** La population comparée n'avait pas de cystéine canonique : protéines cassées (§55)."),
    ("## 14. ", "⛔ **Retiré.** « Réfutation nette » comparait le greffage à des designs sans pont disulfure (§55)."),
    ("## 19. ", "⛔ **Retiré.** « La règle d'unicité est le plafond » est fausse : généralisation hâtive (§20, §21)."),
    ("## 20. ", "⛔ **Prémisse non soutenue sur la cible vivante.** Mesuré sur 63 gagnants de l'ancienne cible avec un contrôle mal posé (plus proche voisin contre paire au hasard). Refait sur P05231 : les gagnants ne sont pas plus proches d'un ancêtre que les autres (§100)."),
    ("## 52. ", "⛔ **Retiré en partie.** La borne de 0,39 vient de designs sans cystéine (§55). La moitié sur le greffage tient."),
    ("## 57. ", "⛔ **Retiré.** « Place 3 sur 5 » : un candidat sur 120, ne se reproduit pas (§58, §61)."),
    ("## 77. ", "⚠️ **Rétabli par le §92 après un doute (§91).** Le chiffre « 0,004 de déplacement par permutation » est retiré : σ = 0,060 sur 14 donneurs (§90)."),
    ("## 78. ", "⛔ **Retiré.** Le ρ 0,58 et le « facteur 100 » étaient de l'amplitude, pas de la prédiction (§83)."),
    ("## 87. ", "⛔ **Fermé par le §89.** Le prédicteur de `design_ptm` ne généralise pas (prospectif +0,145)."),
    ("## 90. ", "⚠️ **Corrigé en cours de section** : le « record 0,4457 » n'est pas soumettable (identité V 79,6 < 82)."),
    ("## 91. ", "⛔ **Remplacé par le §92.** L'instrument n'est pas déprimé : il reproduit le validateur à ρ +1,000 sur les séquences conformes."),
    ("## 95. ", "⛔ **Valeurs prédites, sans les portes du validateur.** Voir §98 (prédit contre réel) et §99 (couverture réelle)."),
    ("## 96. ", "⛔ **Retiré.** « 26/26 époques jouables » venait d'une validation légère sans HMMER : 15 époques sur 23 avec les vraies portes (§99)."),
    ("## 97. ", "⛔ **Retiré.** « Gap fermé, 4 wins sur 26 » est la valeur *prédite* du meilleur de 3 000 ; les 4 wins échouent la couche 1 (§98, §99)."),
]


def main() -> None:
    lines = FINDINGS.read_text().split("\n")
    out, added = [], []
    for i, line in enumerate(lines):
        out.append(line)
        if not line.startswith("## "):
            continue
        nxt = "\n".join(lines[i + 1:i + 4])
        for prefix, banner in BANNERS:
            if line.startswith(prefix) and MARK not in nxt:
                out += ["", f"> {MARK} {banner}"]
                added.append(line[:60])
                break
    FINDINGS.write_text("\n".join(out))
    print(f"{len(added)} bandeaux poses")
    for a in added:
        print("  ", a)
    seen = {p for p, _ in BANNERS}
    missing = [p for p in seen if not any(l.startswith(p) for l in lines)]
    if missing:
        print("titres introuvables :", missing)


if __name__ == "__main__":
    main()
