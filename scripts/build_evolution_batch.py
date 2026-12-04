"""Selection dirigee par la mesure : la boucle « mesurer, garder, muter » monte-t-elle ?

POURQUOI. Le §105 a montre qu'aucun operateur d'edition ne conserve le score sans tri (B0, CDR3
intact, perd ~0,046 par enfant hors effondres). Le champ, lui, mesure ses enfants et garde les
bons. Notre generateur n'a aucune memoire entre deux mesures. Ce lot teste la boucle elle-meme,
sur de vraies mesures BoltzGen, et pas un operateur : GENERATION 1, des enfants de parents
reels (operateur B0) sont mesures ; on garde le meilleur enfant de chaque lignee ; GENERATION 2,
on en fait des petits-enfants, mesures a leur tour. Un temoin tire un autre enfant au hasard,
pour savoir si CHOISIR PAR LA MESURE apporte quelque chose de plus que la simple derive.
Aucun wallet, aucune chaine, aucun GitHub : c'est une mesure.

DEUX PASSES SUR GPU, la seconde dependant de la premiere (le choix se fait sur les scores) :
  gen1  9 parents (re-mesures, temoins) + 5 enfants B0 par parent        = 54 sequences, ~2 h
  gen2  par lignee : le MEILLEUR enfant de gen1 et un enfant TIRE AU HASARD parmi les autres,
        tous deux re-mesures dans la passe 2 (temoins), + 3 petits-enfants de chacun
                                                                           = 72 sequences, ~2 h 30
Les parents sont ceux du §104 (9, deja au plancher V, bande 0,78-0,84, CDR3 de 9 a 17).

POURQUOI RE-MESURER LES PARENTS DE GEN2. Le meilleur de 5 mesures est en partie du bruit
(« malediction du gagnant ») et le bruit inter-run vaut 0,0133 : comparer un petit-enfant a la
mesure de gen1 de son parent melangerait selection et bruit. Chaque petit-enfant se compare
donc a son parent mesure DANS LE MEME RUN.

LECTURES PRE-ENREGISTREES (seuils compris, ecrites avant le run).
  0. Instrument : mediane de |parent re-mesure - valeur d'archive| <= 0,027, sinon seules les
     comparaisons internes a un run tiennent.
  1. Gen1 reproduit-il le §105 ? Mediane de (enfant - parent) hors effondres (< 0,5) dans
     [-0,08 ; -0,02] : oui. On rapporte aussi la part d'effondres (§105 : 15 %).
  2. Malediction du gagnant. Mediane de (valeur gen1 - valeur re-mesuree) des parents choisis
     comme meilleurs : > +0,01 = une partie de la « selection » est du bruit.
  3. LE TEST CAUSAL. Par lignee, contraste = moyenne(petits-enfants du meilleur) -
     moyenne(petits-enfants du temoin au hasard). Choisir par la mesure aide si le contraste
     moyen >= +0,02 ET le meilleur gagne dans >= 6 lignees sur 9. N'aide pas si contraste
     moyen < +0,01. Entre les deux : indecis. PUISSANCE : ecart-type de la moyenne de 3
     petits-enfants ~0,03, d'ou une erreur-type du contraste moyen sur 9 lignees ~0,014 : un
     effet de 0,03 est detectable, un effet de 0,01 ne l'est pas.
  4. La boucle tient-elle ? Mediane de (petit-enfant du meilleur - son parent re-mesure) hors
     effondres : tient si >= -0,03 (gen1 perdait ~0,046 sans selection). Elle MONTE si le
     meilleur des 3 petits-enfants depasse le parent re-mesure dans >= 6 lignees sur 9 ET
     la mediane de ce meilleur gain est >= +0,005.
  5. Cumul. Par lignee, meilleur descendant (gen1 et petits-enfants du meilleur, ramenes a
     l'echelle de gen1 en retirant le decalage inter-run mesure sur le parent re-mesure) moins
     le parent de gen1. Mediane >= +0,01 et >= 5 lignees sur 9 : l'evolution AMELIORE le
     score ; sinon non.

VERDICT (decide par 3, 4, 5 dans cet ordre) :
  MONTE      : 3 « aide » et (4 « monte » ou 5 « ameliore ») -> integrer une boucle de mesure
               en ligne au miner (mesurer pendant l'epoque, garder, muter) ;
  TIENT      : 4 « tient » sans « monte » -> la boucle conserve le score mais ne le fait pas
               monter : le gain, s'il existe, est ailleurs ;
  DEGRADE    : 4 ne « tient » pas -> la boucle B0 n'est pas viable telle quelle.

LIMITES. 9 lignees, un seul parent par lignee, une seule generation de selection (le gain d'une
boucle longue ne se lit pas ici) ; B0 est legalise par la seule porte d'identite V (pas de
filtre de repliement) ; la lecture 3 a peu de puissance (voir ci-dessus) ; les parents sont
tous au plancher V, donc B0 y a peu de marge.

Usage :
    python -m scripts.build_evolution_batch --gen 1 --out inputs/evolution_gen1.csv
    python -m scripts.build_evolution_batch --gen 2 --gen1 inputs/evolution_gen1.csv \\
        --scores1 results/scores_nanobody_evolution1.csv --out inputs/evolution_gen2.csv
    python -m scripts.build_evolution_batch --analyse --gen1 inputs/evolution_gen1.csv \\
        --scores1 results/scores_nanobody_evolution1.csv --gen2 inputs/evolution_gen2.csv \\
        --scores2 results/scores_nanobody_evolution2.csv
"""
import argparse
import random
from pathlib import Path

import numpy as np
import pandas as pd

from nova_lab import REPO_ROOT
from nova_lab.nanobodies import germline_identity, regions
from scripts import build_edit_operators_batch as eo

K1, K2 = 5, 3                      # enfants par parent (gen1), petits-enfants par parent choisi (gen2)
SEED = 20261206
COLLAPSE = 0.5
ABS_OFFSET = 0.027
GEN1_REPRODUCES = (-0.08, -0.02)
WINNERS_CURSE = 0.01
HELPS_MEAN, HELPS_WINS, NOT_HELPS = 0.02, 6, 0.01
HOLDS = -0.03
CLIMB_WINS, CLIMB_GAIN = 6, 0.005
CUM_MEDIAN, CUM_LINEAGES = 0.01, 5


def _kids(par, k, rng, taken):
    kids, tries, _ = eo.propose(par, "B0", k, rng, taken)
    if len(kids) < k:
        print(f"  ATTENTION : {len(kids)}/{k} enfants legaux en {tries} propositions")
    return kids


def _meta(seq: str) -> dict:
    g = germline_identity(seq)
    return {"v_identity": g["V"]["identity_pct"], "j_identity": g["J"]["identity_pct"],
            "cdr3_length": len(regions(seq)["CDR3"])}


# ---------------------------------------------------------------------------
# generation 1
# ---------------------------------------------------------------------------
def build_gen1(log=print) -> pd.DataFrame:
    parents = eo.pick_parents(log=log)
    rng = random.Random(SEED)
    archive = set(pd.read_parquet(eo.DATA_DIR / "dataset" / f"{eo.TARGET}_nanobodies.parquet",
                                  columns=["sequence"])["sequence"])
    taken = archive | {p[3].seq for p in parents}
    rows = []
    for i, (_g, _r, row, par) in enumerate(parents):
        rows.append(dict(sequence=par.seq, arm="parent", lineage=i, gen=1, v_gene=par.v_gene,
                         archive_iiptm=par.iiptm, source="", hamming=0, layer1="ok", **_meta(par.seq)))
        for c in _kids(par, K1, rng, taken):
            rows.append(dict(sequence=c, arm="child", lineage=i, gen=1, v_gene=par.v_gene,
                             archive_iiptm=np.nan, source=par.seq,
                             hamming=sum(a != b for a, b in zip(c, par.seq)), layer1="ok", **_meta(c)))
        log(f"  lignee {i} : parent CDR3 {par.l3}, {K1} enfants")
    batch = pd.DataFrame(rows)
    assert batch["sequence"].is_unique
    return batch


# ---------------------------------------------------------------------------
# generation 2 : le choix se fait sur les scores
# ---------------------------------------------------------------------------
def choose(g1: pd.DataFrame, scores1: pd.DataFrame) -> pd.DataFrame:
    """Par lignee : le meilleur enfant mesure (hors effondres) et un temoin tire au hasard
    parmi les AUTRES enfants non effondres. Deterministe : graine fixee par lignee."""
    d = g1.merge(scores1[["sequence", "design_iiptm"]], on="sequence", how="left")
    d = d.rename(columns={"design_iiptm": "m1"})
    out = []
    for lin, g in d[d["arm"] == "child"].groupby("lineage"):
        ok = g[g["m1"].notna() & (g["m1"] >= COLLAPSE)].sort_values(["m1", "sequence"], ascending=[False, True])
        if len(ok) < 2:
            continue
        best = ok.iloc[0]
        others = ok.iloc[1:].reset_index(drop=True)
        rnd = others.iloc[random.Random(f"{SEED}-{lin}").randrange(len(others))]
        out.append({"lineage": lin, "sel": best.sequence, "sel_m1": best.m1,
                    "rnd": rnd.sequence, "rnd_m1": rnd.m1, "v_gene": best.v_gene})
    return pd.DataFrame(out)


def build_gen2(g1: pd.DataFrame, scores1: pd.DataFrame, log=print) -> pd.DataFrame:
    ch = choose(g1, scores1)
    if ch.empty:
        raise SystemExit("aucune lignee exploitable dans gen1")
    rng = random.Random(SEED + 1)
    archive = set(pd.read_parquet(eo.DATA_DIR / "dataset" / f"{eo.TARGET}_nanobodies.parquet",
                                  columns=["sequence"])["sequence"])
    taken = archive | set(g1["sequence"])
    rows = []
    for r in ch.itertuples():
        for kind in ("sel", "rnd"):
            seq, m1 = getattr(r, kind), getattr(r, f"{kind}_m1")
            meta = _meta(seq)
            row = {"sequence": seq, "v_identity": meta["v_identity"], "j_identity": meta["j_identity"],
                   "design_iiptm": m1}
            par = eo.Parent(row, regions(seq))
            par.v_gene = r.v_gene            # la lignee garde le gene V de son parent d'origine
            rows.append(dict(sequence=seq, arm=f"{kind}_parent", lineage=r.lineage, gen=2,
                             v_gene=r.v_gene, m1=m1, source="", hamming=0, layer1="ok", **meta))
            for c in _kids(par, K2, rng, taken):
                rows.append(dict(sequence=c, arm=f"{kind}_child", lineage=r.lineage, gen=2,
                                 v_gene=r.v_gene, m1=np.nan, source=seq,
                                 hamming=sum(a != b for a, b in zip(c, seq)), layer1="ok", **_meta(c)))
        log(f"  lignee {r.lineage} : meilleur {r.sel_m1:.3f}, temoin {r.rnd_m1:.3f}")
    batch = pd.DataFrame(rows)
    assert batch["sequence"].is_unique
    return batch


# ---------------------------------------------------------------------------
# lecture
# ---------------------------------------------------------------------------
def analyse_frames(g1: pd.DataFrame, g2: pd.DataFrame | None, log=print) -> dict:
    """g1 : colonnes arm, lineage, archive_iiptm, measured. g2 : arm, lineage, m1, measured."""
    res: dict = {}
    par = g1[g1["arm"] == "parent"].set_index("lineage")
    kids = g1[(g1["arm"] == "child") & g1["measured"].notna()].copy()
    kids["delta"] = kids["measured"] - kids["lineage"].map(par["measured"])

    diff = (par["measured"] - par["archive_iiptm"]).dropna()
    res["abs_offset"] = float(diff.abs().median()) if len(diff) else float("nan")
    res["instrument_ok"] = bool(res["abs_offset"] <= ABS_OFFSET)
    log(f"0. INSTRUMENT : |parent re-mesure - archive| median {res['abs_offset']:.4f} "
        f"(seuil {ABS_OFFSET}) -> {'PASSE' if res['instrument_ok'] else 'ECHEC'}")

    ok = kids[kids["measured"] >= COLLAPSE]
    res["gen1_median"] = float(ok["delta"].median())
    res["gen1_collapse"] = float((kids["measured"] < COLLAPSE).mean())
    lo, hi = GEN1_REPRODUCES
    log(f"1. GEN1 : {len(kids)} enfants, mediane delta hors effondres {res['gen1_median']:+.3f} "
        f"(sigma {ok['delta'].std():.3f}), effondres {100 * res['gen1_collapse']:.0f} % -> "
        f"{'reproduit le §105' if lo <= res['gen1_median'] <= hi else 'NE reproduit PAS le §105'}")
    if g2 is None or g2.empty:
        log("   (gen2 pas encore mesuree)")
        return res

    pm = g2[g2["arm"].isin(["sel_parent", "rnd_parent"])]
    sp = pm[pm["arm"] == "sel_parent"].set_index("lineage")
    rp = pm[pm["arm"] == "rnd_parent"].set_index("lineage")
    curse = (sp["m1"] - sp["measured"]).dropna()
    res["curse"] = float(curse.median())
    log(f"2. MALEDICTION DU GAGNANT : valeur gen1 - re-mesure des meilleurs, mediane {res['curse']:+.3f} "
        f"-> {'une partie de la selection est du bruit' if res['curse'] > WINNERS_CURSE else 'pas de signe net'}")

    gk = g2[g2["arm"].isin(["sel_child", "rnd_child"]) & g2["measured"].notna()]
    lin = sorted(set(sp.index) & set(rp.index))
    contr, wins = [], 0
    for l in lin:
        a = gk[(gk["arm"] == "sel_child") & (gk["lineage"] == l)]["measured"]
        b = gk[(gk["arm"] == "rnd_child") & (gk["lineage"] == l)]["measured"]
        if len(a) and len(b):
            contr.append(a.mean() - b.mean())
            wins += a.mean() > b.mean()
    res["contrast"], res["contrast_wins"], res["contrast_n"] = (
        float(np.mean(contr)) if contr else float("nan"), int(wins), len(contr))
    helps = res["contrast"] >= HELPS_MEAN and wins >= HELPS_WINS
    nothelp = res["contrast"] < NOT_HELPS
    res["helps"] = bool(helps)
    log(f"3. CHOISIR PAR LA MESURE : contraste moyen {res['contrast']:+.3f} ; le meilleur gagne dans "
        f"{wins}/{len(contr)} lignees -> {'AIDE' if helps else 'N AIDE PAS' if nothelp else 'INDECIS'}")

    sc = gk[gk["arm"] == "sel_child"].copy()
    sc["delta"] = sc["measured"] - sc["lineage"].map(sp["measured"])
    sc_ok = sc[sc["measured"] >= COLLAPSE]
    res["gen2_median"] = float(sc_ok["delta"].median()) if len(sc_ok) else float("nan")
    best_gain = sc.groupby("lineage")["delta"].max()
    climbs = int((best_gain > 0).sum())
    res["holds"] = bool(res["gen2_median"] >= HOLDS)
    res["climbs"] = bool(climbs >= CLIMB_WINS and best_gain.median() >= CLIMB_GAIN)
    log(f"4. LA BOUCLE TIENT-ELLE ? mediane (petit-enfant - parent re-mesure) hors effondres "
        f"{res['gen2_median']:+.3f} -> {'TIENT' if res['holds'] else 'NE TIENT PAS'} ; "
        f"le meilleur petit-enfant depasse son parent dans {climbs}/{len(best_gain)} lignees "
        f"(gain median {best_gain.median():+.3f}) -> {'MONTE' if res['climbs'] else 'ne monte pas'}")

    cum = []
    for l in lin:
        if l not in par.index or pd.isna(par.loc[l, "measured"]):
            continue
        shift = sp.loc[l, "measured"] - sp.loc[l, "m1"]
        cands = list(kids[kids["lineage"] == l]["measured"])
        cands += [m - shift for m in gk[(gk["arm"] == "sel_child") & (gk["lineage"] == l)]["measured"]]
        cands = [c for c in cands if c >= COLLAPSE - 0.0]
        if cands:
            cum.append(max(cands) - par.loc[l, "measured"])
    res["cum_median"] = float(np.median(cum)) if cum else float("nan")
    res["cum_n"] = int(sum(c > 0 for c in cum))
    res["improves"] = bool(res["cum_median"] >= CUM_MEDIAN and res["cum_n"] >= CUM_LINEAGES)
    log(f"5. CUMUL : meilleur descendant - parent, mediane {res['cum_median']:+.3f} ; "
        f"{res['cum_n']}/{len(cum)} lignees au-dessus du parent -> "
        f"{'AMELIORE' if res['improves'] else 'n ameliore pas'}")

    if res["helps"] and (res["climbs"] or res["improves"]):
        v = "MONTE"
        msg = "integrer une boucle de mesure en ligne au miner (mesurer pendant l'epoque, garder, muter)"
    elif res["holds"]:
        v = "TIENT"
        msg = "la boucle conserve le score sans le faire monter : le gain, s'il existe, est ailleurs"
    else:
        v = "DEGRADE"
        msg = "la boucle B0 n'est pas viable telle quelle"
    res["verdict"] = v
    log(f"\nVERDICT : {v} -> {msg}. 9 lignees, une generation de selection : lecture grossiere.")
    return res


def _load(batch_path, scores_path):
    b, s = pd.read_csv(batch_path), pd.read_csv(scores_path)
    return b.merge(s[["sequence", "design_iiptm"]], on="sequence", how="left").rename(
        columns={"design_iiptm": "measured"})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gen", type=int, choices=(1, 2))
    ap.add_argument("--analyse", action="store_true")
    ap.add_argument("--gen1")
    ap.add_argument("--gen2")
    ap.add_argument("--scores1")
    ap.add_argument("--scores2")
    ap.add_argument("--out")
    a = ap.parse_args()
    if a.analyse:
        g1 = _load(a.gen1, a.scores1)
        g2 = _load(a.gen2, a.scores2) if a.gen2 and a.scores2 else None
        analyse_frames(g1, g2)
        return
    if a.gen == 1:
        batch = build_gen1()
    elif a.gen == 2:
        if not (a.gen1 and a.scores1):
            ap.error("--gen 2 demande --gen1 et --scores1")
        batch = build_gen2(pd.read_csv(a.gen1), pd.read_csv(a.scores1))
    else:
        ap.error("choisir --gen ou --analyse")
    if not a.out:
        ap.error("--out manquant")
    path = Path(a.out)
    path = path if path.is_absolute() else REPO_ROOT / path
    batch.to_csv(path, index=False)
    print(f"\n{len(batch)} sequences -> {path}")


if __name__ == "__main__":
    main()
