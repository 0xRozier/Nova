"""Shadow mining : combien vaut un best-of-N MESURE, face au champ, sans se reinscrire.

POURQUOI. Le lot `replay_check` (§102) ne mesurait que 2-3 candidats par epoque : meilleur
a -0,062 de la mediane du champ, 0 win. Il ne dit rien de ce que donne une mesure PROFONDE,
et le §105 a ferme l'autre porte : aucun operateur d'edition teste (A, B, B0) n'atteint la
tolerance du champ sans selection. Le champ gagne en mesurant et en triant. On fait donc
pareil, hors ligne : pour chaque epoque rejouee, N candidats tires du pool fidele au live
(memes portes, HMMER present), tous mesures par BoltzGen, puis comparaison au champ de la
meme epoque. Aucun wallet, aucune chaine, aucun GitHub : c'est une mesure.

CE QUE LE LOT FAIT.
  - 22 epoques (26663-26684) : celles dont les pools sont dans `data/replay_check/` et dont
    le champ est consigne au §96 (field_best, field_med). 26679 (pool vide) est exclue.
  - N candidats par epoque (defaut 16), tires AU HASARD dans le pool apres retrait du quart
    inferieur selon le surrogate (le surrogate ecarte les ratages, 6/6 au §102 ; il ne classe
    pas le haut, donc on ne lui demande pas de choisir). Les epoques dont le pool compte moins
    de N candidats donnent tout leur pool.
  - 2 rivaux reels par epoque quand le champ est connu (la meilleure et la mediane de leurs
    soumissions notees), re-mesures dans le meme run : c'est l'etalonnage de l'instrument.
  - Les lignes sont rangees par profondeur (1er candidat de chaque epoque, puis le 2e...) :
    un run interrompu donne un verdict peu profond sur toutes les epoques, pas profond sur
    les premieres.

REGLAGE / TEST, FIXE AVANT LE RUN. Les epoques triees sont alternees : rang pair = REGLAGE,
rang impair = TEST. Tout changement d'operateur, de pool, de seuil ou de selection se decide
sur REGLAGE seul. TEST ne sert qu'a confirmer, une fois par version. Si un resultat decide
d'un changement et qu'on relit ensuite TEST pour le regler, TEST n'est plus un test.

LECTURES PRE-ENREGISTREES (seuils compris, ecrites avant le run).
  0. Instrument. Mediane de |rival re-mesure - rival note par le validateur| <= 0,027 sinon
     seules les comparaisons internes au run tiennent (reference : decalage -0,010, §92).
  1. Courbe de profondeur. Par epoque, E[max de n candidats mesures] pour n = 1, 2, 4, 8, N
     (esperance exacte sur les sous-ensembles, pas un tirage). Ecart a la mediane du champ,
     mediane sur les epoques. On rapporte aussi l'ecart-type entre epoques.
  2. SATURATION. gain(N/2 -> N) = mediane sur epoques de E[max N] - E[max N/2]. < 0,01 : mesurer
     plus profond n'apporte rien, le goulot est le pool ; >= 0,01 : la profondeur paie encore.
  3. LE VERDICT, sur TEST seul. ecart = max mesure des N - field_best de l'epoque. Part des
     epoques TEST avec ecart > 0 (« win ») :
       >= 30 % : competitif ; 10-30 % : marginal ; < 10 % : non competitif.
     Repere : replay_check, 0 win sur 22 avec 2-3 mesures. Avec ~11 epoques TEST, un 30 % se
     distingue mal de 15 % (IC binomial 95 % : 7-65 %) : le verdict est grossier, et c'est
     dit dans la sortie. Le meme calcul sur REGLAGE est rapporte a cote, pas pour juger.
  4. Ecart median a la mediane du champ de la meilleure mesure, REGLAGE contre TEST. Un
     ecart REGLAGE-TEST > 0,03 signale que l'on regle sur du bruit.
  5. Surrogate dans le pool. rho de Spearman (predit, mesure) en regroupant les epoques
     apres centrage par epoque. >= 0,30 : utilisable pour trier en plus de filtrer ; < 0,15 :
     filtre seulement. Repere : +0,28 prospectif (§98), 8/17 sur le haut (§102).
  6. Niches. Ecart (reading 3) par longueur de CDR3 : <= 12 contre >= 13, a titre descriptif
     (11 epoques de chaque cote au mieux : pas de test, une description).

LIMITES. Un seul run ; le champ est celui du §96 (valeurs validateur, un autre run BoltzGen :
bruit inter-run 0,0133) ; 22 epoques ; les pools <= 12 de CDR3 viennent du repli chimerique et
sont petits (0-1 221), parfois plus petits que N. Ce lot mesure le generateur actuel
(archive-edit + repli) ; l'operateur B0 (CDR3 intact, §105) est un lot suivant, a decider sur
REGLAGE.

Usage :
    python -m scripts.build_shadow_batch --out inputs/shadow_batch.csv --fresh P05231_nanobodies.csv [--n 16]
    python -m scripts.build_shadow_batch --analyse scores.csv --batch inputs/shadow_batch.csv
"""
import argparse
import json
import math
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from nova_lab import DATA_DIR, REPO_ROOT
from nova_lab.config import NANOBODY_TARGET
from scripts.build_replay_check_batch import field_table

TARGET = NANOBODY_TARGET[0]
SEED = 20261205
N_DEFAULT = 16
DROP_BOTTOM = 0.25
RIVALS_PER_EPOCH = 2

ABS_OFFSET = 0.027
SATURATED = 0.01
COMPETITIVE, MARGINAL = 0.30, 0.10
RHO_SORTS, RHO_FILTERS = 0.30, 0.15
OVERFIT = 0.03
DEPTHS = (1, 2, 4, 8)


def split_of(epochs) -> dict[int, str]:
    """Rang pair = reglage, rang impair = test, sur les epoques triees. Fixe, sans graine."""
    return {int(e): ("tune" if i % 2 == 0 else "test") for i, e in enumerate(sorted(epochs))}


def expected_max(values, n: int) -> float:
    """Esperance exacte du maximum de n valeurs tirees sans remise parmi `values`.

    Pour des valeurs triees v_1 <= ... <= v_m, P(le maximum est v_i) = C(i-1, n-1) / C(m, n)."""
    v = np.sort(np.asarray(values, float))
    m = len(v)
    if m == 0:
        return float("nan")
    n = min(n, m)
    total = math.comb(m, n)
    return float(sum(v[i - 1] * math.comb(i - 1, n - 1) for i in range(n, m + 1)) / total)


def binom_ci(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """Intervalle de Wilson pour une proportion."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (c - h, c + h)


# ---------------------------------------------------------------------------
# construction
# ---------------------------------------------------------------------------
def rivals_for(epoch: int, scored: pd.DataFrame, k: int) -> pd.DataFrame:
    """Les k rivaux reels d'une epoque : le meilleur, puis le plus proche de la mediane."""
    path = DATA_DIR / "submissions" / "submissions.jsonl"
    if not path.exists() or k <= 0:
        return pd.DataFrame()
    seqs = [json.loads(l)["sequences"][0] for l in path.open()
            if l.strip() and json.loads(l)["epoch"] == epoch and json.loads(l).get("sequences")]
    df = scored[scored["sequence"].isin(set(seqs))][["sequence", "design_iiptm"]].drop_duplicates("sequence")
    if df.empty:
        return df
    df = df.sort_values("design_iiptm", ascending=False).reset_index(drop=True)
    med = df["design_iiptm"].median()
    picks = [0]
    if k > 1 and len(df) > 1:
        picks.append(int((df["design_iiptm"] - med).abs().drop(index=0).idxmin()))
    return df.loc[picks].rename(columns={"design_iiptm": "validator_iiptm"})


def build(n: int = N_DEFAULT, fresh: str | None = None, log=lambda *a, **k: print(*a, flush=True)) -> pd.DataFrame:
    field = field_table()
    cache = DATA_DIR / "replay_check"
    scored = pd.read_parquet(DATA_DIR / "dataset" / f"{TARGET}_nanobodies.parquet")[
        ["sequence", "design_iiptm"]]
    archive = set(scored["sequence"])
    # Les soumissions des epoques rejouees sont plus recentes que le parquet : leurs scores
    # validateur viennent de l'archive telechargee (--fresh), sinon pas de rivaux re-mesures.
    rival_scores = (pd.read_csv(fresh, usecols=["sequence", "design_iiptm"]) if fresh else scored.iloc[:0])
    if not fresh:
        log("  pas de --fresh : aucun rival re-mesure, l'etalonnage de l'instrument (lecture 0) manquera")
    archive |= set(rival_scores["sequence"])
    rng = np.random.default_rng(SEED)
    pools = {}
    for f in sorted(cache.glob("pool_*.json")):
        p = json.loads(f.read_text())
        if p["epoch"] in set(field["epoch"]) and len(p["sequences"]) >= 2:
            pools[p["epoch"]] = p
    if not pools:
        raise SystemExit("aucun pool dans data/replay_check/ : lancer scripts.build_replay_check_batch d'abord")
    split = split_of(pools)
    taken, rows = set(), []
    for epoch in sorted(pools):
        p = pools[epoch]
        seqs, pred = np.array(p["sequences"]), np.array(p["predicted"])
        keep = pred >= np.quantile(pred, DROP_BOTTOM)
        idx = [i for i in rng.permutation(np.flatnonzero(keep))
               if seqs[i] not in taken and seqs[i] not in archive][:n]
        for slot, i in enumerate(idx):
            taken.add(seqs[i])
            rows.append(dict(sequence=seqs[i], arm="candidate", epoch=epoch, slot=slot,
                             predicted_iiptm=float(pred[i]), pool_size=len(seqs), path=p["path"],
                             validator_iiptm=np.nan))
        for slot, r in enumerate(rivals_for(epoch, rival_scores, RIVALS_PER_EPOCH).itertuples()):
            if r.sequence not in taken:
                taken.add(r.sequence)
                rows.append(dict(sequence=r.sequence, arm="rival", epoch=epoch, slot=slot,
                                 predicted_iiptm=np.nan, pool_size=len(seqs), path="field",
                                 validator_iiptm=float(r.validator_iiptm)))
        log(f"  epoque {epoch} {p['allowed_v']}/{p['cdr3_length']} [{p['path']}] pool {len(seqs)} : "
            f"{len(idx)} candidats [{split[epoch]}]")
    batch = pd.DataFrame(rows)
    batch["split"] = batch["epoch"].map(split)
    batch = batch.merge(field[["epoch", "allowed_v", "cdr3_length", "field_best", "field_med"]],
                        on="epoch", how="left")
    # profondeur d'abord : un run interrompu couvre toutes les epoques
    batch = batch.sort_values(["slot", "epoch", "arm"]).reset_index(drop=True)
    assert batch["sequence"].is_unique, "une sequence est repetee : BoltzGen la paierait deux fois"
    log(f"\n{len(batch)} sequences ({int((batch['arm'] == 'candidate').sum())} candidats, "
        f"{int((batch['arm'] == 'rival').sum())} rivaux) sur {batch['epoch'].nunique()} epoques")
    return batch


# ---------------------------------------------------------------------------
# lecture
# ---------------------------------------------------------------------------
def analyse(scores_path: str, batch_path: str, log=print) -> dict:
    scores, batch = pd.read_csv(scores_path), pd.read_csv(batch_path)
    df = batch.merge(scores[["sequence", "design_iiptm"]], on="sequence", how="left")
    df = df.rename(columns={"design_iiptm": "measured"})
    log(f"{int(df['measured'].notna().sum())} des {len(df)} sequences notees")
    res: dict = {}
    cand = df[(df["arm"] == "candidate") & df["measured"].notna()]
    riv = df[(df["arm"] == "rival") & df["measured"].notna() & df["validator_iiptm"].notna()]

    # 0. instrument
    if len(riv):
        diff = (riv["measured"] - riv["validator_iiptm"])
        res["offset"], res["abs_offset"] = float(diff.median()), float(diff.abs().median())
        res["instrument_ok"] = res["abs_offset"] <= ABS_OFFSET
        log(f"0. INSTRUMENT : {len(riv)} rivaux re-mesures, decalage median {res['offset']:+.4f}, "
            f"|ecart| median {res['abs_offset']:.4f} (seuil {ABS_OFFSET}) -> "
            f"{'PASSE' if res['instrument_ok'] else 'ECHEC : comparaisons internes seulement'}")
    else:
        res["instrument_ok"] = None
        log("0. INSTRUMENT : aucun rival re-mesure")

    # 1. profondeur
    per = []
    for e, g in cand.groupby("epoch"):
        row = {"epoch": e, "split": g["split"].iloc[0], "cdr3": g["cdr3_length"].iloc[0],
               "n": len(g), "field_best": g["field_best"].iloc[0], "field_med": g["field_med"].iloc[0]}
        for d in DEPTHS:
            row[f"max{d}"] = expected_max(g["measured"], d) if len(g) >= d else np.nan
        row["maxN"] = float(g["measured"].max())
        row["meanN"] = float(g["measured"].mean())
        per.append(row)
    per = pd.DataFrame(per)
    res["per_epoch"] = per
    if per.empty:
        log("aucun candidat note")
        return res
    log(f"\n1. COURBE DE PROFONDEUR (ecart a la mediane du champ, mediane sur {len(per)} epoques) :")
    curve = {}
    for d in DEPTHS:
        gap = (per[f"max{d}"] - per["field_med"]).dropna()
        curve[d] = float(gap.median()) if len(gap) else float("nan")
        log(f"   best-of-{d:<2d} : {curve[d]:+.3f}  (sigma entre epoques {gap.std():.3f}, n={len(gap)})")
    gapN = per["maxN"] - per["field_med"]
    curve["N"] = float(gapN.median())
    log(f"   best-of-N  : {curve['N']:+.3f}  (N = {int(per['n'].median())} en mediane)")
    res["curve"] = curve

    # 2. saturation
    half = int(per["n"].median() // 2)
    if half >= 1:
        ph = []
        for e, g in cand.groupby("epoch"):
            if len(g) > half:
                ph.append(expected_max(g["measured"], len(g)) - expected_max(g["measured"], half))
        res["gain_half_to_N"] = float(np.median(ph)) if ph else float("nan")
        log(f"\n2. SATURATION : gain best-of-{half} -> best-of-N = {res['gain_half_to_N']:+.4f} "
            f"-> {'la profondeur ne paie plus : le goulot est le pool' if res['gain_half_to_N'] < SATURATED else 'la profondeur paie encore'}")

    # 3. verdict sur TEST
    log("\n3. VERDICT (ecart = meilleur mesure - field_best de l'epoque) :")
    for sp in ("test", "tune"):
        s = per[per["split"] == sp].dropna(subset=["field_best"])
        k = int((s["maxN"] > s["field_best"]).sum())
        lo, hi = binom_ci(k, len(s))
        res[f"wins_{sp}"] = (k, len(s))
        tag = "  <- LE VERDICT" if sp == "test" else "  (pour memoire, pas pour juger)"
        log(f"   {sp.upper():5s} : {k}/{len(s)} epoques ou le meilleur depasse le meilleur du champ "
            f"({100 * k / max(len(s), 1):.0f} %, IC95 {100 * lo:.0f}-{100 * hi:.0f} %){tag}")
    k, m = res["wins_test"]
    share = k / m if m else float("nan")
    res["verdict"] = ("competitif" if share >= COMPETITIVE else "marginal" if share >= MARGINAL
                      else "non competitif")

    # 4. surajustement
    gt = (per[per["split"] == "test"]["maxN"] - per[per["split"] == "test"]["field_med"]).median()
    gu = (per[per["split"] == "tune"]["maxN"] - per[per["split"] == "tune"]["field_med"]).median()
    res["gap_test"], res["gap_tune"] = float(gt), float(gu)
    log(f"\n4. ECART MEDIAN A LA MEDIANE DU CHAMP : TEST {gt:+.3f}, REGLAGE {gu:+.3f} "
        f"-> {'on regle sur du bruit' if abs(gt - gu) > OVERFIT else 'pas de signe de surajustement'}")

    # 5. surrogate
    c = cand.assign(pc=cand["predicted_iiptm"] - cand.groupby("epoch")["predicted_iiptm"].transform("mean"),
                    mc=cand["measured"] - cand.groupby("epoch")["measured"].transform("mean"))
    rho = float(spearmanr(c["pc"], c["mc"])[0]) if len(c) > 5 else float("nan")
    res["rho"] = rho
    log(f"\n5. SURROGATE DANS LE POOL : rho centre par epoque = {rho:+.3f} -> "
        f"{'peut trier' if rho >= RHO_SORTS else 'filtre seulement' if rho < RHO_FILTERS else 'indecis'}")

    # 6. niches
    log("\n6. NICHES (descriptif) : ecart du meilleur a field_best, mediane")
    for name, s in (("CDR3 <= 12", per[per["cdr3"] <= 12]), ("CDR3 >= 13", per[per["cdr3"] >= 13])):
        s = s.dropna(subset=["field_best"])
        if len(s):
            log(f"   {name} : {(s['maxN'] - s['field_best']).median():+.3f} sur {len(s)} epoques")

    log(f"\nVERDICT sur TEST : {res['verdict'].upper()} ({k}/{m} epoques). "
        "Grossier : ~11 epoques, l'intervalle est large. Aucun changement ne se decide sur TEST.")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", help="ecrire le lot (CSV) et s'arreter")
    ap.add_argument("--n", type=int, default=N_DEFAULT, help="candidats mesures par epoque")
    ap.add_argument("--fresh", help="archive telechargee (CSV sequence, design_iiptm) pour les rivaux")
    ap.add_argument("--analyse", help="scores BoltzGen (CSV) a lire")
    ap.add_argument("--batch", help="le lot qui a ete envoye")
    a = ap.parse_args()
    if a.analyse:
        if not a.batch:
            ap.error("--analyse demande --batch")
        analyse(a.analyse, a.batch)
        return
    if not a.out:
        ap.error("choisir --out ou --analyse")
    batch = build(a.n, a.fresh)
    path = Path(a.out)
    path = path if path.is_absolute() else REPO_ROOT / path
    batch.to_csv(path, index=False)
    print(f"-> {path}")


if __name__ == "__main__":
    main()
