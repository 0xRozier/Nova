"""Profondeur B0 : que vaut un meilleur-de-N mesure, en une generation, contre le champ ?

POURQUOI. Le §109 a ferme la boucle a plusieurs generations (B0 perd ~0,06 par generation, la
selection ne se distingue pas du bruit). Reste ce que la mesure profonde peut faire en UNE
generation : un enfant B0 (CDR3 intact, ~10 substitutions de la region V) perd ~0,054 en mediane
sans tri, mais la queue haute existe (meilleur de 45 : +0,016). Le champ tient son score parce
qu'il mesure et garde ; on mesure ici, hors ligne, a quelle profondeur B0 rejoint le champ.
Aucun wallet, aucune chaine, aucun GitHub.

PLAN. Pour chaque epoque rejouee (gene V et longueur de CDR3 imposes) :
  - les P = 4 meilleurs parents de l'archive dans cette niche (iiptm valideur, couche 1 ok,
    distincts : Jaccard 5-mer < 0,8) ;
  - N = 32 enfants B0, legaux (porte V + couche 1), repartis a parts egales sur les parents ;
  - 1 « ancre » : le meilleur parent, RE-MESURE dans le meme run (etalonne l'instrument et donne la
    reference de l'enfant).
Les lignes sont rangees par profondeur (le 1er enfant de chaque epoque, puis le 2e...) et coupees en
morceaux de ~68 sequences (~2 h 15 sur 2 T4) : chaque morceau couvre TOUTES les epoques, et les
resultats se lisent des le premier.

REGLAGE / TEST. Meme alternance que `build_shadow_batch` (rang pair = reglage, impair = test) sur les
epoques eligibles. Par defaut le lot ne contient que REGLAGE ; TEST (`--splits test`) ne se lance
qu'une fois, pour confirmer, apres toute decision prise sur REGLAGE.

LIMITE DE METHODE, A LIRE. Les parents sont tires de l'archive entiere : le parquet n'a pas de colonne
d'epoque, donc la coupure « seulement ce qui existait a l'epoque » n'est pas appliquee. Un parent peut
dater d'apres l'epoque rejouee (look-ahead). L'effet attendu est petit (les meilleurs parents d'une
niche varient peu d'une epoque a l'autre : 0,79-0,81 pour la plupart), mais il favorise le lot ; on le
dit dans le verdict.

LECTURES PRE-ENREGISTREES (seuils compris, ecrites avant le run).
  0. Instrument. |ancre re-mesuree - iiptm d'archive| median <= 0,027. Le decalage median est
     retire de tous les enfants avant comparaison au champ (valeurs validateur) ; au-dela du seuil,
     seules les comparaisons internes tiennent.
  1. Profil. delta = enfant - ancre (meme epoque, meme run) : mediane hors effondres (< 0,5), part
     d'effondres. Repere : §109, -0,054 et 9 % (gen1).
  2. COURBE DE PROFONDEUR. E[max de n enfants] (esperance exacte), n = 1, 2, 4, 8, 16, 32, a
     profondeur egale sur toutes les epoques (n limite au plus petit nombre d'enfants mesures par
     epoque). Ecart a field_med et a field_best, mediane sur les epoques.
  3. LA DECISION. Part des epoques ou le meilleur enfant (decalage retire) depasse field_best, a la
     plus grande profondeur disponible :
       >= 30 % : competitif -> lancer TEST pour confirmer ; 10-30 % : marginal -> plus profond
       ou meilleurs parents ; < 10 % : non competitif -> la profondeur B0 ne suffit pas.
     Avec ~9-10 epoques, 30 % se distingue mal de 15 % (IC de Wilson rapporte) : decision grossiere.
  4. SATURATION. gain(N/2 -> N) = mediane de E[max N] - E[max N/2] : < 0,01 = mesurer plus profond
     n'apporte rien (le goulot est la queue de l'operateur) ; >= 0,01 = la profondeur paie encore.
  5. LE PARENT COMPTE-T-IL ? ecart (ancre - field_best) en mediane, et rho de Spearman entre
     l'ancre et le meilleur enfant, sur les epoques. Si l'ancre est deja sous field_best, aucun enfant
     B0 (qui perd) ne le rattrapera en moyenne : le levier est alors la niche, pas la profondeur.

COUT. A ~2 min/sequence sur T4 : 33 sequences par epoque et ~10 epoques de reglage = ~330
sequences, ~11 h en 5 morceaux de ~2 h 15. Sur le pod 2xRTX4090 (vitesse non mesuree ici), moins.

Usage :
    python -m scripts.build_depth_batch --out inputs/depth_batch.csv [--n 32] [--splits tune]
    python -m scripts.build_depth_batch --analyse scores1.csv [scores2.csv ...] --batch inputs/depth_batch.csv
"""
import argparse
import json
import random
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from nova_lab import DATA_DIR, REPO_ROOT
from nova_lab.nanobodies import germline_identity
from scripts import build_edit_operators_batch as eo
from scripts.build_replay_check_batch import field_table
from scripts.build_shadow_batch import binom_ci, expected_max, split_of

TARGET = eo.TARGET
SEED = 20261207
N_DEFAULT, PARENTS, CHUNK = 32, 4, 68
PARENT_DISTINCT = 0.80
MIN_PARENTS = 3
COLLAPSE = 0.5
ABS_OFFSET = 0.027
SATURATED = 0.01
COMPETITIVE, MARGINAL = 0.30, 0.10
DEPTHS = (1, 2, 4, 8, 16, 32)


def eligible_epochs() -> list[dict]:
    """Epoques avec niche connue (pool du replay_check), champ consigne au §96, >= 3 parents."""
    field = field_table().set_index("epoch")
    d = pd.read_parquet(DATA_DIR / "dataset" / f"{TARGET}_nanobodies.parquet")
    d = d[(d.v_identity >= 82) & (d.j_identity >= 86)].copy()
    d["L"] = d["cdr3"].str.len()
    out = []
    for f in sorted((DATA_DIR / "replay_check").glob("pool_*.json")):
        p = json.loads(f.read_text())
        e = p["epoch"]
        if e not in field.index:
            continue
        v, L = p["allowed_v"], p["cdr3_length"]
        n = d[d["v_genes"].astype(str).str.contains(v + r"\b", regex=True) & (d["L"] == L)]
        if len(n) >= MIN_PARENTS:
            out.append({"epoch": e, "v": v, "L": L, "field_best": float(field.loc[e, "field_best"]),
                        "field_med": float(field.loc[e, "field_med"]), "niche": n})
    split = split_of([o["epoch"] for o in out])
    for o in out:
        o["split"] = split[o["epoch"]]
    return out


def pick_parents(niche: pd.DataFrame, reg: pd.DataFrame, k: int) -> list:
    chosen = []
    for _, row in niche.sort_values(["design_iiptm", "sequence"], ascending=[False, True]).iterrows():
        if row.sequence not in reg.index:
            continue
        if all(eo.jac(row.sequence, c.seq) < PARENT_DISTINCT for c in chosen):
            rg = reg.loc[row.sequence]
            chosen.append(eo.Parent(row, {x: rg[x] for x in
                                          ("FR1", "CDR1", "FR2", "CDR2", "FR3", "CDR3", "FR4")}))
        if len(chosen) == k:
            break
    return chosen


def build(n: int = N_DEFAULT, splits=("tune",), log=print) -> pd.DataFrame:
    reg = pd.read_csv(DATA_DIR / "prebuilt" / f"{TARGET}_regions.csv").set_index("sequence")
    archive = set(pd.read_parquet(DATA_DIR / "dataset" / f"{TARGET}_nanobodies.parquet",
                                  columns=["sequence"])["sequence"])
    rng = random.Random(SEED)
    taken = set(archive)
    rows = []
    for ep in eligible_epochs():
        if ep["split"] not in splits:
            continue
        parents = pick_parents(ep["niche"], reg, PARENTS)
        if len(parents) < MIN_PARENTS:
            log(f"  epoque {ep['epoch']} : {len(parents)} parents distincts, ignoree")
            continue
        for p in parents:
            p.v_gene = ep["v"]                # la niche impose le gene V
        per = -(-n // len(parents))
        kids = []
        for p in parents:
            c, tries, _ = eo.propose(p, "B0", per, rng, taken)
            kids.append(c)
            if len(c) < per:
                log(f"  ATTENTION epoque {ep['epoch']} : {len(c)}/{per} enfants pour un parent "
                    f"({tries} propositions)")
        base = dict(epoch=ep["epoch"], split=ep["split"], v_gene=ep["v"], cdr3_length=ep["L"],
                    field_best=ep["field_best"], field_med=ep["field_med"])
        rows.append(dict(sequence=parents[0].seq, arm="anchor", slot=0, parent_iiptm=parents[0].iiptm,
                         source="", hamming=0, **base))
        order = [(j, c[j]) for j in range(per) for c in kids if j < len(c)]
        for slot, (j, seq) in enumerate(order[:n], start=1):
            src = next(p for p, c in zip(parents, kids) if seq in c)
            rows.append(dict(sequence=seq, arm="child", slot=slot, parent_iiptm=src.iiptm,
                             source=src.seq, hamming=sum(a != b for a, b in zip(seq, src.seq)), **base))
        log(f"  epoque {ep['epoch']} {ep['v']}/{ep['L']} [{ep['split']}] parents "
            f"{[round(p.iiptm, 3) for p in parents]} : {min(n, len(order))} enfants")
    batch = pd.DataFrame(rows)
    assert not batch.empty, "aucune epoque dans les splits demandes"
    assert batch.sequence[batch.arm == "child"].is_unique
    batch = batch.sort_values(["slot", "epoch"]).reset_index(drop=True)
    batch["chunk"] = batch.index // CHUNK
    log(f"\n{len(batch)} sequences, {batch['epoch'].nunique()} epoques, {batch['chunk'].nunique()} morceaux")
    return batch


# ---------------------------------------------------------------------------
# lecture
# ---------------------------------------------------------------------------
def analyse_frames(df: pd.DataFrame, log=print) -> dict:
    """df : arm, epoch, split, field_best, field_med, parent_iiptm, measured (NaN = pas encore note)."""
    res: dict = {}
    anc = df[(df["arm"] == "anchor") & df["measured"].notna()].set_index("epoch")
    kid = df[(df["arm"] == "child") & df["measured"].notna()].copy()
    if anc.empty or kid.empty:
        log("rien a lire")
        return res

    diff = anc["measured"] - anc["parent_iiptm"]
    off = float(diff.median())
    res["offset"], res["abs_offset"] = off, float(diff.abs().median())
    res["instrument_ok"] = bool(res["abs_offset"] <= ABS_OFFSET)
    log(f"0. INSTRUMENT : {len(anc)} ancres, decalage median {off:+.4f}, |ecart| median "
        f"{res['abs_offset']:.4f} (seuil {ABS_OFFSET}) -> "
        f"{'PASSE, decalage retire' if res['instrument_ok'] else 'ECHEC : comparaisons internes seulement'}")
    shift = off if res["instrument_ok"] else 0.0
    kid["adj"] = kid["measured"] - shift
    kid["delta"] = kid["measured"] - kid["epoch"].map(anc["measured"])

    ok = kid[kid["measured"] >= COLLAPSE]
    res["median_delta"] = float(ok["delta"].median())
    res["collapse"] = float((kid["measured"] < COLLAPSE).mean())
    log(f"1. PROFIL : {len(kid)} enfants sur {kid['epoch'].nunique()} epoques, mediane (enfant - ancre) hors "
        f"effondres {res['median_delta']:+.3f}, effondres {100 * res['collapse']:.0f} % (§109 : -0,054, 9 %)")

    per = []
    for e, g in kid.groupby("epoch"):
        a = anc.loc[e] if e in anc.index else None
        row = {"epoch": e, "split": g["split"].iloc[0], "n": len(g), "field_best": g["field_best"].iloc[0],
               "field_med": g["field_med"].iloc[0], "anchor": a["measured"] - shift if a is not None else np.nan,
               "maxN": g["adj"].max()}
        for d in DEPTHS:
            row[f"max{d}"] = expected_max(g["adj"], d) if len(g) >= d else np.nan
        per.append(row)
    per = pd.DataFrame(per)
    res["per_epoch"] = per
    nmin = int(per["n"].min())
    depths = [d for d in DEPTHS if d <= nmin]
    log(f"\n2. COURBE DE PROFONDEUR ({len(per)} epoques ; profondeur commune max = {nmin}) :")
    res["curve"] = {}
    for d in depths:
        gm = (per[f"max{d}"] - per["field_med"]).median()
        gb = (per[f"max{d}"] - per["field_best"]).median()
        res["curve"][d] = (float(gm), float(gb))
        log(f"   best-of-{d:<2d} : {gm:+.3f} vs mediane du champ, {gb:+.3f} vs meilleur du champ")

    top = max(depths) if depths else 1
    wins = int((per[f"max{top}"] > per["field_best"]).sum())
    lo, hi = binom_ci(wins, len(per))
    share = wins / len(per)
    res["wins"], res["n_epochs"] = wins, len(per)
    res["verdict"] = ("competitif" if share >= COMPETITIVE else "marginal" if share >= MARGINAL
                      else "non competitif")
    log(f"\n3. DECISION (best-of-{top}, decalage retire) : {wins}/{len(per)} epoques ou le meilleur enfant "
        f"depasse le meilleur du champ ({100 * share:.0f} %, IC95 {100 * lo:.0f}-{100 * hi:.0f} %) -> "
        f"{res['verdict'].upper()}")
    nxt = {"competitif": "lancer TEST (`--splits test`) pour confirmer",
           "marginal": "aller plus profond ou changer de parents avant TEST",
           "non competitif": "la profondeur B0 ne suffit pas"}[res["verdict"]]
    log(f"   -> {nxt}")

    half = top // 2
    if half >= 1:
        gain = (per[f"max{top}"] - per[f"max{half}"]).median()
        res["gain"] = float(gain)
        log(f"\n4. SATURATION : gain best-of-{half} -> best-of-{top} = {gain:+.4f} -> "
            f"{'la profondeur ne paie plus : le goulot est la queue de l operateur' if gain < SATURATED else 'la profondeur paie encore'}")

    gap = (per["anchor"] - per["field_best"]).median()
    rho = float(spearmanr(per["anchor"], per["maxN"])[0]) if len(per) > 4 else float("nan")
    res["anchor_gap"], res["rho_anchor"] = float(gap), rho
    log(f"\n5. LE PARENT : ancre - field_best = {gap:+.3f} en mediane ; rho(ancre, meilleur enfant) = {rho:+.2f}"
        + ("\n   l'ancre est deja sous le meilleur du champ : un enfant B0 (qui perd) ne le rattrape "
           "pas en moyenne ; le levier est la niche ou le parent, pas la profondeur." if gap < 0 else ""))
    log("\nLimite de methode : parents tires de l'archive entiere (pas de coupure a l'epoque) : le lot est favorise.")
    return res


def _load(batch_path, score_paths):
    b = pd.read_csv(batch_path)
    s = pd.concat([pd.read_csv(p)[["sequence", "design_iiptm"]] for p in score_paths]).drop_duplicates("sequence")
    return b.merge(s, on="sequence", how="left").rename(columns={"design_iiptm": "measured"})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out")
    ap.add_argument("--n", type=int, default=N_DEFAULT)
    ap.add_argument("--splits", default="tune", help="tune, test ou tune,test")
    ap.add_argument("--analyse", nargs="+")
    ap.add_argument("--batch")
    a = ap.parse_args()
    if a.analyse:
        if not a.batch:
            ap.error("--analyse demande --batch")
        analyse_frames(_load(a.batch, a.analyse))
        return
    if not a.out:
        ap.error("choisir --out ou --analyse")
    batch = build(a.n, tuple(a.splits.split(",")))
    path = Path(a.out)
    path = path if path.is_absolute() else REPO_ROOT / path
    batch.to_csv(path, index=False)
    for c, g in batch.groupby("chunk"):
        cp = path.with_name(f"{path.stem}_part{c + 1}.csv")
        g.to_csv(cp, index=False)
    print(f"-> {path} (+ {batch['chunk'].nunique()} morceaux *_partK.csv)")


if __name__ == "__main__":
    main()
