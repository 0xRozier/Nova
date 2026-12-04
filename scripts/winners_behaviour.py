"""Les gagnants d'epoque montent-ils vraiment une lignee, sur la cible VIVANTE ?

Le §20 l'a conclu sur 63 gagnants de l'ANCIENNE cible (Q9NZQ7), et le §94 en a
fait la base du hill-climbing du mineur (« les top miners reprennent leur
meilleur CDR3 connu, en mutent un tiers, ne gardent que ce qui monte »). Rien de
comparable n'avait ete mesure sur P05231. Ce script le mesure, sur les
soumissions de la chaine (scripts.fetch_submissions) notees par l'archive.

DEFAUT DU CONTROLE DU §20, corrige ici. Le §20 compare « gagnant -> son plus
proche ancetre » (similarite de CDR3 0,667) a « deux soumissions de meme longueur
tirees au hasard » (0,333). Ce n'est pas le meme objet : le plus proche voisin
parmi des milliers a TOUJOURS une similarite superieure a celle d'une paire au
hasard, gagnant ou non. Le bon temoin est le plus proche ancetre des
NON-gagnants de la meme epoque, qui ont la meme niche et le meme historique.

DEFINITIONS.
  - soumission notee : sa sequence figure dans l'archive publique (design_iiptm) ;
  - gagnant d'une epoque : la soumission notee de plus haut design_iiptm. C'est le
    proxy du §93 ; le vrai gagnant se decide au rang-somme de dix metriques ;
  - ancetre d'une soumission : une soumission anterieure (epoque strictement
    inferieure, ou archive du 27 novembre), de MEME longueur de CDR3 ;
  - similarite : `cdr_similarity(...)["CDR3"]` de nova_lab.nanobodies.

LECTURES PRE-ENREGISTREES (ecrites avant de regarder les donnees).
  1. Les gagnants sont-ils plus proches d'un ancetre que les autres ? Par epoque,
     d = sim(gagnant) - mediane(sim des non-gagnants). On rapporte la mediane des
     d et la part d'epoques ou d > 0. Soutenu si mediane(d) >= +0,10 ET d > 0 dans
     au moins 70 % des epoques. Non soutenu si mediane(d) < +0,05.
  2. La lignee est-elle celle du meme mineur ? Part des gagnants dont l'ancetre le
     plus proche (similarite >= 0,50, parmi les soumissions de la fenetre, seules a
     porter un mineur) vient du MEME hotkey, comparee a la meme part chez les
     non-gagnants. Soutenu si la part des gagnants est >= 40 % ET >= 2x celle des
     non-gagnants.
  3. Combien du CDR3 change-t-il d'un pas ? Mediane de la similarite gagnant ->
     ancetre, pour les gagnants qui ont un ancetre a >= 0,50. Le §20 annonce 0,667
     (« un tiers du mot »). Rapporte, sans seuil : c'est une description.

PUISSANCE. Le nombre d'epoques utilisables (celles qui ont >= 10 epoques
d'historique dans la fenetre) borne tout. En dessous de 15 epoques, aucune de ces
lectures ne tranche et le script le dit.

Usage:
    python -m scripts.winners_behaviour [--from-epoch 26663] [--to-epoch 26722]
"""
import argparse
import json

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

from nova_lab import DATA_DIR
from nova_lab.config import NANOBODY_TARGET
from nova_lab.nanobodies import regions

TARGET = NANOBODY_TARGET[0]
SUBS = DATA_DIR / "submissions" / "submissions.jsonl"
MIN_HISTORY = 10          # epoques de fenetre avant de lire un gagnant
MIN_SCORED = 8            # soumissions notees pour parler d'un gagnant
LINK = 0.50               # similarite minimale pour parler d'ancetre

R1_MEDIAN, R1_SHARE, R1_NOT = 0.10, 0.70, 0.05
R2_SHARE, R2_RATIO = 0.40, 2.0


def load(from_epoch: int, to_epoch: int, fresh_path: str) -> pd.DataFrame:
    """Une ligne par soumission notee : epoque, hotkey, sequence, CDR3, iiptm."""
    arch = pd.read_csv(fresh_path, usecols=["sequence", "design_iiptm"]).drop_duplicates("sequence")
    score = dict(zip(arch["sequence"], arch["design_iiptm"]))
    rows = []
    for path in sorted(SUBS.parent.glob("*.jsonl")):     # submissions.jsonl + part_*.jsonl
        for line in path.open():
            r = json.loads(line)
            if not from_epoch <= r["epoch"] <= to_epoch or r.get("status") != "ok":
                continue
            for s in r.get("sequences") or []:
                if s in score:
                    rows.append({"epoch": r["epoch"], "hotkey": r["hotkey"], "sequence": s,
                                 "iiptm": score[s]})
    df = pd.DataFrame(rows).drop_duplicates(["epoch", "sequence"])
    cdr = {s: regions(s) for s in df["sequence"].unique()}
    df["cdr3"] = df["sequence"].map(lambda s: (cdr[s] or {}).get("CDR3", ""))
    df["cdr1"] = df["sequence"].map(lambda s: (cdr[s] or {}).get("CDR1", ""))
    df["cdr2"] = df["sequence"].map(lambda s: (cdr[s] or {}).get("CDR2", ""))
    return df[df["cdr3"] != ""].reset_index(drop=True)


def prior_pool(snapshot_path) -> pd.DataFrame:
    """L'archive du 27 novembre : anterieure a toute la fenetre, sans mineur."""
    p = pd.read_parquet(snapshot_path, columns=["sequence", "cdr1", "cdr2", "cdr3"])
    p["epoch"], p["hotkey"] = -1, None
    return p


def nearest(row, pool: pd.DataFrame) -> tuple[float, object]:
    """Similarite de CDR3 de `row` a son plus proche ancetre de meme longueur.

    A longueur egale, `cdr_similarity` vaut 1 - (positions differentes) / longueur ;
    on le calcule ici d'un bloc pour toute la reserve de candidats.
    """
    cand = pool[pool["cdr3"].str.len() == len(row.cdr3)]
    if cand.empty:
        return 0.0, None
    arr = np.frombuffer("".join(cand["cdr3"]).encode(), dtype=np.uint8).reshape(len(cand), -1)
    me = np.frombuffer(row.cdr3.encode(), dtype=np.uint8)
    sims = 1.0 - (arr != me).sum(axis=1) / len(me)
    k = int(np.argmax(sims))
    return float(sims[k]), cand["hotkey"].iloc[k]


def analyse(df: pd.DataFrame, snapshot_path, log=print) -> dict:
    epochs = sorted(df["epoch"].unique())
    usable = [e for e in epochs if sum(x < e for x in epochs) >= MIN_HISTORY
              and (df["epoch"] == e).sum() >= MIN_SCORED]
    log(f"{len(df)} soumissions notees sur {len(epochs)} epochs ; "
        f"{len(usable)} epochs lisibles (>= {MIN_HISTORY} epochs d'historique, "
        f">= {MIN_SCORED} soumissions notees)")
    res: dict = {"n_epochs": len(usable)}
    if len(usable) < 15:
        res["verdict"] = "trop peu d'epochs pour trancher"
        log(f"ATTENTION : {len(usable)} epochs lisibles, sous 15 : aucune lecture ne tranche.")
    snap = prior_pool(snapshot_path)
    rows = []
    for e in usable:
        cur = df[df["epoch"] == e]
        pool = pd.concat([snap, df[df["epoch"] < e][["sequence", "cdr1", "cdr2", "cdr3", "epoch", "hotkey"]]],
                         ignore_index=True)
        win_idx = cur["iiptm"].idxmax()
        for r in cur.itertuples():
            sim, who = nearest(r, pool)
            rows.append({"epoch": e, "winner": r.Index == win_idx, "sim": sim,
                         "same_hotkey": (who == r.hotkey) if who is not None else False,
                         "linked": sim >= LINK and who is not None, "iiptm": r.iiptm})
        log(f"  epoque {e} faite")
    t = pd.DataFrame(rows)
    res["table"] = t

    # 1. winners vs non-winners
    d = []
    for e, g in t.groupby("epoch"):
        w, o = g[g["winner"]], g[~g["winner"]]
        if len(w) and len(o):
            d.append(float(w["sim"].iloc[0] - o["sim"].median()))
    d = np.array(d)
    res.update(r1_median=float(np.median(d)) if len(d) else np.nan,
               r1_share=float((d > 0).mean()) if len(d) else np.nan, r1_n=len(d))
    if len(d) >= 6:
        res["r1_p"] = float(wilcoxon(d, alternative="greater").pvalue)
    res["r1_state"] = ("soutenu" if res["r1_median"] >= R1_MEDIAN and res["r1_share"] >= R1_SHARE
                       else "non soutenu" if res["r1_median"] < R1_NOT else "indecis")
    log(f"\n1. GAGNANT vs NON-GAGNANTS (similarite au plus proche ancetre) sur {len(d)} epochs : "
        f"mediane de l'ecart {res['r1_median']:+.3f}, positif dans {res['r1_share']:.0%} "
        f"-> {res['r1_state']}")
    log(f"   similarite mediane : gagnants {t[t.winner].sim.median():.3f}, "
        f"autres {t[~t.winner].sim.median():.3f}")

    # 2. same miner
    wl, ol = t[t.winner & t.linked], t[~t.winner & t.linked]
    ws = float(wl["same_hotkey"].mean()) if len(wl) else np.nan
    os_ = float(ol["same_hotkey"].mean()) if len(ol) else np.nan
    res.update(r2_winners=ws, r2_others=os_, r2_n=len(wl))
    res["r2_state"] = ("soutenu" if ws >= R2_SHARE and ws >= R2_RATIO * os_
                       else "non soutenu")
    log(f"2. MEME MINEUR : {ws:.0%} des {len(wl)} gagnants a ancetre dans la fenetre le tirent du "
        f"meme hotkey, contre {os_:.0%} des autres -> {res['r2_state']}")

    # 3. taille du pas
    res["r3_median"] = float(wl["sim"].median()) if len(wl) else np.nan
    log(f"3. TAILLE DU PAS : similarite mediane gagnant -> ancetre = {res['r3_median']:.3f} "
        f"(le §20 annonce 0,667)")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-epoch", type=int, default=26663)
    ap.add_argument("--to-epoch", type=int, default=26722)
    ap.add_argument("--fresh", required=True, help="archive HF fraiche (CSV)")
    args = ap.parse_args()
    df = load(args.from_epoch, args.to_epoch, args.fresh)
    analyse(df, DATA_DIR / "dataset" / f"{TARGET}_nanobodies.parquet")


if __name__ == "__main__":
    main()
