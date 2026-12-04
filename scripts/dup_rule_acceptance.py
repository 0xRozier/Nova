"""La regle de doublon que notre generateur applique est-elle celle du validateur ?

`propose_from_archive` rejette tout candidat dont le CDR3 est identique a >= 85 %
a un CDR3 d'archive (`cdr3_is_novel`), parce que `is_duplicate` (utils/nanobodies.py
amont) declare « meme clonotype » a partir de 0,85. Sur 3 000 candidats, ce rejet
en retire ~700 (23 %) et force des mutations de CDR3 qui coutent du score.

Ce script mesure ce que le validateur FAIT : parmi les soumissions reellement
deposees (scripts.fetch_submissions), quelle part est NOTEE (presente dans
l'archive publique), selon la similarite de son CDR3 a une soumission anterieure.
Les soumissions refusees sont dans les engagements de la chaine mais pas dans
l'archive : c'est ce qui permet de lire un taux d'acceptation et pas seulement
une repartition d'acceptees.

Resultat du 4 decembre 2026 (FINDINGS 100) : aucune falaise a 0,85. Mais deux
hypotheses de mecanisme ont ete testees ici et ont echoue : le prefiltre k-mer
(Jaccard 5-mer >= 0,30, `SearchConfig.coarse_filter`) et le retard d'indexation
de l'archive HuggingFace. Le script rapporte les deux, pour qu'on ne les reteste pas.

LIMITE. « Non notee » ne veut pas dire « refusee pour doublon » : cela couvre aussi
la couche 1, la developpabilite et les epoques pas encore notees. Le taux de base
(~82 %) est la reference, pas 100 %.

Usage:
    python -m scripts.fetch_submissions --from-epoch 26690 --to-epoch 26722
    python -m scripts.dup_rule_acceptance --fresh P05231_nanobodies.csv [--to-epoch 26708]
"""
import argparse
import glob
import json

import numpy as np
import pandas as pd

from nova_lab import DATA_DIR
from nova_lab.config import NANOBODY_TARGET
from nova_lab.nanobodies import regions

TARGET = NANOBODY_TARGET[0]
K = 5
CDR3_BANDS = [0, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.01]
RETRIEVE_JACCARD = 0.30            # SearchConfig.coarse_filter.jaccard_threshold (filtre amont)


def kmers(s: str) -> set:
    return {s[i:i + K] for i in range(len(s) - K + 1)}


def jaccard(a: str, b: str) -> float:
    A, B = kmers(a), kmers(b)
    return len(A & B) / len(A | B)


def load_submitted(fresh: str, to_epoch: int) -> pd.DataFrame:
    scored = set(pd.read_csv(fresh, usecols=["sequence"])["sequence"])
    rows = []
    for path in glob.glob(str(DATA_DIR / "submissions" / "*.jsonl")):
        for line in open(path):
            r = json.loads(line)
            if r["epoch"] > to_epoch or r.get("status") != "ok":
                continue
            for s in r.get("sequences") or []:
                rows.append({"epoch": r["epoch"], "sequence": s, "scored": s in scored})
    d = pd.DataFrame(rows).drop_duplicates(["epoch", "sequence"])
    reg = {s: regions(s) for s in d["sequence"].unique()}
    d["cdr3"] = d["sequence"].map(lambda s: (reg[s] or {}).get("CDR3", ""))
    return d[d["cdr3"] != ""].reset_index(drop=True)


def measure(d: pd.DataFrame) -> pd.DataFrame:
    snap = pd.read_parquet(DATA_DIR / "dataset" / f"{TARGET}_nanobodies.parquet",
                           columns=["sequence", "cdr3"])
    snap["old"] = True
    out = []
    for e, cur in d.groupby("epoch"):
        win = d[d["epoch"] < e][["sequence", "cdr3"]].copy()
        win["old"] = False
        pool = pd.concat([snap, win], ignore_index=True)
        for r in cur.itertuples():
            cand = pool[pool["cdr3"].str.len() == len(r.cdr3)]
            if cand.empty:
                out.append((e, r.scored, 0.0, np.nan, False))
                continue
            arr = np.frombuffer("".join(cand["cdr3"]).encode(), dtype=np.uint8).reshape(len(cand), -1)
            sims = 1 - (arr != np.frombuffer(r.cdr3.encode(), dtype=np.uint8)).sum(1) / len(r.cdr3)
            twins = np.where(sims >= 0.85)[0]
            if len(twins) == 0:
                out.append((e, r.scored, float(sims.max()), np.nan, False))
                continue
            jmax = max(jaccard(r.sequence, cand["sequence"].iloc[k]) for k in twins)
            out.append((e, r.scored, float(sims.max()), jmax, bool(cand["old"].iloc[twins].any())))
    return pd.DataFrame(out, columns=["epoch", "scored", "cdr3_sim", "max_jaccard", "twin_old"])


def report(t: pd.DataFrame, log=print) -> dict:
    res = {"n": len(t), "base": float(t["scored"].mean())}
    log(f"{len(t)} sequences soumises, dont {res['base']:.1%} notees (taux de base)")
    log("\n--- taux de notation par bande de similarite de CDR3 au plus proche ancetre ---")
    for lo, hi in zip(CDR3_BANDS[:-1], CDR3_BANDS[1:]):
        s = t[(t["cdr3_sim"] >= lo) & (t["cdr3_sim"] < hi)]
        if len(s) >= 15:
            log(f"  [{lo:.2f},{hi:.2f}) : n={len(s):4d}  notees {s['scored'].mean():5.1%}")
    h = t[t["cdr3_sim"] >= 0.85]
    res["twins_n"], res["twins_scored"] = len(h), float(h["scored"].mean())
    log(f"\njumeaux (CDR3 >= 0,85) : n={len(h)}, notes {res['twins_scored']:.0%} (base {res['base']:.0%})")
    for lab, sub in (("Jaccard < 0,30 (non retrouves par le prefiltre)", h[h["max_jaccard"] < RETRIEVE_JACCARD]),
                     ("Jaccard >= 0,30 (retrouves)", h[h["max_jaccard"] >= RETRIEVE_JACCARD]),
                     ("au moins un jumeau ANCIEN (indexe)", h[h["twin_old"]]),
                     ("jumeaux RECENTS seulement", h[~h["twin_old"]]),
                     ("jumeau ancien ET retrouvable", h[h["twin_old"] & (h["max_jaccard"] >= RETRIEVE_JACCARD)])):
        if len(sub):
            log(f"  {lab:48s} n={len(sub):3d}  notes {sub['scored'].mean():.0%}")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fresh", required=True, help="archive HF fraiche (CSV)")
    ap.add_argument("--to-epoch", type=int, default=26708,
                    help="derniere epoque assez ancienne pour etre notee")
    args = ap.parse_args()
    report(measure(load_submitted(args.fresh, args.to_epoch)))


if __name__ == "__main__":
    main()
