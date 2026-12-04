"""Quelle edition preserve le score ? Ce que les soumissions du champ en disent.

Notre generateur (archive-edit) permute l'interieur du CDR3 d'une sequence d'archive. Cette
operation deplace le score de sigma = 0,060, sans direction (§90). Les soumissions du champ
sont des vraies editions notees par les validateurs : pour chacune on retrouve son PARENT
(la sequence anterieure de meme longueur a distance de Hamming minimale), on localise les
mutations par region (CDR1, CDR2, CDR3, charpente), et on mesure child - parent.

Ce n'est PAS une preuve de filiation : le plus proche voisin de meme longueur n'est pas
forcement le vrai parent. On n'analyse que les enfants a <= MAX_DIST substitutions de leur
voisin, ou la parente est tres probable (l'identite entiere est alors >= 87 %), et on le dit.

QUESTIONS (ecrites avant de regarder ; l'analyse est exploratoire, pas un test) :
  Q1. Quelle part des soumissions notees a un parent a <= MAX_DIST substitutions ? Les
      gagnants d'epoque et les cinq plus gros operateurs sont-ils differents des autres ?
  Q2. Par classe d'edition (mutations seulement en CDR3 / seulement en CDR1-CDR2 / seulement
      en charpente / mixte), que vaut mediane(enfant - parent) ? Regle de lecture : une
      classe PRESERVE le score si sa mediane est >= -0,02 avec n >= 15 ; elle le DEGRADE si
      elle est <= -0,05.
  Q3. Meme comparaison restreinte aux parents a >= 0,72 : un parent deja haut ne peut
      guere que baisser (regression vers la moyenne), donc comparer les classes a niveau de
      parent egal est la seule comparaison juste.

LIMITES. Selection : on ne voit que les enfants que les validateurs ont notes. Parente :
voir ci-dessus. Nombre : ~700 soumissions, dont une fraction a un parent proche.

Usage:
    python -m scripts.edit_operators --fresh P05231_nanobodies.csv [--max-dist 15]
"""
import argparse
import glob
import json
from collections import defaultdict

import numpy as np
import pandas as pd

from nova_lab import DATA_DIR
from nova_lab.config import NANOBODY_TARGET
from scripts import winners_behaviour as wb

TARGET = NANOBODY_TARGET[0]
MAX_DIST = 15
PRESERVE, DEGRADE, MIN_N = -0.02, -0.05, 15
HIGH_PARENT = 0.72


def repos() -> dict:
    out = {}
    for path in glob.glob(str(DATA_DIR / "submissions" / "*.jsonl")):
        for line in open(path):
            r = json.loads(line)
            out[(r["epoch"], r["hotkey"])] = r["path"].split("/")[0]
    return out


def region_of(pos: int, bounds: dict) -> str:
    for name, (lo, hi) in bounds.items():
        if lo <= pos < hi:
            return name
    return "FR4"


def bounds_of(seq: str, cdr1: str, cdr2: str, cdr3: str) -> dict | None:
    a = seq.find(cdr1)
    b = seq.find(cdr2, a + len(cdr1)) if a >= 0 else -1
    c = seq.find(cdr3, b + len(cdr2)) if b >= 0 else -1
    if min(a, b, c) < 0:
        return None
    return {"FR1": (0, a), "CDR1": (a, a + len(cdr1)), "FR2": (a + len(cdr1), b),
            "CDR2": (b, b + len(cdr2)), "FR3": (b + len(cdr2), c), "CDR3": (c, c + len(cdr3))}


def classify(n3: int, n12: int, nfr: int) -> str:
    kinds = [n3 > 0, n12 > 0, nfr > 0]
    if sum(kinds) == 1:
        return "CDR3 seul" if n3 else "CDR1/CDR2 seul" if n12 else "charpente seule"
    return "mixte"


def measure(df: pd.DataFrame, snapshot: pd.DataFrame, max_dist: int, log=print) -> pd.DataFrame:
    rp = repos()
    df = df.copy()
    df["repo"] = [rp.get((e, h), "?") for e, h in zip(df["epoch"], df["hotkey"])]
    win_idx = df.groupby("epoch")["iiptm"].idxmax()
    df["winner"] = df.index.isin(win_idx)

    rows = []
    epochs = sorted(df["epoch"].unique())
    for e in epochs:
        pool = pd.concat([snapshot[["sequence", "iiptm"]],
                          df[df["epoch"] < e][["sequence", "iiptm"]]], ignore_index=True)
        by_len = defaultdict(list)
        for i, s in enumerate(pool["sequence"]):
            by_len[len(s)].append(i)
        mats = {L: (np.frombuffer("".join(pool["sequence"].iloc[ix]).encode(), dtype=np.uint8)
                    .reshape(len(ix), L), pool["iiptm"].iloc[ix].to_numpy(),
                    pool["sequence"].iloc[ix].to_numpy()) for L, ix in by_len.items()}
        for r in df[df["epoch"] == e].itertuples():
            L = len(r.sequence)
            base = {"epoch": e, "repo": r.repo, "winner": r.winner, "iiptm": r.iiptm, "dist": np.nan}
            if L not in mats:
                rows.append(base)
                continue
            mat, sc, seqs = mats[L]
            child = np.frombuffer(r.sequence.encode(), dtype=np.uint8)
            d = (mat != child).sum(1)
            d = np.where(d == 0, 10 ** 6, d)                 # ne pas se prendre pour parent
            k = int(np.argmin(d))
            base["dist"] = int(d[k])
            if d[k] > max_dist:
                rows.append(base)
                continue
            b = bounds_of(r.sequence, r.cdr1, r.cdr2, r.cdr3)
            if b is None:
                rows.append(base)
                continue
            pos = np.where(mat[k] != child)[0]
            regs = [region_of(int(p), b) for p in pos]
            n3 = sum(x == "CDR3" for x in regs)
            n12 = sum(x in ("CDR1", "CDR2") for x in regs)
            nfr = len(regs) - n3 - n12
            base.update(parent_iiptm=float(sc[k]), delta=r.iiptm - float(sc[k]), n3=n3, n12=n12,
                        nfr=nfr, klass=classify(n3, n12, nfr),
                        # detail de la charpente : FR1-FR3 appartiennent a la region V (identite V),
                        # FR4 a la region J (identite J) ; les confondre a cache ou vont les mutations
                        nfr13=sum(x in ("FR1", "FR2", "FR3") for x in regs),
                        nfr4=sum(x == "FR4" for x in regs),
                        positions=",".join(str(int(q)) for q in pos), parent_seq=str(seqs[k]), sequence=r.sequence)
            rows.append(base)
        log(f"  epoque {e} faite")
    return pd.DataFrame(rows)


def report(t: pd.DataFrame, log=print) -> dict:
    res = {"n": len(t)}
    has = t["klass"].notna()
    res["with_parent"] = float(has.mean())
    log(f"\n{len(t)} soumissions notees ; {has.mean():.0%} ont un parent a <= {MAX_DIST} substitutions")
    log("\nQ1. part avec parent proche :")
    for lab, mask in (("gagnants d'epoque", t["winner"]), ("autres", ~t["winner"])):
        s = t[mask]
        log(f"  {lab:20s} n={len(s):4d}  parent proche {s['klass'].notna().mean():.0%}")
    top5 = t["repo"].value_counts().head(5).index
    for r in top5:
        s = t[t["repo"] == r]
        log(f"  {r:20s} n={len(s):4d}  parent proche {s['klass'].notna().mean():.0%}  "
            f"(mediane des substitutions : {s['dist'].median():.0f})")
    rest = t[~t["repo"].isin(top5)]
    log(f"  {'autres operateurs':20s} n={len(rest):4d}  parent proche {rest['klass'].notna().mean():.0%}")

    c = t[has].copy()
    log("\nQ2. enfant - parent, par classe d'edition :")
    log(f"  {'classe':18s} {'n':>4s} {'mediane':>8s} {'moyenne':>8s}   lecture")
    res["classes"] = {}
    for k, g in c.groupby("klass"):
        med = g["delta"].median()
        tag = ("PRESERVE" if med >= PRESERVE and len(g) >= MIN_N else
               "DEGRADE" if med <= DEGRADE and len(g) >= MIN_N else
               "n trop petit" if len(g) < MIN_N else "intermediaire")
        res["classes"][k] = (len(g), float(med), tag)
        log(f"  {k:18s} {len(g):4d} {med:+8.3f} {g['delta'].mean():+8.3f}   {tag}")

    h = c[c["parent_iiptm"] >= HIGH_PARENT]
    log(f"\nQ3. meme chose, parents >= {HIGH_PARENT} (a niveau de parent egal) :")
    res["classes_high"] = {}
    for k, g in h.groupby("klass"):
        med = g["delta"].median()
        tag = ("PRESERVE" if med >= PRESERVE and len(g) >= MIN_N else
               "DEGRADE" if med <= DEGRADE and len(g) >= MIN_N else
               "n trop petit" if len(g) < MIN_N else "intermediaire")
        res["classes_high"][k] = (len(g), float(med), tag)
        log(f"  {k:18s} {len(g):4d} {med:+8.3f}   {tag}")
    log("\nprofil des editions (mediane des mutations par region) :")
    for lab, g in (("gagnants", c[c["winner"]]), ("autres", c[~c["winner"]])):
        if len(g):
            log(f"  {lab:10s} n={len(g):3d}  CDR3 {g['n3'].median():.0f}  CDR1/2 {g['n12'].median():.0f}  "
                f"FR1-3 {g['nfr13'].median():.0f}  FR4 {g['nfr4'].median():.0f}  |  parent iiptm median {g['parent_iiptm'].median():.3f}")
    return res


def ours(csv: str, snapshot: pd.DataFrame, max_dist: int) -> pd.DataFrame:
    """Les memes mesures sur NOS candidats (un lot BoltzGen), pour comparer a niveau egal.

    Le champ ne montre que les enfants que ses operateurs ont choisis apres mesure ; nos
    bras `random_pool` ne sont pas choisis. La comparaison utile est donc par bras.
    """
    from nova_lab.nanobodies import regions
    s = pd.read_csv(csv).rename(columns={"design_iiptm": "iiptm"})
    reg = {x: regions(x) for x in s["sequence"]}
    s = s[[reg[x] is not None for x in s["sequence"]]].copy()
    for c in ("CDR1", "CDR2", "CDR3"):
        s[c.lower()] = [reg[x][c] for x in s["sequence"]]
    s["hotkey"] = "nous"
    s["epoch"] = s["epoch"].astype(int)
    t = measure(s.reset_index(drop=True), snapshot, max_dist, log=lambda *a, **k: None)
    t["arm"] = s.reset_index(drop=True)["arm"].values
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ours", help="CSV de scores d'un de nos lots (colonnes sequence, epoch, arm, design_iiptm)")
    ap.add_argument("--fresh", required=True)
    ap.add_argument("--from-epoch", type=int, default=26663)
    ap.add_argument("--to-epoch", type=int, default=26722)
    ap.add_argument("--max-dist", type=int, default=MAX_DIST)
    args = ap.parse_args()
    snap = pd.read_parquet(DATA_DIR / "dataset" / f"{TARGET}_nanobodies.parquet",
                           columns=["sequence", "design_iiptm"]).rename(columns={"design_iiptm": "iiptm"})
    if args.ours:
        o = ours(args.ours, snap, args.max_dist)
        has = o["klass"].notna()
        print(f"{len(o)} de nos sequences ; {has.mean():.0%} ont un parent a <= {args.max_dist} substitutions")
        for arm, g in o.groupby("arm"):
            c = g[g["klass"].notna()]
            if len(c):
                d = c["delta"]
                print(f"  {arm:12s} n={len(c):2d}  mediane {d.median():+.3f}  ecart-type {d.std():.3f}  "
                      f"p5/p95 [{d.quantile(.05):+.3f}, {d.quantile(.95):+.3f}]  "
                      f"mutations CDR3/CDR1-2/FR1-3/FR4 (med.) {c.n3.median():.0f}/{c.n12.median():.0f}/{c.nfr13.median():.0f}/{c.nfr4.median():.0f}")
        return
    df = wb.load(args.from_epoch, args.to_epoch, args.fresh)
    t = measure(df, snap, args.max_dist, log=lambda *a, **k: None)
    t.to_csv(DATA_DIR / "measurements" / "edit_operators.csv", index=False)
    report(t)


if __name__ == "__main__":
    main()
