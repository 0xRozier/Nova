"""Le lot d'edition appariee : notre operateur d'edition contre celui du champ, sans selection.

POURQUOI (FINDINGS 103). Les soumissions du champ sont des editions de ~13 substitutions
reparties en CDR3 (3), CDR1/CDR2 (4) et charpente FR1-FR3 (6), qui preservent le score :
enfant - parent, mediane -0,004, sigma 0,037. Les notres ne mutent presque que le CDR3 et
perdent -0,04 a -0,11, sigma 0,13-0,16. Mais les enfants du champ sont probablement choisis
APRES mesure, les notres non : on ne peut pas dire si l'operateur du champ est doux ou si
ses operateurs trient. Ce lot le separe : memes parents, aucune selection, tout mesure dans
UN seul run.

DEUX FAITS DE FAISABILITE, mesures avant de concevoir ce lot et qui orientent le design :
  - notre operateur n'est FAISABLE que si (interieur du CDR3 + budget V) >= le nombre de
    mismatches requis (ceil(0,055 x longueur) + 1). Le budget V est int((identite V - 82,5)
    x 0,98) : il vaut 0 pour 90 % des parents realistes (compliants, iiptm 0,78-0,84).
    Resultat : 17 % seulement de ces parents sont editables ; 0 % pour CDR3 <= 12.
  - une edition etalee SANS tenir compte du germinal est quasi impossible sous le plancher
    V >= 82 : 10 mutations de V placees au hasard sur un parent a 82,7 sont toutes
    legales avec une probabilite voisine de zero. Le champ y arrive, donc il choisit ses
    positions (51 % des mutations V tombent sur un residu qui s'ecarte deja du germinal,
    pour 17 % attendus au hasard). Le build mesure ce taux et le consigne.

QUATRE TYPES DE SEQUENCES, deux groupes de parents :
  parent (re-mesure dans le run : c'est la reference de chaque enfant)
  A   notre operateur, tel que propose_from_archive l'applique (mutations conservatives du
      CDR3, puis CDR1/CDR2 dans la limite du budget V). Groupe G1 seulement : G2 n'est pas
      editable par lui.
  B   operateur du champ : 3 mutations conservatives de CDR3 + 10 mutations de la region V
      (CDR1/CDR2 et FR1-FR3), dont 5 sur positions conformes au germinal, 3 retours au
      germinal, 2 mouvements libres (la composition mesuree sur le champ : 49 / 27 / 25 %),
      CDR1/CDR2 surponderes comme chez le champ (40 % des mutations V).
  B0  comme B mais CDR3 INTACT : isole ce que coute de toucher a la boucle de liaison.
  Les enfants sont les k premiers candidats LEGAUX, dans l'ordre de generation : aucun tri,
  aucun surrogate, aucune mesure avant le run.

  G1 : parents editables par A (CDR3 long ou budget V > 0) : arms A, B, B0.
  G2 : parents non editables par A (CDR3 court) : arms B, B0. C'est la ou nous ne savons pas
       jouer aujourd'hui, et ou nous sommes le plus pres du champ (FINDINGS 102).

LECTURES PRE-ENREGISTREES (ecrites avant le run, seuils compris). delta = iiptm(enfant) -
iiptm(parent re-mesure dans le meme run).
  0. Instrument. Mediane de (parent re-mesure - parent de l'archive) : |.| <= 0,027 (2 sigma)
     pour que les valeurs soient comparables a celles du champ. Sinon, seules les comparaisons
     INTERNES au lot (lectures 1 a 4) tiennent.
  1. Profil par bras (mediane, ecart-type, part a +-0,03 du parent, part a plus de 0,10 en
     dessous), a lire contre le champ : mediane -0,004, sigma 0,037, 70 %, 1 %.
  2. B preserve-t-il le score ? OUI si mediane(delta_B) >= -0,02 ET sigma(delta_B) <= 0,06 ET
     au moins 50 % des enfants a +-0,03 de leur parent. NON si mediane(delta_B) < -0,05.
  3. B contre A, apparie par parent (G1) : pour chaque parent, mediane de ses 3 enfants par
     bras ; contraste = B - A. B est MEILLEUR si le contraste moyen >= +0,03 ET B gagne sur
     au moins 4 parents sur 5. A ~ B si |contraste moyen| < 0,02. Sinon indecis.
  4. B0 contre B, apparie par parent (G1 et G2) : le CDR3 intact apporte quelque chose si le
     contraste moyen B0 - B >= +0,02 ET B0 gagne sur au moins 6 parents sur 9.
  5. Rendement (consigne au build, pas au GPU) : part des propositions legales par bras, et
     part des propositions legales d'une edition etalee uniformement (le temoin « C »).

VERDICTS. Ils dependent d'abord de la lecture 2 (B preserve-t-il ?), qui est la question. OUI et
B meilleur que A : l'operateur du champ, copie, preserve le score SANS selection ; notre
generateur a un defaut de conception, et il ne peut meme pas editer 83 % des parents. OUI sans
avantage etabli sur A : l'ecart du §103 n'est pas la selection seule. NON : copier la forme des
editions du champ ne suffit pas, leur avantage est de mesurer et de trier ; le levier est la
profondeur de mesure (shadow mining). La lecture 3 ne peut dire « A ~ B » que si le bruit est
faible (erreur-type du contraste ~0,05 a sigma 0,12) : « indecis » est la reponse normale.

PUISSANCE. 5 parents appaires en G1, 9 en tout : les contrastes ne decident que d'un effet de
l'ordre de 0,03-0,05 ou plus. C'est celui qu'on cherche (ecart -0,04 a -0,11 contre -0,004).

Usage:
    python -m scripts.build_edit_operators_batch --out inputs/kaggle_edit_operators.csv
    python -m scripts.build_edit_operators_batch --analyse scores.csv --batch inputs/kaggle_edit_operators.csv
"""
import argparse
import math
import random

import numpy as np
import pandas as pd

from nova_lab import DATA_DIR, REPO_ROOT
from nova_lab.cdr3_generators import J_TAIL, ArchiveEditGenerator, _conservative_sub
from nova_lab.config import NANOBODY_TARGET
from nova_lab.nanobodies import check_sequence, germline_identity
from scripts.propose_nanobody import assemble

TARGET = NANOBODY_TARGET[0]
K = 3                                   # enfants par parent et par bras
SEED = 20261204
V_GENE_LEN = 98
G1_LENGTHS = [15, 15, 17, 17, 14]       # parents editables par A
G2_LENGTHS = [9, 10, 12, 13]            # parents que A ne sait pas editer
PARENT_IIPTM = (0.78, 0.84)             # la bande des parents du champ (mediane 0,80-0,81)
PARENT_CENTER = 0.805
PARENT_DISTINCT = 0.80                  # Jaccard 5-mer maximal entre deux parents
N_CDR3_B = 3
V_MOVES = {"cost": 5, "gain": 3, "free": 2}    # composition mesuree sur le champ : 49 / 27 / 25 %
CDR12_WEIGHT = 2.3                      # 40 % des mutations V du champ sont en CDR1/CDR2
PROTECTED_IMGT = {42, 49, 50}           # hallmarks VHH
PROTECTED_AA = {"C", "W"}
CDR12_IMGT = set(range(27, 39)) | set(range(56, 66))
V_MAX_IMGT = 104

# Seuils pre-enregistres
ABS_OFFSET = 0.027
PRESERVE_MEDIAN, PRESERVE_SIGMA, PRESERVE_SHARE, NOT_PRESERVE = -0.02, 0.06, 0.50, -0.05
BETTER_MEAN, BETTER_WINS_G1, SAME = 0.03, 4, 0.02
CDR3_MEAN, CDR3_WINS = 0.02, 6
WITHIN = 0.03


# ---------------------------------------------------------------------------
# un parent, avec ce qu'il faut pour l'editer
# ---------------------------------------------------------------------------
def _alleles():
    from anarci.germlines import all_germlines
    return {a: dict(enumerate(r, 1)) for a, r in all_germlines["V"]["H"]["human"].items()}


ALLELES = None


def imgt_map(seq: str) -> dict | None:
    """Position IMGT -> indice dans la sequence, par le meme alignement que germline_identity."""
    from anarci.anarci import check_for_j, run_hmmer
    recs = [("q", seq)]
    try:
        al = run_hmmer(recs, ncpu=1, hmmer_species=None)
        check_for_j(recs, al, "imgt")
    except Exception:
        return None
    _, sv, det = al[0]
    if len(sv) != 1 or det[0]["chain_type"] != "H":
        return None
    st = dict(sv[0])
    return {p: st[(p, "m")] for p in range(1, 129) if st.get((p, "m")) is not None}


class Parent:
    def __init__(self, row, regions: dict):
        global ALLELES
        ALLELES = ALLELES or _alleles()
        self.seq, self.r = row["sequence"], regions
        self.iiptm = float(row["design_iiptm"])
        self.v_identity, self.j_identity = float(row["v_identity"]), float(row["j_identity"])
        self.l3 = len(regions["CDR3"])
        g = germline_identity(self.seq)
        self.v_gene = g["V"]["genes"][0]
        self.imgt = imgt_map(self.seq)
        self.idx2p = {i: p for p, i in self.imgt.items()}
        sc, self.best = self._best_allele(self.seq)
        self.ref = ALLELES[self.best]
        interior = max(0, self.l3 - 3 - min(J_TAIL, self.l3))
        v_budget = max(0, int((self.v_identity - 82.5) * V_GENE_LEN / 100))
        self.target = math.ceil(len(self.seq) * 0.055) + 1
        self.feasible_for_A = interior + v_budget >= self.target
        self.bounds = bounds(self)

    def _best_allele(self, seq: str):
        q = {p: seq[i] for p, i in self.imgt.items() if i < len(seq)}
        best = (-1.0, None)
        for a, ref in ALLELES.items():
            pos = [p for p, aa in ref.items() if aa != "-"]
            sc = sum(q.get(p, "-") == ref[p] for p in pos) / len(pos)
            if sc > best[0]:
                best = (sc, a)
        return best

    def v_identity_of(self, child: str) -> tuple[float, set]:
        """Identite V d'un enfant et genes a egalite, sans HMMER (les substitutions ne
        changent pas l'alignement) : identique a germline_identity pour ce cas."""
        q = {p: child[i] for p, i in self.imgt.items() if i < len(child)}
        best, genes = -1.0, set()
        for a, ref in ALLELES.items():
            pos = [p for p, aa in ref.items() if aa != "-"]
            sc = sum(q.get(p, "-") == ref[p] for p in pos) / len(pos)
            if sc > best + 1e-9:
                best, genes = sc, {a.split("*")[0]}
            elif abs(sc - best) <= 1e-9:
                genes.add(a.split("*")[0])
        return 100 * best, genes


def bounds(p: Parent) -> dict:
    r, s = p.r, p.seq
    a = s.find(r["CDR1"])
    b = s.find(r["CDR2"], a + len(r["CDR1"]))
    c = s.find(r["CDR3"], b + len(r["CDR2"]))
    return {"CDR1": (a, a + len(r["CDR1"])), "CDR2": (b, b + len(r["CDR2"])),
            "CDR3": (c, c + len(r["CDR3"]))}


# ---------------------------------------------------------------------------
# les operateurs
# ---------------------------------------------------------------------------
def _diversify(cdr: str, n: int, rng: random.Random) -> str:
    out = list(cdr)
    for pos in rng.sample(range(len(out)), min(n, len(out))):
        out[pos] = _conservative_sub(out[pos], rng)
    return "".join(out)


def operator_A(p: Parent, rng: random.Random) -> str:
    """Notre operateur : propose_from_archive, pour un parent donne (memes etapes)."""
    gen = ArchiveEditGenerator()
    r = dict(p.r)
    donor_cdr3 = r["CDR3"]
    new_cdr3 = gen.generate_cdr3(donor_cdr3, p.l3, J_TAIL, rng, framework=r)
    r["CDR3"] = new_cdr3
    shortfall = p.target - sum(a != b for a, b in zip(donor_cdr3, new_cdr3))
    if shortfall > 0:
        v_budget = max(0, int((p.v_identity - 82.5) * V_GENE_LEN / 100))
        cdr12 = min(shortfall, v_budget)
        extra = shortfall - cdr12
        head, tail = 3, min(J_TAIL, p.l3)
        if extra > 0:
            mutable = [i for i in range(head, p.l3 - tail) if new_cdr3[i] == donor_cdr3[i]]
            if len(mutable) < extra:
                mutable = list(range(head, p.l3 - tail))
            out = list(new_cdr3)
            for pos in rng.sample(mutable, min(extra, len(mutable))):
                out[pos] = _conservative_sub(out[pos], rng)
            r["CDR3"] = "".join(out)
        if cdr12 > 0:
            n1 = min(cdr12 // 2 + cdr12 % 2, len(r["CDR1"]))
            n2 = min(cdr12 - n1, len(r["CDR2"]))
            if n1:
                r["CDR1"] = _diversify(r["CDR1"], n1, rng)
            if n2:
                r["CDR2"] = _diversify(r["CDR2"], n2, rng)
    return assemble(r)


def _v_moves(p: Parent) -> dict:
    """Mouvements possibles dans la region V, par classe, avec leur poids."""
    moves = {"cost": [], "gain": [], "free": []}
    for p_imgt, idx in p.imgt.items():
        g = p.ref.get(p_imgt, "-")
        if p_imgt > V_MAX_IMGT or g == "-" or p_imgt in PROTECTED_IMGT:
            continue
        aa = p.seq[idx]
        if aa in PROTECTED_AA:
            continue
        w = CDR12_WEIGHT if p_imgt in CDR12_IMGT else 1.0
        if aa == g:
            moves["cost"].append((idx, w))
        else:
            moves["gain"].append((idx, w, g))
            moves["free"].append((idx, w, None))
    return moves


def _weighted_sample(items, k, rng, used):
    items = [it for it in items if it[0] not in used]
    out = []
    for _ in range(min(k, len(items))):
        tot = sum(it[1] for it in items)
        x, acc = rng.random() * tot, 0.0
        for j, it in enumerate(items):
            acc += it[1]
            if acc >= x:
                out.append(items.pop(j))
                break
    return out


def operator_B(p: Parent, rng: random.Random, n_cdr3: int = N_CDR3_B,
               moves: dict | None = None, composition: dict | None = None) -> str:
    """Operateur du champ : n_cdr3 mutations de CDR3 + 10 de la region V, composition mesuree."""
    comp = composition or V_MOVES
    moves = moves or _v_moves(p)
    s = list(p.seq)
    used: set = set()
    for cls in ("gain", "cost", "free"):
        for it in _weighted_sample(moves[cls], comp[cls], rng, used):
            idx = it[0]
            used.add(idx)
            if cls == "gain":
                s[idx] = it[2]
            else:
                new = _conservative_sub(p.seq[idx], rng)
                s[idx] = new
    if n_cdr3:
        lo, hi = p.bounds["CDR3"][0], p.bounds["CDR3"][1]
        interior = list(range(lo + 3, hi - min(J_TAIL, p.l3)))
        for idx in rng.sample(interior, min(n_cdr3, len(interior))):
            s[idx] = _conservative_sub(p.seq[idx], rng)
    return "".join(s)


def operator_uniform(p: Parent, rng: random.Random) -> str:
    """Le temoin « C » : 10 mutations de V placees au hasard, sans tenir compte du germinal."""
    allm = [it for cls in ("cost", "gain") for it in _v_moves(p)[cls]]
    idxs = [it[0] for it in allm]
    s = list(p.seq)
    for idx in rng.sample(sorted(set(idxs)), 10):
        s[idx] = _conservative_sub(p.seq[idx], rng)
    return "".join(s)


# ---------------------------------------------------------------------------
# legalite
# ---------------------------------------------------------------------------
def fast_legal(p: Parent, child: str) -> bool:
    """Pre-filtre analytique de la porte V : identite >= 82 et gene de l'epoque a egalite."""
    ident, genes = p.v_identity_of(child)
    return ident >= 82.0 and p.v_gene in genes


def full_legal(p: Parent, child: str) -> bool:
    return not check_sequence(child, p.v_gene, p.l3)


def propose(p: Parent, arm: str, k: int, rng: random.Random, taken: set, max_tries: int = 60000):
    out, tries, fast_ok = [], 0, 0
    moves = _v_moves(p) if arm in ("B", "B0") else None
    while len(out) < k and tries < max_tries:
        tries += 1
        if arm == "A":
            child = operator_A(p, rng)
        elif arm == "B":
            child = operator_B(p, rng, N_CDR3_B, moves)
        else:
            child = operator_B(p, rng, 0, moves)
        if child == p.seq or child in taken or child in out:
            continue
        if not fast_legal(p, child):
            continue
        fast_ok += 1
        if not full_legal(p, child):
            continue
        out.append(child)
        taken.add(child)
    return out, tries, fast_ok


def uniform_yield(p: Parent, n: int, rng: random.Random) -> float:
    ok = sum(fast_legal(p, operator_uniform(p, rng)) for _ in range(n))
    return ok / n


# ---------------------------------------------------------------------------
# construction
# ---------------------------------------------------------------------------
def kmers(s, k=5):
    return {s[i:i + k] for i in range(len(s) - k + 1)}


def jac(a, b):
    A, B = kmers(a), kmers(b)
    return len(A & B) / len(A | B)


def pick_parents(log=print) -> list[tuple[str, dict, pd.Series]]:
    d = pd.read_parquet(DATA_DIR / "dataset" / f"{TARGET}_nanobodies.parquet")
    reg = pd.read_csv(DATA_DIR / "prebuilt" / f"{TARGET}_regions.csv").set_index("sequence")
    d = d[(d.v_identity >= 82) & (d.j_identity >= 86) & d.design_iiptm.between(*PARENT_IIPTM)
          & (d.v_identity < 84)].copy()
    d["L3"] = d["cdr3"].str.len()
    d["dist"] = (d.design_iiptm - PARENT_CENTER).abs()
    chosen, groups = [], []
    for group, lengths in (("G1", G1_LENGTHS), ("G2", G2_LENGTHS)):
        for L in lengths:
            cand = d[d.L3 == L].sort_values(["dist", "sequence"])
            for _, row in cand.iterrows():
                if row.sequence in reg.index and all(jac(row.sequence, c[2].sequence) < PARENT_DISTINCT
                                                     for c in chosen):
                    rg = reg.loc[row.sequence]
                    r = {k: rg[k] for k in ("FR1", "CDR1", "FR2", "CDR2", "FR3", "CDR3", "FR4")}
                    par = Parent(row, r)
                    if group == "G1" and not par.feasible_for_A:
                        continue
                    if group == "G2" and par.feasible_for_A:
                        continue
                    chosen.append((group, r, row, par))
                    log(f"  parent {group} CDR3 {L:2d} iiptm {row.design_iiptm:.3f} "
                        f"V {row.v_identity:.1f} {par.v_gene} "
                        f"{'faisable pour A' if par.feasible_for_A else 'NON faisable pour A'}")
                    break
            else:
                raise RuntimeError(f"aucun parent pour {group} CDR3 {L}")
    return [(g, r, row, par) for g, r, row, par in chosen]


def build(log=print) -> pd.DataFrame:
    parents = pick_parents(log=log)
    rng = random.Random(SEED)
    rows, taken = [], {p[3].seq for p in parents}
    archive = set(pd.read_parquet(DATA_DIR / "dataset" / f"{TARGET}_nanobodies.parquet",
                                  columns=["sequence"])["sequence"])
    taken |= archive
    log("\nrendement des propositions (legales / tentees) :")
    for i, (group, r, row, par) in enumerate(parents):
        rows.append(dict(sequence=par.seq, arm="parent", parent_id=i, group=group,
                         label=f"parent#{i}", parent_iiptm=par.iiptm, v_gene=par.v_gene,
                         cdr3_length=par.l3, hamming=0, n3=0, n12=0, nfr=0, tries=0,
                         v_identity=par.v_identity, j_identity=par.j_identity, layer1="ok"))
        arms = ["A", "B", "B0"] if group == "G1" else ["B", "B0"]
        for arm in arms:
            kids, tries, fast_ok = propose(par, arm, K, rng, taken)
            log(f"  parent {i} {group} CDR3 {par.l3:2d} bras {arm:2s} : {len(kids)}/{K} enfants "
                f"en {tries} propositions ({fast_ok} passent la porte V)")
            if len(kids) < K:
                raise RuntimeError(f"parent {i} bras {arm} : {len(kids)} enfants sur {K}")
            b = par.bounds
            for j, c in enumerate(kids):
                pos = [x for x in range(len(c)) if c[x] != par.seq[x]]
                n3 = sum(b["CDR3"][0] <= x < b["CDR3"][1] for x in pos)
                n12 = sum(b["CDR1"][0] <= x < b["CDR1"][1] or b["CDR2"][0] <= x < b["CDR2"][1] for x in pos)
                g = germline_identity(c)
                rows.append(dict(sequence=c, arm=arm, parent_id=i, group=group, label=f"{arm}#{i}.{j}",
                                 parent_iiptm=par.iiptm, v_gene=par.v_gene, cdr3_length=par.l3,
                                 hamming=len(pos), n3=n3, n12=n12, nfr=len(pos) - n3 - n12, tries=tries,
                                 v_identity=g["V"]["identity_pct"], j_identity=g["J"]["identity_pct"],
                                 layer1="ok"))
    batch = pd.DataFrame(rows)
    assert batch["sequence"].is_unique, "une sequence est repetee : BoltzGen la paierait deux fois"

    log("\ntemoin « C » (10 mutations de V au hasard) : part des propositions qui passent la porte V")
    rng2 = random.Random(SEED + 1)
    for i, (group, r, row, par) in enumerate(parents):
        log(f"  parent {i} (V {par.v_identity:.1f}) : {uniform_yield(par, 3000, rng2):.2%}")
    log(f"\n{len(batch)} sequences")
    for arm, g in batch.groupby("arm"):
        log(f"  {arm:7s} n={len(g):2d}  mutations (mediane) CDR3 {g.n3.median():.0f} / CDR1-2 {g.n12.median():.0f} / "
            f"FR {g.nfr.median():.0f} ; total {g.hamming.median():.0f}")
    return batch


# ---------------------------------------------------------------------------
# lecture
# ---------------------------------------------------------------------------
def _profile(d: pd.Series) -> dict:
    return {"n": len(d), "median": float(d.median()), "sigma": float(d.std()),
            "within": float((d.abs() <= WITHIN).mean()), "below10": float((d < -0.10).mean())}


def analyse(scores_path: str, batch_path: str, log=print) -> dict:
    sc = pd.read_csv(scores_path)
    b = pd.read_csv(batch_path)
    df = b.merge(sc[["sequence", "design_iiptm"]], on="sequence", how="left").rename(
        columns={"design_iiptm": "m"})
    res: dict = {"n_scored": int(df["m"].notna().sum()), "n": len(df)}
    log(f"{res['n_scored']} des {len(df)} sequences notees")
    par = df[df["arm"] == "parent"].set_index("parent_id")
    kids = df[df["arm"] != "parent"].copy()
    kids["delta"] = kids["m"] - kids["parent_id"].map(par["m"])

    # 0. instrument
    off = (par["m"] - par["parent_iiptm"]).dropna()
    if len(off) >= 4:
        res["reading0_offset"] = float(off.median())
        res["reading0_ok"] = bool(abs(off.median()) <= ABS_OFFSET)
        log(f"\n0. INSTRUMENT : parents re-mesures - archive, mediane {off.median():+.4f} sur {len(off)} "
            f"(seuil {ABS_OFFSET}) -> {'PASSE' if res['reading0_ok'] else 'ECHEC : seules les lectures internes tiennent'}")

    # 1. profil par bras
    log("\n1. PROFIL par bras (champ : mediane -0,004, sigma 0,037, 70 % a +-0,03, 1 % sous -0,10) :")
    res["profile"] = {}
    for arm in ("A", "B", "B0"):
        d = kids[kids["arm"] == arm]["delta"].dropna()
        if len(d) >= 3:
            res["profile"][arm] = _profile(d)
            p = res["profile"][arm]
            log(f"   {arm:3s} n={p['n']:2d}  mediane {p['median']:+.3f}  sigma {p['sigma']:.3f}  "
                f"a +-0,03 : {p['within']:.0%}  sous -0,10 : {p['below10']:.0%}")

    # 2. B preserve-t-il ?
    pb = res["profile"].get("B")
    if pb:
        yes = pb["median"] >= PRESERVE_MEDIAN and pb["sigma"] <= PRESERVE_SIGMA and pb["within"] >= PRESERVE_SHARE
        no = pb["median"] < NOT_PRESERVE
        res["reading2"] = "oui" if yes else "non" if no else "indecis"
        log(f"\n2. B PRESERVE-T-IL LE SCORE ? -> {res['reading2'].upper()} "
            f"(mediane {pb['median']:+.3f} >= {PRESERVE_MEDIAN}, sigma {pb['sigma']:.3f} <= {PRESERVE_SIGMA}, "
            f"part a +-0,03 {pb['within']:.0%} >= {PRESERVE_SHARE:.0%})")

    def contrast(x, y, groups):
        m = (kids[kids["group"].isin(groups)].groupby(["parent_id", "arm"])["delta"].median().unstack())
        m = m.dropna(subset=[x, y]) if x in m and y in m else pd.DataFrame()
        if m.empty:
            return None
        c = m[x] - m[y]
        return {"mean": float(c.mean()), "wins": int((c > 0).sum()), "n": len(c)}

    # 3. B contre A (G1)
    c3 = contrast("B", "A", ["G1"])
    if c3:
        res["reading3"] = c3
        if c3["mean"] >= BETTER_MEAN and c3["wins"] >= BETTER_WINS_G1:
            c3["state"] = "B meilleur"
        elif abs(c3["mean"]) < SAME:
            c3["state"] = "A ~ B"
        else:
            c3["state"] = "indecis"
        log(f"3. B CONTRE A (apparie, G1) : contraste moyen {c3['mean']:+.3f}, B gagne sur "
            f"{c3['wins']}/{c3['n']} parents -> {c3['state'].upper()}")

    # 4. B0 contre B (G1 + G2)
    c4 = contrast("B0", "B", ["G1", "G2"])
    if c4:
        res["reading4"] = c4
        c4["state"] = ("le CDR3 intact apporte" if c4["mean"] >= CDR3_MEAN and c4["wins"] >= CDR3_WINS
                       else "pas de difference" if abs(c4["mean"]) < CDR3_MEAN else "indecis")
        log(f"4. B0 (CDR3 intact) CONTRE B (apparie, {c4['n']} parents) : contraste moyen {c4['mean']:+.3f}, "
            f"B0 gagne sur {c4['wins']}/{c4['n']} -> {c4['state'].upper()}")

    # G2 : ce que A ne sait pas faire
    g2 = kids[(kids["group"] == "G2") & (kids["arm"].isin(["B", "B0"]))]["delta"].dropna()
    if len(g2) >= 3:
        res["g2"] = _profile(g2)
        log(f"\nG2 (parents que notre operateur ne sait pas editer), B et B0 : mediane {g2.median():+.3f}, "
            f"sigma {g2.std():.3f}, a +-0,03 : {(g2.abs() <= WITHIN).mean():.0%}")
    log("\n" + "=" * 60)
    for line in verdict(res):
        log(line)
    return res


def verdict(res: dict) -> list[str]:
    """Le verdict depend d'abord de la lecture 2 (B preserve-t-il ?), qui est la question.

    La lecture 3 (B contre A) ne peut dire « A ~ B » que si le bruit est faible : avec 5 parents
    et sigma 0,12, l'erreur-type du contraste moyen est ~0,05, donc « indecis » est la reponse
    normale a bruit eleve, et ne doit pas changer la conclusion sur B.
    """
    out = []
    r2, c3 = res.get("reading2"), res.get("reading3")
    s3 = c3["state"] if c3 else "absente"
    if r2 == "oui" and s3 == "B meilleur":
        out.append("L'OPERATEUR DU CHAMP, COPIE, PRESERVE LE SCORE SANS SELECTION et fait mieux que le notre : "
                   "notre generateur a un defaut de conception (il ne mute que le CDR3 et ne sait pas editer "
                   "83 % des parents). Adopter B.")
    elif r2 == "oui" and s3 == "A ~ B":
        out.append("B preserve mais A aussi : l'ecart mesure au §103 ne vient pas de l'operateur.")
    elif r2 == "oui":
        out.append(f"B PRESERVE LE SCORE sans selection ; son avantage sur A n'est pas etabli ({s3}, "
                   f"5 parents appaires). Le §103 n'est pas explique par la selection seule.")
    elif r2 == "non":
        out.append("B NE PRESERVE PAS LE SCORE sans selection : copier la forme des editions du champ ne suffit "
                   "pas. Leur avantage est de mesurer et de trier (ou tient a leurs parents). Le levier est la "
                   "profondeur de mesure (shadow mining), pas l'operateur.")
    elif r2:
        out.append(f"Lecture 2 indecise ; lecture 3 : {s3}. A relire parent par parent.")
    c4 = res.get("reading4")
    if c4:
        out.append(f"CDR3 intact : {c4['state']}.")
    if res.get("reading0_ok") is False:
        out.append("INSTRUMENT HORS TOLERANCE : les valeurs absolues ne se comparent pas au champ ; "
                   "les contrastes internes tiennent.")
    return out or ["Lecture impossible : donnees insuffisantes."]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="inputs/kaggle_edit_operators.csv")
    ap.add_argument("--analyse")
    ap.add_argument("--batch", default="inputs/kaggle_edit_operators.csv")
    args = ap.parse_args()
    if args.analyse:
        analyse(args.analyse, args.batch)
        return
    batch = build()
    path = REPO_ROOT / args.out
    batch.to_csv(path, index=False)
    print(f"\necrit {path} ({len(batch)} sequences)")


if __name__ == "__main__":
    main()
