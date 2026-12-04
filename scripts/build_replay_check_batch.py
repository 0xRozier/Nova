"""Le lot qui mesure ce que le replay predit : BoltzGen sur ses choix, et deux temoins.

POURQUOI. Les replays des §95-§97 tournent sans HMMER et rapportent la valeur
PREDITE par le surrogate pour le candidat qu'il a lui-meme classe premier. Le
§98 a montre, sur 3 330 sequences du champ, que cette valeur monte avec N sans
que la valeur reelle bouge. Il a aussi montre que le replay n'applique pas les
memes regles que le live : sans HMMER, `propose_from_archive` saute
`check_sequence` (« donneurs pre-verifies, la permutation du CDR3 preserve
l'identite germinale » — faux depuis que le generateur mute aussi CDR1/CDR2), et
`surrogate_rank_local` featurise sans germline, donc les colonnes 144 et 145 de
`featurize` — l'identite V et l'identite J, les deux grandeurs que les planchers
bornent — valent NaN. Resultat : 6 des 24 choix du replay echouent la couche 1
(V < 82), et ce sont exactement les 4 « wins » du §97 plus 2 autres.

TROIS BRAS, UNE PAR EPOQUE REJOUEE (24 epoques, 26663-26688). Le fichier fourni
ne couvre ni 26672 ni 26673 : 26673 a ete soumise en live (0,6432 mesure, rang
30/30), mais 26672 est l'epoque du meilleur resultat du §96 (place 7, 0,811
predit) et son absence est a expliquer — elle reste hors de ce lot :

  top1_given  (24)  les choix du replay, tels que `gpu_batch.csv` les livre.
                    C'est la mesure de l'affirmation du §97.
  random_pool (24)  un candidat tire au hasard dans un pool FIDELE AU LIVE :
                    memes generateurs, mais avec HMMER, donc `check_sequence`
                    complete (V >= 82, J >= 86, hallmarks, CDR3 non doublon).
  top1_pool   (24)  le meilleur du MEME pool selon un surrogate entraine sur
                    toute l'archive, avec identite V et J visibles.

Le couple (top1_pool, random_pool) est le test causal : meme epoque, meme niche
(V, L), meme pool, seule la selection change. top1_given ne peut pas le porter,
son pool est celui d'une machine sans les portes.

Surrogate : HistGradientBoosting 400 iterations sur les 46 118 sequences du
parquet (147 traits, constantes retirees). Rho prospectif sur les 3 330 sequences
du champ soumises depuis : +0,338 (§98).

72 sequences, ~2 h 45 sur 2x T4 au tarif mesure de 2,0-2,3 min/sequence.

LECTURES PRE-ENREGISTREES (ecrites avant le run, seuils compris).

  1. Le surrogate classe-t-il les choix du replay ? rho de Spearman entre
     `predicted_iiptm` et le iiptm mesure, sur top1_given. Une valeur predite tres
     basse (26685, a 0,493) ajoute en moyenne +0,12 au rho de Spearman a n = 24
     (jusqu'a +0,20, simule, sans aucune correlation par ailleurs) : plus d'un
     tiers du seuil de 0,30. Le verdict porte donc sur le rho SANS la sequence de
     plus basse valeur predite ; le rho avec est rapporte a cote.
       rho >= 0,50 : il classe ; rho < 0,30 : il ne classe pas ; entre les deux,
       indecis. Le rho prospectif du §98 sur le champ (+0,28) est le repere.
  2. La valeur predite est-elle une estimation du score ? Mediane de
     (predit - mesure) sur top1_given. > +0,03 : la valeur predite du replay
     est invalide comme estimation, et le « gap fermé » du §97 tombe.
  3. LE TEST CAUSAL. Par epoque, delta = mesure(top1_pool) - mesure(random_pool).
     On rapporte la moyenne, la mediane et le nombre d'epoques ou le surrogate
     gagne. Le surrogate apporte de la valeur si moyenne(delta) > +0,014 (l'ecart
     typique entre rivaux, §49) ET au moins 17 epoques sur 24 (p < 0,05 sous
     l'hypothese nulle). Il n'en apporte pas si moyenne(delta) < +0,014.
     PUISSANCE : avec 24 paires et un ecart-type de ~0,05, l'erreur-type de la
     moyenne est ~0,015 ; un delta sous ~0,03 n'est pas distinguable de zero. Ce
     lot ne decide donc que d'un effet GRAND, ce qui est ce qui compte ici :
     dans le pool large du generateur (ecart-type bien superieur a 0,05), c'est
     la ou le §98 attendait que le surrogate serve.
  4. La decision. Par epoque, `ecart = mesure(top1_pool) - field_med` (la mediane
     du champ de la meme epoque, §96). Mediane des ecarts :
       >= -0,01 : competitif ; entre -0,01 et -0,04 : marginal ;
       < -0,04 : non competitif.
     On rapporte aussi le nombre d'epoques ou mesure(top1_pool) > field_best (un
     « win »). Les epoques sans donnee de champ (26685-26688) sont exclues et
     comptees a part. Repere : le seul score live, 0,643 a l'epoque 26673, etait
     a -0,16 de la mediane du champ.
  5. Le prix de la porte. Sur top1_given, les 6 choix qui echouent la couche 1
     contre les 18 qui la passent. La porte coute du score si la mediane des 6
     depasse celle des 18 de plus de 0,014 ET que Mann-Whitney unilateral donne
     p < 0,10. Sinon : NON ETABLI — avec 6 contre 18, un ecart de medianes de
     signe quelconque est ce que le hasard produit (verifie a blanc : la premiere
     redaction de cette lecture, « les 6 mesurent plus haut », concluait a un
     cout sur des donnees sans aucun signal).

Usage :
    python -m scripts.build_replay_check_batch --out inputs/kaggle_replay_check.csv
    python -m scripts.build_replay_check_batch --analyse scores.csv --batch inputs/kaggle_replay_check.csv
"""
import argparse
import json
import multiprocessing as mp
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

from nova_lab import DATA_DIR, REPO_ROOT
from nova_lab.config import NANOBODY_TARGET
from nova_lab.nanobody_features import featurize
from nova_lab.nanobodies import check_sequence, germline_identity, regions

TARGET = NANOBODY_TARGET[0]
GIVEN = REPO_ROOT / "inputs" / "replay_top1.csv"
FALLBACK_STATUSES = {"cdr3_too_short", "no_framework_donor", "no_valid_candidate"}
CANDIDATES, DONORS, SEED = 3000, 40, 20261204

# Seuils pre-enregistres
RHO_RANKS, RHO_NOT = 0.50, 0.30
CALIBRATION_BAD = 0.03
RIVAL_GAP = 0.014
WINS_FOR_SURROGATE = 17
GATE_ALPHA = 0.10
COMPETITIVE, MARGINAL = -0.01, -0.04

ARMS = ("top1_given", "random_pool", "top1_pool")


# ---------------------------------------------------------------------------
# le champ, tel que FINDINGS 96 le consigne
# ---------------------------------------------------------------------------
def field_table(findings: Path = REPO_ROOT / "docs" / "FINDINGS.md") -> pd.DataFrame:
    """allowed_v, longueur de CDR3, field_best, field_med par epoque (26663-26684)."""
    text = findings.read_text()
    start = text.index("## 96.")
    end = text.index("## 97", start) if "## 97" in text[start:] else len(text)
    pat = re.compile(r"^\s*(\d{5})\s+(IGHV\S+)\s+(\d+)\s+\S+\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)\s+\d+\s*$",
                     re.M)
    rows = [{"epoch": int(e), "allowed_v": v, "cdr3_length": int(L),
             "field_best": float(fb), "field_med": float(fm)}
            for e, v, L, _p, fb, fm in pat.findall(text[start:end])]
    return pd.DataFrame(rows).drop_duplicates("epoch")


def niche_of(seq: str) -> tuple[str | None, int]:
    g, r = germline_identity(seq), regions(seq)
    return (g["V"]["genes"][0] if g else None), (len(r["CDR3"]) if r else 0)


# ---------------------------------------------------------------------------
# un pool fidele au live, et le surrogate qui le classe
# ---------------------------------------------------------------------------
_MODEL = None


def _init_worker(model_path: str):
    global _MODEL
    import joblib
    _MODEL = joblib.load(model_path)


def pool_for(args: tuple) -> dict:
    """Pool valide d'une epoque, avec HMMER, et les predictions du surrogate."""
    epoch, v, L = args
    from scripts.propose_nanobody import propose, propose_from_archive
    quiet = lambda *a, **k: None                                    # noqa: E731
    params = {"epoch": epoch, "allowed_v": v, "allowed_cdr3_length": L}
    res = propose_from_archive(params, TARGET, candidates=CANDIDATES, n_donors=DONORS,
                               shortlist=CANDIDATES, seed=SEED + epoch, archive_cutoff=None,
                               skip_surrogate=True, skip_archive=True, log=quiet)
    path = "archive_edit"
    if res["shortlist"].empty and res["status"] in FALLBACK_STATUSES:
        res = propose(params, TARGET, candidates=CANDIDATES, n_donors=DONORS,
                      shortlist=CANDIDATES, seed=SEED + epoch, archive_cutoff=None,
                      generator_name="chimeric", skip_surrogate=True, skip_archive=True, log=quiet)
        path = "chimeric_fallback"
    seqs = list(res["shortlist"]["sequence"]) if not res["shortlist"].empty else []
    feats, kept = [], []
    for s in seqs:
        x = featurize(s, regions(s), germline_identity(s))
        if x is not None:
            feats.append(x)
            kept.append(s)
    pred = (_MODEL["model"].predict(np.vstack(feats)[:, _MODEL["keep"]]) if feats else np.array([]))
    return {"epoch": epoch, "allowed_v": v, "cdr3_length": L, "path": path,
            "status": res["status"], "sequences": kept, "predicted": pred.tolist()}


def train_surrogate(path: Path) -> None:
    import joblib
    from sklearn.ensemble import HistGradientBoostingRegressor
    d = pd.read_parquet(DATA_DIR / "dataset" / f"{TARGET}_nanobodies.parquet")
    X = np.load(DATA_DIR / "dataset" / f"{TARGET}_nanobodies_X.npy")
    keep = X.std(0) > 0
    m = HistGradientBoostingRegressor(max_iter=400, random_state=0).fit(X[:, keep], d["design_iiptm"].values)
    joblib.dump({"model": m, "keep": keep}, path)


# ---------------------------------------------------------------------------
# construction
# ---------------------------------------------------------------------------
def build(workers: int = 3, log=lambda *a, **k: print(*a, flush=True)) -> pd.DataFrame:
    given = pd.read_csv(GIVEN)
    assert given["sequence"].is_unique, "doublon dans le fichier fourni"
    field = field_table()

    # La niche de chaque choix du replay, deduite de la sequence puis confrontee
    # au tableau du §96 : si elles divergent, le fichier fourni n'est pas celui du §97.
    niches = {r.epoch: niche_of(r.sequence) for r in given.itertuples()}
    for r in field.itertuples():
        if r.epoch in niches and niches[r.epoch] != (r.allowed_v, r.cdr3_length):
            raise RuntimeError(f"epoque {r.epoch} : niche deduite {niches[r.epoch]} "
                               f"!= tableau du §96 {(r.allowed_v, r.cdr3_length)}")
    log(f"{len(given)} choix du replay, niches coherentes avec le §96 "
        f"({int(given['epoch'].isin(field['epoch']).sum())} epoques verifiables)")

    model_path = REPO_ROOT / "data" / "dataset" / f"{TARGET}_replay_check_surrogate.joblib"
    train_surrogate(model_path)
    log(f"surrogate entraine sur toute l'archive -> {model_path.name}")

    jobs = [(int(e), v, L) for e, (v, L) in sorted(niches.items())]
    # Un pool par epoque, ecrit sur disque des qu'il est fini : un plantage ou un
    # blocage ne perd plus que l'epoque en cours. Supprimer data/replay_check/ pour
    # tout refaire (apres avoir change CANDIDATES, DONORS, SEED ou le surrogate).
    cache = DATA_DIR / "replay_check"
    cache.mkdir(parents=True, exist_ok=True)
    todo = [j for j in jobs if not (cache / f"pool_{j[0]}.json").exists()]
    log(f"{len(jobs) - len(todo)} pools deja en cache, {len(todo)} a generer ({workers} processus)")
    # `spawn` et non `fork` : le parent vient d'entrainer un HistGradientBoosting,
    # donc d'initialiser OpenMP, et des workers forkes apres cela se figent a leur
    # premier predict — constate : 3 workers a 0,4-1,7 % de CPU pendant 42 min.
    ctx = mp.get_context("spawn")
    with ctx.Pool(workers, initializer=_init_worker, initargs=(str(model_path),)) as pool:
        for done in pool.imap_unordered(pool_for, todo):
            (cache / f"pool_{done['epoch']}.json").write_text(json.dumps(done))
            log(f"  pool {done['epoch']} fait : {len(done['sequences'])} candidats valides "
                f"[{done['path']}]", flush=True)
    pools = [json.loads((cache / f"pool_{e}.json").read_text()) for e, _v, _L in jobs]
    rng = np.random.default_rng(SEED)
    taken = set(given["sequence"])
    rows = [dict(sequence=r.sequence, arm="top1_given", epoch=int(r.epoch),
                 predicted_iiptm=float(r.predicted_iiptm), pool_size=np.nan, path="replay")
            for r in given.itertuples()]
    for p in pools:
        if not p["sequences"]:
            log(f"  epoque {p['epoch']} : aucun candidat valide ({p['status']}) — creneau abandonne")
            continue
        seqs, pred = p["sequences"], np.array(p["predicted"])
        order = np.argsort(-pred)
        top = next((i for i in order if seqs[i] not in taken), None)
        taken.add(seqs[top])
        rnd = next((i for i in rng.permutation(len(seqs)) if seqs[i] not in taken), None)
        taken.add(seqs[rnd])
        for arm, i in (("top1_pool", top), ("random_pool", rnd)):
            rows.append(dict(sequence=seqs[i], arm=arm, epoch=p["epoch"],
                             predicted_iiptm=float(pred[i]), pool_size=len(seqs), path=p["path"]))
        log(f"  epoque {p['epoch']} {p['allowed_v']}/{p['cdr3_length']} [{p['path']}] pool {len(seqs)}: "
            f"top {pred[top]:.3f}, hasard {pred[rnd]:.3f}, mediane du pool {np.median(pred):.3f}")

    batch = pd.DataFrame(rows)
    batch = batch.merge(field.rename(columns={"allowed_v": "fv", "cdr3_length": "fL"}),
                        on="epoch", how="left").drop(columns=["fv", "fL"])
    extra = []
    for r in batch.itertuples():
        v, L = niches[r.epoch]
        g = germline_identity(r.sequence)
        problems = check_sequence(r.sequence, v, L)
        extra.append({"allowed_v": v, "cdr3_length": L,
                      "v_identity": g["V"]["identity_pct"] if g else np.nan,
                      "j_identity": g["J"]["identity_pct"] if g else np.nan,
                      "layer1": "; ".join(problems) if problems else "ok"})
    batch = pd.concat([batch, pd.DataFrame(extra)], axis=1)
    assert batch["sequence"].is_unique, "une sequence est repetee : BoltzGen la paierait deux fois"
    log(f"\n{len(batch)} sequences")
    for arm in ARMS:
        s = batch[batch["arm"] == arm]
        log(f"  {arm:12s} n={len(s):2d}  couche 1 ok {int((s['layer1'] == 'ok').sum()):2d}/{len(s)}")
    return batch


# ---------------------------------------------------------------------------
# lecture
# ---------------------------------------------------------------------------
def analyse(scores_path: str, batch_path: str, log=print) -> dict:
    scores, batch = pd.read_csv(scores_path), pd.read_csv(batch_path)
    df = batch.merge(scores[["sequence", "design_iiptm"]], on="sequence", how="left")
    df = df.rename(columns={"design_iiptm": "measured"})
    res: dict = {"n_scored": int(df["measured"].notna().sum()), "n": len(df)}
    log(f"{res['n_scored']} des {len(df)} sequences notees")
    got = df.dropna(subset=["measured"])

    # 1. le surrogate classe-t-il les choix du replay ?
    a = got[got["arm"] == "top1_given"]
    if len(a) >= 6:
        rho_all = float(spearmanr(a["predicted_iiptm"], a["measured"]).statistic)
        b = a.drop(a["predicted_iiptm"].idxmin())
        rho = float(spearmanr(b["predicted_iiptm"], b["measured"]).statistic)
        res.update(reading1_rho=rho, reading1_rho_all=rho_all, reading1_n=len(b))
        res["reading1_state"] = ("classe" if rho >= RHO_RANKS else "ne classe pas"
                                 if rho < RHO_NOT else "indecis")
        log(f"\n1. RHO(predit, mesure) sur top1_given : {rho:+.3f} sans la valeur predite la plus "
            f"basse (n={len(b)}), {rho_all:+.3f} avec -> {res['reading1_state']}")
        # 2. calibration
        gap = float((a["predicted_iiptm"] - a["measured"]).median())
        res.update(reading2_gap=gap, reading2_invalid=gap > CALIBRATION_BAD)
        log(f"2. CALIBRATION : mediane(predit - mesure) = {gap:+.4f} (seuil +{CALIBRATION_BAD}) -> "
            f"{'valeur predite INVALIDE comme estimation' if gap > CALIBRATION_BAD else 'acceptable'}")

    # 3. le test causal
    piv = got.pivot_table(index="epoch", columns="arm", values="measured")
    if {"top1_pool", "random_pool"} <= set(piv.columns):
        d = (piv["top1_pool"] - piv["random_pool"]).dropna()
        wins = int((d > 0).sum())
        res.update(reading3_mean=float(d.mean()), reading3_median=float(d.median()),
                   reading3_wins=wins, reading3_n=len(d))
        res["reading3_useful"] = bool(d.mean() > RIVAL_GAP and wins >= WINS_FOR_SURROGATE)
        log(f"3. TEMOIN CAUSAL top1_pool - random_pool sur {len(d)} epoques : moyenne {d.mean():+.4f}, "
            f"mediane {d.median():+.4f}, le surrogate gagne {wins}/{len(d)} "
            f"(seuil +{RIVAL_GAP} et {WINS_FOR_SURROGATE}) -> "
            f"{'LE SURROGATE APPORTE' if res['reading3_useful'] else 'pas de valeur etablie'}")

        # 4. la decision
        fld = got[got["arm"] == "top1_pool"].dropna(subset=["field_med"])
        if len(fld):
            gap = fld["measured"] - fld["field_med"]
            res.update(reading4_median_gap=float(gap.median()), reading4_n=len(fld),
                       reading4_wins=int((fld["measured"] > fld["field_best"]).sum()),
                       reading4_above_med=int((gap >= 0).sum()))
            m = res["reading4_median_gap"]
            res["reading4_state"] = ("competitif" if m >= COMPETITIVE else
                                     "marginal" if m >= MARGINAL else "non competitif")
            log(f"4. DECISION : mediane(mesure - mediane du champ) = {m:+.4f} sur {len(fld)} epoques "
                f"-> {res['reading4_state']} ; wins {res['reading4_wins']}, "
                f"au-dessus de la mediane {res['reading4_above_med']}/{len(fld)}")

    # 5. le prix de la porte
    if len(a):
        ok = a[a["layer1"] == "ok"]["measured"]
        bad = a[a["layer1"] != "ok"]["measured"]
        if len(ok) and len(bad):
            diff = float(bad.median() - ok.median())
            pval = float(mannwhitneyu(bad, ok, alternative="greater").pvalue) if len(ok) > 1 and len(bad) > 1 else 1.0
            costs = diff > RIVAL_GAP and pval < GATE_ALPHA
            res.update(reading5_legal=float(ok.median()), reading5_illegal=float(bad.median()),
                       reading5_n=(len(ok), len(bad)), reading5_diff=diff, reading5_p=pval,
                       reading5_costs=costs)
            log(f"5. PRIX DE LA PORTE : mediane mesuree {ok.median():.4f} pour les {len(ok)} qui passent "
                f"la couche 1, {bad.median():.4f} pour les {len(bad)} qui l'echouent "
                f"(ecart {diff:+.4f}, Mann-Whitney p = {pval:.3f}) -> "
                f"{'LA PORTE COUTE DU SCORE' if costs else 'cout non etabli'}")
    log("\n" + "=" * 60)
    for line in verdict(res):
        log(line)
    return res


def verdict(res: dict) -> list[str]:
    out = []
    if res.get("reading2_invalid"):
        out.append(f"LA VALEUR PREDITE DU REPLAY EST INVALIDE (ecart {res['reading2_gap']:+.3f}) : "
                   f"le « gap ferme » du §97 tombe.")
    if res.get("reading3_useful") is True:
        out.append("LE SURROGATE APPORTE dans le pool du generateur : le best-of-N garde de la valeur "
                   "la ou le §98 n'en trouvait pas sur le champ.")
    elif res.get("reading3_useful") is False:
        out.append("LE SURROGATE N'EST PAS ETABLI : meme dans le pool du generateur, son top-1 ne "
                   "bat pas le hasard de maniere decelable (24 paires : un effet sous ~0,03 est invisible).")
    state = res.get("reading4_state")
    if state:
        out.append(f"POSITION AU CHAMP : {state} (mediane {res['reading4_median_gap']:+.4f}, "
                   f"{res['reading4_wins']} win(s) sur {res['reading4_n']} epoques).")
    return out or ["Lecture impossible : donnees insuffisantes."]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="inputs/kaggle_replay_check.csv")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--analyse")
    ap.add_argument("--batch", default="inputs/kaggle_replay_check.csv")
    args = ap.parse_args()
    if args.analyse:
        analyse(args.analyse, args.batch)
        return
    batch = build(workers=args.workers)
    path = REPO_ROOT / args.out
    batch.to_csv(path, index=False)
    print(f"\necrit {path} ({len(batch)} sequences)")


if __name__ == "__main__":
    main()
