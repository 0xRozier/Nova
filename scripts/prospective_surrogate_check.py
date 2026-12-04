"""Le surrogate iiptm, evalue en PROSPECTIF sur ce que le champ a soumis depuis.

Les replays (scripts.replay_epochs, FINDINGS 95-97) rapportent la valeur PREDITE
par le surrogate pour le meilleur de ~3000 candidats. Ce script mesure l'ecart
entre cette valeur predite et la valeur REELLE, sur des sequences dont le score
vient des validateurs et qui n'ont pas servi a l'entrainement :

  - entrainement : le parquet de data/dataset (l'archive au moment de sa
    construction), un sous-echantillon de 10 000 comme au §95 ;
  - test : les sequences de l'archive publique fraiche absentes de ce parquet,
    c'est-a-dire ce que le champ a soumis depuis ;
  - pour chaque N, on tire N sequences du test, on garde celle que le surrogate
    prefere, et on compare sa valeur predite a sa valeur reelle.

Limite a garder en tete : le test est la distribution du CHAMP (ecart-type
~0,05, tout au-dessus de 0,70), pas celle des candidats du generateur, qui est
plus large. Dans une distribution large le surrogate sait ecarter les mauvais
(§ de novembre : rho 0,569 sur nos candidats, ancienne cible) ; ce script mesure
l'autre regime, celui qui decide qui gagne : distinguer le bon du tres bon.

Usage:
    python -m scripts.prospective_surrogate_check [--seeds 8] [--fresh PATH]
"""
import argparse
import urllib.request

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.ensemble import HistGradientBoostingRegressor

from nova_lab import DATA_DIR
from nova_lab.config import NANOBODY_TARGET
from nova_lab.nanobodies import germline_identity, regions
from nova_lab.nanobody_features import featurize

URL = "https://huggingface.co/datasets/Metanova/Submission-Archive/resolve/main/{target}_nanobodies.csv"
SIZES = (5, 10, 30, 100, 300, 1000)


def fetch_fresh(target: str, path) -> pd.DataFrame:
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        urllib.request.urlretrieve(URL.format(target=target), path)
    return pd.read_csv(path)


def featurise_new(fresh: pd.DataFrame, known: set) -> tuple[pd.DataFrame, np.ndarray]:
    new = fresh[~fresh["sequence"].isin(known)].reset_index(drop=True)
    meta, feats = [], []
    for r in new.itertuples():
        reg = regions(r.sequence)
        g = germline_identity(r.sequence)
        x = featurize(r.sequence, reg, g) if reg else None
        if x is None:
            continue
        meta.append({"sequence": r.sequence, "design_iiptm": r.design_iiptm})
        feats.append(x)
    return pd.DataFrame(meta), np.vstack(feats)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", default=NANOBODY_TARGET[0])
    ap.add_argument("--seeds", type=int, default=8)
    ap.add_argument("--fresh", help="CSV de l'archive fraiche (telecharge sinon)")
    args = ap.parse_args()

    train = pd.read_parquet(DATA_DIR / "dataset" / f"{args.target}_nanobodies.parquet")
    X = np.load(DATA_DIR / "dataset" / f"{args.target}_nanobodies_X.npy")
    from pathlib import Path
    fresh_path = Path(args.fresh) if args.fresh else DATA_DIR / "archive" / f"{args.target}_fresh.csv"
    fresh = fetch_fresh(args.target, fresh_path)
    new, nX = featurise_new(fresh, set(train["sequence"]))
    y, ny = train["design_iiptm"].values, new["design_iiptm"].values
    keep = X.std(0) > 0
    print(f"entrainement {len(train)} | test prospectif {len(new)} (le champ depuis)")
    print(f"  iiptm train : med {np.median(y):.3f} sd {y.std():.3f} | "
          f"test : med {np.median(ny):.3f} sd {ny.std():.3f}")

    preds, rhos = [], []
    for s in range(args.seeds):
        idx = np.random.default_rng(100 + s).choice(len(train), 10000, replace=False)
        m = HistGradientBoostingRegressor(max_iter=400, random_state=s).fit(X[idx][:, keep], y[idx])
        p = m.predict(nX[:, keep])
        preds.append(p)
        rhos.append(spearmanr(p, ny).statistic)
    print(f"\n{args.seeds} surrogates : rho prospectif {np.mean(rhos):+.3f} "
          f"(min {min(rhos):+.3f}, max {max(rhos):+.3f})")

    base, sd = ny.mean(), ny.std()
    rng = np.random.default_rng(7)
    print(f"reference : tirage au hasard = {base:.4f} (sd {sd:.4f})\n")
    print(f"{'N':>5s} | {'predit':>7s} {'reel':>8s} | {'gain reel':>10s} {'en sd':>6s} | {'predit-reel':>11s}")
    out = {}
    for N in SIZES:
        P, R = [], []
        for p in preds:
            for _ in range(300):
                s = rng.choice(len(ny), N, replace=False)
                k = s[np.argmax(p[s])]
                P.append(p[k])
                R.append(ny[k])
        out[N] = (np.mean(P), np.mean(R))
        print(f"{N:5d} | {out[N][0]:7.4f} {out[N][1]:8.4f} | {out[N][1] - base:+10.4f} "
              f"{(out[N][1] - base) / sd:+6.2f} | {out[N][0] - out[N][1]:+11.4f}")
    print(f"\nvaleur PREDITE, best-of-10 -> best-of-1000 : {out[1000][0] - out[10][0]:+.4f}")
    print(f"valeur REELLE,  best-of-10 -> best-of-1000 : {out[1000][1] - out[10][1]:+.4f}")


if __name__ == "__main__":
    main()
