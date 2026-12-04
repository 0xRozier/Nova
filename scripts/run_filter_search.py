"""Execute le moteur de recherche du validateur sur des soumissions reelles.

Question (FINDINGS 100) : parmi les soumissions deposees, aucune falaise de
notation a CDR3 >= 0,85, alors que `is_duplicate` amont rejette a ce seuil. Deux
mecanismes (prefiltre k-mer, retard d'indexation) ont ete testes et ecartes. Ce
script cesse d'inferer : il charge le code du validateur LUI-MEME
(`utils/nanobodies.py` du depot amont, qui appelle `metanano.search` du sous-module
NOVA-nanobody-filter), construit l'index comme `index_top_sequences` le fait, et
demande au moteur ce qu'il pense de chaque soumission deposee.

Rien n'est reecrit : `index_top_sequences` est reproduit ligne a ligne a une
difference pres, la source des sequences (un CSV local au lieu du jeu HF), et
`is_duplicate`, `_extract_cdrs_for_records`, `generate_kmers`, `SearchEngine` sont
ceux de l'amont.

L'INDEX est l'archive du 27 novembre : elle precede toute la fenetre etudiee. Il
lui manque les soumissions des epoques anterieures de la fenetre que le validateur
avait, a son tour, dans le sien. Cela biaise dans UN sens : le moteur local trouve
MOINS de doublons que le vrai. S'il en trouve beaucoup parmi des soumissions
notees, la conclusion est donc a fortiori vraie.

Usage:
    python -m scripts.run_filter_search \\
        --upstream ../nova-upstream --filter-src <clone de NOVA-nanobody-filter> \\
        --index-csv data/archive/P05231_nanobodies.csv --fresh <archive HF du jour>
"""
import argparse
import glob
import importlib.util
import json
import sys
import time
import types
from pathlib import Path

import pandas as pd

from nova_lab import DATA_DIR


def load_validator_module(upstream: Path, filter_src: Path):
    """Charge `utils/nanobodies.py` amont sans executer `utils/__init__.py`.

    Ce `__init__` importe les modules de molecules (`datasets`, `rdkit`, ...) dont
    le moteur de recherche n'a pas besoin. On pose un paquet `utils` vide, les deux
    modules dont seul le nom est importe en doublures, et on laisse le reste
    (`constants`, `nanobodies`) etre le vrai code.
    """
    sys.path.insert(0, str(filter_src))                      # metanano
    pkg = types.ModuleType("utils")
    pkg.__path__ = [str(upstream / "utils")]
    sys.modules["utils"] = pkg
    for name, attrs in (("utils.minmax_weighted_rank", {"rank_binders": None}),
                        ("utils.challenge", {"get_historical_submissions": None})):
        m = types.ModuleType(name)
        for k, v in attrs.items():
            setattr(m, k, v)
        sys.modules[name] = m
    spec = importlib.util.spec_from_file_location("utils.nanobodies", upstream / "utils" / "nanobodies.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["utils.nanobodies"] = mod
    spec.loader.exec_module(mod)
    # `_extract_cdrs_for_records` parallelise par processus ; les enfants devraient
    # reimporter `utils.nanobodies`, que le paquet factice ci-dessus n'expose que dans
    # le parent (BrokenProcessPool constate). La branche serie du meme code fait le meme travail.
    mod._MAX_CDR_WORKERS = 1
    return mod


def build_engine(un, index_csv: Path, limit: int | None = None, log=print):
    """`index_top_sequences(target, n=None)`, avec un CSV local pour source."""
    from metanano.config import SearchConfig
    from metanano.search import IndexManager, SearchEngine
    from metanano.utils.alignment import AlignmentEngine
    cfg = SearchConfig()
    im = IndexManager(cfg)
    engine = SearchEngine(cfg, im, AlignmentEngine(cfg.fine_alignment))
    hist = pd.read_csv(index_csv, usecols=["sequence", "sequence_hash"])
    if limit:
        hist = hist.head(limit)
    records = list(hist[["sequence", "sequence_hash"]].itertuples(index=False, name=None))
    t = time.time()
    cdrs = un._extract_cdrs_for_records(records)
    log(f"CDR extraits pour {len(records)} sequences en {time.time() - t:.0f}s "
        f"(sans CDR : {sum(v is None for v in cdrs.values())})")
    for seq, sid in records:
        im.add_sequence(sid, seq, cdrs.get(sid), un.generate_kmers(seq, k=cfg.k))
    return engine, cfg


def submitted(fresh: str, to_epoch: int) -> pd.DataFrame:
    scored = set(pd.read_csv(fresh, usecols=["sequence"])["sequence"])
    rows = []
    for path in glob.glob(str(DATA_DIR / "submissions" / "*.jsonl")):
        for line in open(path):
            r = json.loads(line)
            if r["epoch"] > to_epoch or r.get("status") != "ok":
                continue
            for s in r.get("sequences") or []:
                rows.append({"epoch": r["epoch"], "sequence": s.strip().upper(), "scored": s in scored})
    return pd.DataFrame(rows).drop_duplicates(["epoch", "sequence"]).reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--upstream", required=True, type=Path)
    ap.add_argument("--filter-src", required=True, type=Path)
    ap.add_argument("--index-csv", required=True, type=Path)
    ap.add_argument("--fresh", required=True)
    ap.add_argument("--to-epoch", type=int, default=26708)
    ap.add_argument("--limit-index", type=int, help="essai rapide : n premieres sequences de l'index")
    ap.add_argument("--out", default=str(DATA_DIR / "measurements" / "filter_search.csv"))
    args = ap.parse_args()

    un = load_validator_module(args.upstream.resolve(), args.filter_src.resolve())
    engine, cfg = build_engine(un, args.index_csv, args.limit_index)
    d = submitted(args.fresh, args.to_epoch)
    print(f"{len(d)} sequences soumises (epoques <= {args.to_epoch}), {d['scored'].mean():.1%} notees", flush=True)

    out = []
    t0 = time.time()
    for i, r in enumerate(d.itertuples()):
        res = engine.search(r.sequence, include_alignment=True, exclude_ids=None,
                            coarse_min_shared=None, coarse_jaccard=None)
        flags = [un.is_duplicate(m) for m in res.matches]
        hit = [(f[1], m) for f, m in zip(flags, res.matches) if f[0]]
        best = max(res.matches, key=lambda m: m.identity, default=None)
        out.append({"epoch": r.epoch, "sequence": r.sequence, "scored": r.scored,
                    "n_matches": len(res.matches), "duplicate": bool(hit),
                    "reason": hit[0][0] if hit else "",
                    "best_identity": best.identity if best else 0.0,
                    "best_cdr3": (best.cdr_similarity or {}).get("CDR3", float("nan")) if best else float("nan")})
        if i % 100 == 0:
            print(f"  {i}/{len(d)}  ({time.time() - t0:.0f}s)", flush=True)
    t = pd.DataFrame(out)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(args.out, index=False)

    print("\n=== ce que le moteur du validateur dit des soumissions deposees ===")
    ct = pd.crosstab(t["duplicate"], t["scored"], margins=True)
    print(ct.to_string())
    for flag in (True, False):
        s = t[t["duplicate"] == flag]
        if len(s):
            print(f"  moteur dit duplicate={flag!s:5s} : n={len(s):4d}, notees {s['scored'].mean():.0%}")
    dup = t[t["duplicate"]]
    if len(dup):
        print("\nmotifs (parmi les detectees) :")
        print(dup["reason"].str.replace(r"[\d.]+%", "X%", regex=True).value_counts().head(6).to_string())

if __name__ == "__main__":
    main()
