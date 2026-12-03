"""Replay past epochs offline with hill-climbing simulation.

Iterates over resolved epochs, runs the archive-edit generator with
archive_cutoff (honest replay), tracks lineage in an isolated directory,
and compares each result to the field's actual submissions.

Modes:
  cpu  — propose -> surrogate_rank -> pick best -> compare (fast, ~30s/epoch)
  gpu  — propose -> surrogate_rank -> PSH -> archive_screen -> BoltzGen -> compare

Usage:
    python -m scripts.replay_epochs --epochs 26663-26688 --run baseline
    python -m scripts.replay_epochs --epochs 26663-26688 --run baseline --report
    python -m scripts.replay_epochs --epochs 26663-26688 --run gpu_v1 --mode gpu --nova-dir /root/nova-upstream
"""
import argparse
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from nova_lab import DATA_DIR
from nova_lab.config import NANOBODY_TARGET


# ---------------------------------------------------------------------------
# Helpers reused from other scripts
# ---------------------------------------------------------------------------

def parse_epochs(spec: str) -> list[int]:
    """Parse '26663-26688' or '26663,26670,26675' into a sorted list."""
    out = []
    for part in spec.split(","):
        part = part.strip()
        if "-" in part:
            lo, hi = part.split("-")
            out += list(range(int(lo), int(hi) + 1))
        elif part:
            out.append(int(part))
    return sorted(set(out))


def log(msg: str) -> None:
    print(f"[{datetime.now(timezone.utc):%H:%M:%S}] {msg}", flush=True)


# ---------------------------------------------------------------------------
# Field comparison
# ---------------------------------------------------------------------------

_REGION_CACHE: dict[str, dict] | None = None
_PREFIX_INDEX: dict[str, dict] | None = None


def _load_region_cache(target: str) -> tuple[dict[str, dict], dict[str, dict]]:
    """Load the regions cache once and build a FR1-only index for donor lookup.

    Archive-edit candidates share FR1 with their donor, but CDR1 and later
    regions may be mutated by V-identity budget mutations.  So we index on FR1
    alone (typically 25 residues) instead of FR1+CDR1+FR2.
    """
    global _REGION_CACHE, _PREFIX_INDEX
    if _REGION_CACHE is not None:
        return _REGION_CACHE, _PREFIX_INDEX

    import csv
    cache_path = DATA_DIR / "archive" / f"{target}_regions.csv"
    _REGION_CACHE = {}
    _PREFIX_INDEX = {}  # FR1 -> list of region dicts (multiple donors share FR1)
    if cache_path.exists():
        with open(cache_path) as fh:
            for row in csv.DictReader(fh):
                r = {k: row[k] for k in ("CDR1", "CDR2", "CDR3",
                                          "FR1", "FR2", "FR3", "FR4")
                     if row.get(k)}
                _REGION_CACHE[row["sequence"]] = r
                fr1 = r.get("FR1", "")
                if fr1 and fr1 not in _PREFIX_INDEX:
                    _PREFIX_INDEX[fr1] = r
        log(f"regions cache: {len(_REGION_CACHE)} sequences, "
            f"{len(_PREFIX_INDEX)} unique FR1 prefixes")
    return _REGION_CACHE, _PREFIX_INDEX


def _infer_regions(seq: str, cache: dict, prefix_index: dict) -> dict | None:
    """Get regions for a sequence: cache hit, or reconstruct from FR1 match.

    Generated candidates keep FR1 from their donor but may have mutated CDR1
    and later regions.  We find the donor by FR1, then use its region lengths
    to slice the candidate's sequence into regions.
    """
    region = cache.get(seq)
    if region is not None:
        return region
    for fr1, donor_r in prefix_index.items():
        if not seq.startswith(fr1):
            continue
        # Use donor region lengths to slice the candidate
        cdr1_len = len(donor_r.get("CDR1", ""))
        fr2_len = len(donor_r.get("FR2", ""))
        cdr2_len = len(donor_r.get("CDR2", ""))
        fr3_len = len(donor_r.get("FR3", ""))
        fr4 = donor_r.get("FR4", "")
        p = len(fr1)
        total = p + cdr1_len + fr2_len + cdr2_len + fr3_len
        if total > len(seq):
            continue
        return {
            "FR1": fr1,
            "CDR1": seq[p:p + cdr1_len],
            "FR2": seq[p + cdr1_len:p + cdr1_len + fr2_len],
            "CDR2": seq[p + cdr1_len + fr2_len:p + cdr1_len + fr2_len + cdr2_len],
            "FR3": seq[p + cdr1_len + fr2_len + cdr2_len:total],
            "CDR3": seq[total:len(seq) - len(fr4)] if fr4 else seq[total:],
            "FR4": fr4,
        }
    return None


def surrogate_rank_local(sequences: list[str], target: str) -> dict[str, float] | None:
    """Rank candidates by predicted design_iiptm, using the regions cache.

    Like scripts.mine.surrogate_rank but substitutes the regions cache for
    HMMER, so it works on machines without abnumber/ANARCI installed.
    """
    import joblib
    from nova_lab.nanobody_features import featurize

    model_path = DATA_DIR / "dataset" / f"{target}_iiptm_surrogate.joblib"
    if not model_path.exists():
        log(f"no surrogate at {model_path}")
        return None
    bundle = joblib.load(model_path)
    feature_mask = bundle.get("feature_mask")

    cache, prefix_index = _load_region_cache(target)

    usable, rows = [], []
    for seq in sequences:
        region = _infer_regions(seq, cache, prefix_index)
        if region is None:
            continue
        vector = featurize(seq, region)
        if vector is None:
            continue
        if feature_mask is not None:
            vector = vector[feature_mask]
        usable.append(seq)
        rows.append(vector)
    if not rows:
        log("no candidate could be featurized")
        return None
    predicted = bundle["model"].predict(np.vstack(rows))
    order = np.argsort(-predicted)
    log(f"surrogate ranked {len(usable)} of {len(sequences)} candidates: "
        f"best {predicted[order[0]]:.3f}, "
        f"median {float(np.median(predicted)):.3f}")
    return {usable[i]: float(predicted[i]) for i in order}


def field_for_epoch(epoch: int, target: str) -> pd.DataFrame:
    """Load that epoch's scored submissions from the results CSV."""
    path = DATA_DIR / "submissions" / f"{target}_nanobody_results.csv"
    if not path.exists():
        return pd.DataFrame()
    df = pd.read_csv(path)
    return df[df["epoch"] == epoch].copy()


def compare_to_field(design_iiptm: float, epoch: int, target: str) -> dict:
    """Where does design_iiptm land among the epoch's real submissions?"""
    field = field_for_epoch(epoch, target)
    info: dict = {
        "field_best_iiptm": np.nan,
        "field_median_iiptm": np.nan,
        "place": np.nan,
        "would_have_won": False,
    }
    if field.empty or "design_iiptm" not in field.columns:
        return info
    scored = field["design_iiptm"].dropna()
    if scored.empty:
        return info
    info["field_best_iiptm"] = float(scored.max())
    info["field_median_iiptm"] = float(scored.median())
    # Place: how many scored higher + 1
    info["place"] = int((scored > design_iiptm).sum()) + 1
    info["would_have_won"] = bool(design_iiptm >= scored.max())
    return info


# ---------------------------------------------------------------------------
# Lineage helpers (isolated per run)
# ---------------------------------------------------------------------------

def lineage_best_for(v_gene: str, cdr3_length: int, path: Path) -> dict | None:
    """Read the replay-local lineage."""
    from nova_lab.lineage import best_for
    return best_for(v_gene, cdr3_length, path)


def lineage_update(v_gene: str, cdr3_length: int, epoch: int,
                   sequence: str, cdr3: str, design_iiptm: float,
                   path: Path) -> bool:
    """Write to the replay-local lineage."""
    from nova_lab.lineage import update
    return update(v_gene, cdr3_length, epoch, sequence, cdr3,
                  design_iiptm, path)


# ---------------------------------------------------------------------------
# Main replay loop
# ---------------------------------------------------------------------------

def resolve_epoch_cached(epoch: int) -> dict:
    """Resolve epoch params from the pre-computed cache, falling back to chain."""
    cache_path = DATA_DIR / "replay" / "epoch_params.json"
    if cache_path.exists():
        import json as _json
        with open(cache_path) as f:
            cache = _json.load(f)
        key = str(epoch)
        if key in cache:
            return {"epoch": epoch, **cache[key]}
    # Fallback: resolve from chain (needs bittensor + rdkit)
    from scripts.check_nanobody import resolve_epoch
    return resolve_epoch(epoch)


def replay_epoch(epoch: int, target: str, args, run_dir: Path) -> dict:
    """Replay one epoch. Returns a journal entry dict."""
    from scripts.propose_nanobody import propose_from_archive

    t0 = time.monotonic()
    params = resolve_epoch_cached(epoch)
    allowed_v = params["allowed_v"]
    cdr3_len = params["allowed_cdr3_length"]

    entry: dict = {
        "epoch": epoch,
        "allowed_v": allowed_v,
        "allowed_cdr3_length": cdr3_len,
        "mode": args.mode,
        "timestamp": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }

    lineage_path = run_dir / "lineage.jsonl"
    parent = lineage_best_for(allowed_v, cdr3_len, lineage_path)
    entry["lineage_parent_epoch"] = parent["epoch"] if parent else None
    entry["lineage_parent_iiptm"] = parent["design_iiptm"] if parent else None

    cutoff = None if args.no_cutoff else epoch

    # -- Generate candidates --------------------------------------------------
    result = propose_from_archive(
        params, target,
        candidates=args.candidates,
        n_donors=args.donors,
        shortlist=args.candidates,
        seed=args.seed + epoch,
        archive_cutoff=cutoff,
        skip_surrogate=True,
        skip_archive=True,
        lineage_parent=parent,
        log=log,
    )
    shortlist = result["shortlist"]
    entry["status"] = result["status"]
    entry["generated"] = result["generated"]
    entry["valid"] = result["valid"]
    entry["lineage_parent_used"] = result.get("lineage_parent_used", False)

    # -- Chimeric fallback for inaccessible epochs ------------------------------
    FALLBACK_STATUSES = {"cdr3_too_short", "no_framework_donor", "no_valid_candidate"}
    if shortlist.empty and result["status"] in FALLBACK_STATUSES:
        import scripts.propose_nanobody as _spn
        log(f"epoch {epoch}: archive-edit failed ({result['status']}), "
            f"trying chimeric fallback")
        # Monkey-patch regions() and check_sequence() to use the cache
        # (no HMMER/ANARCI needed for offline replay)
        cache, prefix_index = _load_region_cache(target)
        _original_regions = _spn.regions
        _original_check = _spn.check_sequence
        def _cached_regions(seq):
            r = _infer_regions(seq, cache, prefix_index)
            if r is not None:
                return r
            return _original_regions(seq)
        def _lightweight_check(seq, allowed_v=None, allowed_cdr3_length=None,
                               archive=None, archive_exclude=None, warnings=None):
            """Lightweight check_sequence that skips HMMER-dependent checks."""
            problems = []
            if not _spn.MIN_SEQUENCE_LENGTH <= len(seq) <= _spn.MAX_SEQUENCE_LENGTH:
                problems.append(f"length {len(seq)} outside bounds")
            if set(seq) - set(_spn.AAS):
                problems.append("invalid amino acids")
                return problems
            return problems
        _spn.regions = _cached_regions
        _spn.check_sequence = _lightweight_check
        try:
            result = _spn.propose(
                params, target,
                candidates=args.candidates,
                n_donors=args.donors,
                shortlist=args.candidates,
                seed=args.seed + epoch,
                archive_cutoff=cutoff,
                generator_name="chimeric",
                skip_surrogate=True,
                skip_archive=True,
                log=log,
            )
        finally:
            _spn.regions = _original_regions
            _spn.check_sequence = _original_check
        shortlist = result["shortlist"]
        entry["status"] = f"chimeric_fallback:{result['status']}"
        entry["generated"] = result["generated"]
        entry["valid"] = result["valid"]
        entry["lineage_parent_used"] = result.get("lineage_parent_used", False)

    if shortlist.empty:
        log(f"epoch {epoch}: nothing generated ({result['status']})")
        entry.update({
            "our_design_iiptm": np.nan, "predicted_iiptm": np.nan,
            "field_best_iiptm": np.nan, "field_median_iiptm": np.nan,
            "place": np.nan, "would_have_won": False,
            "lineage_delta": np.nan, "lineage_updated": False,
        })
        entry["elapsed_seconds"] = round(time.monotonic() - t0, 1)
        return entry

    sequences = list(shortlist["sequence"])

    # -- Rank and select -------------------------------------------------------
    if args.mode == "cpu":
        quality = surrogate_rank_local(sequences, target)
        entry["surrogate_pool"] = len(sequences)
        if quality:
            best_seq = next(iter(quality))
            predicted = quality[best_seq]
            preds = list(quality.values())
            entry["surrogate_best"] = float(preds[0])
            entry["surrogate_median"] = float(np.median(preds))
        else:
            best_seq = sequences[0]
            predicted = np.nan
            entry["surrogate_best"] = np.nan
            entry["surrogate_median"] = np.nan
        design_iiptm = predicted
        entry["our_design_iiptm"] = float(predicted) if predicted == predicted else np.nan
        entry["predicted_iiptm"] = float(predicted) if predicted == predicted else np.nan

    elif args.mode == "gpu":
        from scripts.mine import (archive_screen, boltzgen_rank,
                                  select_by_expected_value, surrogate_rank)

        quality = surrogate_rank(sequences, target)
        psh_pool = min(len(sequences), args.shortlist)
        work = run_dir / f"epoch{epoch}"
        ordered, psh, folds = select_by_expected_value(
            sequences, quality, psh_pool, work / "psh", 3)
        kept = archive_screen(ordered[:args.shortlist], target,
                              allowed_v, cdr3_len)
        if not kept:
            log(f"epoch {epoch}: all candidates rejected by archive screen")
            entry.update({
                "status": "all_duplicates",
                "our_design_iiptm": np.nan, "predicted_iiptm": np.nan,
                "field_best_iiptm": np.nan, "field_median_iiptm": np.nan,
                "place": np.nan, "would_have_won": False,
                "lineage_delta": np.nan, "lineage_updated": False,
            })
            entry["elapsed_seconds"] = round(time.monotonic() - t0, 1)
            return entry

        ranked = boltzgen_rank(kept, f"replay_{args.run}_e{epoch}",
                               args.nova_dir, work / "boltzgen")
        if ranked is None or ranked.empty:
            log(f"epoch {epoch}: BoltzGen returned nothing")
            entry.update({
                "status": "no_boltzgen",
                "our_design_iiptm": np.nan, "predicted_iiptm": np.nan,
                "field_best_iiptm": np.nan, "field_median_iiptm": np.nan,
                "place": np.nan, "would_have_won": False,
                "lineage_delta": np.nan, "lineage_updated": False,
            })
            entry["elapsed_seconds"] = round(time.monotonic() - t0, 1)
            return entry

        best_seq = ranked["sequence"].iat[0]
        design_iiptm = float(ranked["design_iiptm"].iat[0])
        predicted = quality.get(best_seq, np.nan) if quality else np.nan
        entry["our_design_iiptm"] = design_iiptm
        entry["predicted_iiptm"] = float(predicted) if predicted == predicted else np.nan

    # -- Compare to field ------------------------------------------------------
    iiptm_for_comparison = entry["our_design_iiptm"]
    if np.isnan(iiptm_for_comparison):
        field_info = {"field_best_iiptm": np.nan, "field_median_iiptm": np.nan,
                      "place": np.nan, "would_have_won": False}
    else:
        field_info = compare_to_field(iiptm_for_comparison, epoch, target)
    entry.update(field_info)

    # -- Update lineage --------------------------------------------------------
    best_cdr3 = ""
    if not shortlist.empty:
        match = shortlist[shortlist["sequence"] == best_seq]
        if not match.empty:
            best_cdr3 = match["cdr3"].iat[0]

    wrote = False
    if iiptm_for_comparison == iiptm_for_comparison:  # not NaN
        wrote = lineage_update(allowed_v, cdr3_len, epoch, best_seq,
                               best_cdr3, iiptm_for_comparison, lineage_path)
    entry["lineage_updated"] = wrote
    parent_iiptm = entry["lineage_parent_iiptm"]
    if parent_iiptm is not None and iiptm_for_comparison == iiptm_for_comparison:
        entry["lineage_delta"] = iiptm_for_comparison - parent_iiptm
    else:
        entry["lineage_delta"] = np.nan

    if wrote and parent_iiptm is not None:
        log(f"lineage updated: {iiptm_for_comparison:.3f} "
            f"(delta {entry['lineage_delta']:+.3f} vs parent {parent_iiptm:.3f})")
    elif wrote:
        log(f"lineage updated: {iiptm_for_comparison:.3f} (first for this niche)")

    entry["elapsed_seconds"] = round(time.monotonic() - t0, 1)
    return entry


# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------

SUMMARY_COLS = [
    "epoch", "allowed_v", "allowed_cdr3_length", "status", "mode",
    "generated", "valid", "surrogate_pool", "surrogate_best", "surrogate_median",
    "our_design_iiptm", "predicted_iiptm",
    "field_best_iiptm", "field_median_iiptm", "place", "would_have_won",
    "lineage_parent_epoch", "lineage_parent_iiptm", "lineage_delta",
    "lineage_parent_used", "lineage_updated",
]


def write_summary(run_dir: Path) -> Path:
    """Read the journal and write (or overwrite) summary.csv."""
    journal_path = run_dir / "journal.jsonl"
    if not journal_path.exists():
        raise SystemExit(f"no journal at {journal_path}")
    rows = []
    for line in journal_path.open():
        line = line.strip()
        if line:
            rows.append(json.loads(line))
    df = pd.DataFrame(rows)
    # Keep only the last entry per epoch
    df = df.drop_duplicates("epoch", keep="last").sort_values("epoch")
    cols = [c for c in SUMMARY_COLS if c in df.columns]
    summary = df[cols]
    path = run_dir / "summary.csv"
    summary.to_csv(path, index=False)
    return path


def report(run_dir: Path) -> None:
    """Print the summary table."""
    path = run_dir / "summary.csv"
    if not path.exists():
        path = write_summary(run_dir)
    df = pd.read_csv(path)
    with pd.option_context("display.width", 220, "display.max_rows", 200,
                           "display.float_format", "{:.3f}".format):
        print(df.to_string(index=False))
    print()
    ok = df[df["status"].str.contains("ok", na=False)]
    chimeric = df[df["status"].str.startswith("chimeric_fallback", na=False)]
    print(f"{len(ok)} of {len(df)} epochs produced a candidate"
          f" ({len(chimeric)} via chimeric fallback)" if len(chimeric) else
          f"{len(ok)} of {len(df)} epochs produced a candidate")
    if len(ok):
        scored = ok["our_design_iiptm"].dropna()
        if not scored.empty:
            print(f"  our median design_iiptm: {scored.median():.3f}")
            print(f"  field median:            {ok['field_median_iiptm'].dropna().median():.3f}")
        wins = ok["would_have_won"].sum()
        total = ok["would_have_won"].notna().sum()
        print(f"  would have won: {int(wins)} of {total} "
              f"({wins / total:.0%})" if total else "  no field data")
        deltas = ok["lineage_delta"].dropna()
        if not deltas.empty:
            print(f"  lineage delta:  median {deltas.median():+.3f}, "
                  f"mean {deltas.mean():+.3f}")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Replay past epochs offline with hill-climbing simulation")
    parser.add_argument("--epochs", required=True,
                        help="epoch range, e.g. 26663-26688 or 26663,26670")
    parser.add_argument("--run", required=True,
                        help="run name (isolates lineage, journal, summary)")
    parser.add_argument("--mode", choices=["cpu", "gpu"], default="cpu",
                        help="cpu = surrogate only; gpu = full pipeline with BoltzGen")
    parser.add_argument("--target", default=NANOBODY_TARGET[0])
    parser.add_argument("--candidates", type=int, default=3000)
    parser.add_argument("--donors", type=int, default=40)
    parser.add_argument("--shortlist", type=int, default=10)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--no-cutoff", action="store_true",
                        help="let the generator see the whole archive (look-ahead)")
    parser.add_argument("--redo", action="store_true",
                        help="re-replay epochs already in the journal")
    parser.add_argument("--report", action="store_true",
                        help="print the summary table and stop")
    parser.add_argument("--nova-dir", type=Path,
                        default=Path("/home/user/nova-upstream"),
                        help="nova-upstream checkout for BoltzGen (gpu mode)")
    args = parser.parse_args()

    run_dir = DATA_DIR / "replay" / args.run
    run_dir.mkdir(parents=True, exist_ok=True)

    if args.report:
        report(run_dir)
        return

    epochs = parse_epochs(args.epochs)
    journal_path = run_dir / "journal.jsonl"

    done: set[int] = set()
    if not args.redo and journal_path.exists():
        for line in journal_path.open():
            line = line.strip()
            if line:
                done.add(json.loads(line)["epoch"])

    log(f"replaying {len(epochs)} epochs in '{args.run}' (mode={args.mode}, "
        f"cutoff={'off' if args.no_cutoff else 'on'})")

    for epoch in epochs:
        if epoch in done:
            log(f"epoch {epoch} already in journal; --redo to repeat")
            continue
        try:
            entry = replay_epoch(epoch, args.target, args, run_dir)
        except Exception as exc:
            log(f"epoch {epoch} crashed: {type(exc).__name__}: {exc}")
            entry = {
                "epoch": epoch, "status": "crashed",
                "error": f"{type(exc).__name__}: {exc}",
                "timestamp": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                "mode": args.mode,
            }
        with journal_path.open("a") as f:
            f.write(json.dumps(entry, default=str) + "\n")
        done.add(epoch)
        iiptm = entry.get("our_design_iiptm")
        iiptm_str = f"{iiptm:.3f}" if iiptm and iiptm == iiptm else "n/a"
        won = entry.get("would_have_won", False)
        log(f"epoch {epoch} done: iiptm={iiptm_str}, "
            f"place={entry.get('place', 'n/a')}, "
            f"won={won}, "
            f"{entry.get('elapsed_seconds', 0):.0f}s")

    summary_path = write_summary(run_dir)
    log(f"summary -> {summary_path}")
    report(run_dir)


if __name__ == "__main__":
    main()
