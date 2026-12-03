"""Measure J-gene risk on chimeric fallback winners from a replay run.

Usage:
    python -m scripts.analyze_j_risk [--run sweep_base]

Loads the journal + lineage of a replay run and, for every epoch that
would_have_won with a chimeric_fallback status, extracts the CDR3 tail
(last 3 residues) and checks whether it belongs to the safe set that
passes J identity >= 86% with all FR4 variants (matrix §7ter).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent.parent / "data"

# Tails known to pass J identity >= 86% with every FR4 variant
SAFE_TAILS = {"FDY", "FDV", "FDP", "MDV"}


def main(run: str = "sweep_base") -> None:
    run_dir = DATA_DIR / "replay" / run
    journal_path = run_dir / "journal.jsonl"
    lineage_path = run_dir / "lineage.jsonl"

    if not journal_path.exists():
        print(f"journal not found: {journal_path}", file=sys.stderr)
        sys.exit(1)

    # Load lineage: epoch -> entry
    lineage: dict[int, dict] = {}
    if lineage_path.exists():
        with open(lineage_path) as f:
            for line in f:
                e = json.loads(line)
                lineage[e["epoch"]] = e

    # Load journal entries
    with open(journal_path) as f:
        journal = [json.loads(line) for line in f]

    # Filter chimeric fallback winners
    chimeric_wins = [
        e for e in journal
        if e.get("would_have_won")
        and "chimeric_fallback" in (e.get("status") or "")
    ]

    if not chimeric_wins:
        print("No chimeric fallback wins found.")
        return

    print(f"{'epoch':>7}  {'cdr3_len':>8}  {'cdr3':>20}  {'tail':>5}  {'safe':>5}  {'predicted':>10}")
    print("-" * 70)

    safe_count = 0
    for entry in chimeric_wins:
        epoch = entry["epoch"]
        lin = lineage.get(epoch)
        if lin is None:
            print(f"{epoch:>7}  (no lineage entry)", file=sys.stderr)
            continue

        cdr3 = lin["cdr3"]
        tail = cdr3[-3:] if len(cdr3) >= 3 else cdr3
        is_safe = tail in SAFE_TAILS
        safe_count += is_safe

        predicted = entry.get("predicted_iiptm", float("nan"))
        print(f"{epoch:>7}  {entry['allowed_cdr3_length']:>8}  {cdr3:>20}  {tail:>5}  "
              f"{'yes' if is_safe else 'NO':>5}  {predicted:>10.4f}")

    total = len(chimeric_wins)
    print("-" * 70)
    print(f"Survival estimate: {safe_count}/{total} "
          f"({100 * safe_count / total:.0f}%) have safe J tails")
    if safe_count < total:
        risky = [t for e in chimeric_wins
                 for lin in [lineage.get(e["epoch"])]
                 if lin
                 for t in [lin["cdr3"][-3:] if len(lin["cdr3"]) >= 3 else lin["cdr3"]]
                 if t not in SAFE_TAILS]
        print(f"Risky tails seen: {sorted(set(risky))}")


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--run", default="sweep_base",
                        help="Replay run name (default: sweep_base)")
    args = parser.parse_args()
    main(args.run)
