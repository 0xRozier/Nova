"""Inter-epoch lineage ledger for hill-climbing.

Append-only JSONL at ``data/mining/lineage.jsonl`` (same pattern as
``journal.jsonl``).  Each entry records the best design_iiptm seen for a
(v_gene, cdr3_length) niche.  The miner loads the best known parent at the
start of an epoch and biases generation towards it; after scoring, it updates
the ledger only if the new best improves on the old one.

design_iiptm is the metric because it is absolute and comparable across
epochs, unlike rank_sum which is relative to the batch.
"""
import json
from datetime import datetime, timezone
from pathlib import Path

from nova_lab import DATA_DIR

LINEAGE_PATH = DATA_DIR / "mining" / "lineage.jsonl"


def _niche_key(v_gene: str, cdr3_length: int) -> str:
    return f"{v_gene}:{cdr3_length}"


def best_for(v_gene: str, cdr3_length: int, path: Path = LINEAGE_PATH) -> dict | None:
    """Best entry for this (v_gene, cdr3_length) niche, or None."""
    if not path.exists():
        return None
    best: dict | None = None
    key = _niche_key(v_gene, cdr3_length)
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            try:
                entry = json.loads(line)
            except (json.JSONDecodeError, ValueError):
                continue
            if _niche_key(entry.get("v_gene", ""), entry.get("cdr3_length", 0)) != key:
                continue
            if best is None or entry.get("design_iiptm", 0) > best.get("design_iiptm", 0):
                best = entry
    return best


def update(v_gene: str, cdr3_length: int, epoch: int, sequence: str,
           cdr3: str, design_iiptm: float, path: Path = LINEAGE_PATH) -> bool:
    """Append if *design_iiptm* improves on the niche's current best.

    Returns True if the entry was written.
    """
    current = best_for(v_gene, cdr3_length, path)
    if current is not None and design_iiptm <= current.get("design_iiptm", 0):
        return False
    entry = {
        "v_gene": v_gene,
        "cdr3_length": cdr3_length,
        "epoch": epoch,
        "sequence": sequence,
        "cdr3": cdr3,
        "design_iiptm": design_iiptm,
        "timestamp": datetime.now(timezone.utc).isoformat(timespec="seconds"),
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a") as fh:
        fh.write(json.dumps(entry) + "\n")
    return True
