"""Tests for the lineage ledger (nova_lab.lineage).

    python -m pytest tests/test_lineage.py -v
"""
import json

import pytest

from nova_lab import lineage


def test_best_for_absent_file(tmp_path):
    """best_for returns None when the ledger file does not exist."""
    path = tmp_path / "lineage.jsonl"
    assert lineage.best_for("IGHV3-23", 18, path=path) is None


def test_update_creates_file_and_writes(tmp_path):
    """update creates the file and writes the first entry."""
    path = tmp_path / "sub" / "lineage.jsonl"
    wrote = lineage.update("IGHV3-23", 18, 26400, "EVQLVESGG", "ARDGFDY",
                           0.700, path=path)
    assert wrote is True
    assert path.exists()
    entry = json.loads(path.read_text().strip())
    assert entry["v_gene"] == "IGHV3-23"
    assert entry["cdr3_length"] == 18
    assert entry["epoch"] == 26400
    assert entry["sequence"] == "EVQLVESGG"
    assert entry["cdr3"] == "ARDGFDY"
    assert entry["design_iiptm"] == 0.700
    assert "timestamp" in entry


def test_update_improvement_returns_true(tmp_path):
    """update appends and returns True when design_iiptm improves."""
    path = tmp_path / "lineage.jsonl"
    lineage.update("IGHV3-23", 18, 26400, "SEQ1", "CDR1", 0.700, path=path)
    wrote = lineage.update("IGHV3-23", 18, 26401, "SEQ2", "CDR2", 0.750,
                           path=path)
    assert wrote is True
    best = lineage.best_for("IGHV3-23", 18, path=path)
    assert best["design_iiptm"] == 0.750
    assert best["sequence"] == "SEQ2"


def test_update_no_improvement_returns_false(tmp_path):
    """update returns False and does not append when score is not higher."""
    path = tmp_path / "lineage.jsonl"
    lineage.update("IGHV3-23", 18, 26400, "SEQ1", "CDR1", 0.750, path=path)
    wrote = lineage.update("IGHV3-23", 18, 26401, "SEQ2", "CDR2", 0.700,
                           path=path)
    assert wrote is False
    # Also test equal score (not strictly improving).
    wrote = lineage.update("IGHV3-23", 18, 26402, "SEQ3", "CDR3", 0.750,
                           path=path)
    assert wrote is False
    lines = [l for l in path.read_text().splitlines() if l.strip()]
    assert len(lines) == 1  # only the original entry


def test_separate_niches_independent(tmp_path):
    """Different (v_gene, cdr3_length) niches are tracked independently."""
    path = tmp_path / "lineage.jsonl"
    lineage.update("IGHV3-23", 18, 26400, "SEQ_A", "CDR_A", 0.700, path=path)
    lineage.update("IGHV3-66", 11, 26400, "SEQ_B", "CDR_B", 0.800, path=path)

    best_a = lineage.best_for("IGHV3-23", 18, path=path)
    best_b = lineage.best_for("IGHV3-66", 11, path=path)
    assert best_a["sequence"] == "SEQ_A"
    assert best_b["sequence"] == "SEQ_B"

    # Updating one niche does not affect the other.
    lineage.update("IGHV3-23", 18, 26401, "SEQ_A2", "CDR_A2", 0.750,
                   path=path)
    assert lineage.best_for("IGHV3-66", 11, path=path)["design_iiptm"] == 0.800


def test_corrupted_line_ignored(tmp_path):
    """A corrupted JSON line does not crash best_for."""
    path = tmp_path / "lineage.jsonl"
    lineage.update("IGHV3-23", 18, 26400, "SEQ1", "CDR1", 0.700, path=path)
    with open(path, "a") as fh:
        fh.write("THIS IS NOT JSON\n")
        fh.write('{"v_gene": "IGHV3-23", "cdr3_length": 18, "epoch": 26401, '
                 '"sequence": "SEQ2", "cdr3": "CDR2", "design_iiptm": 0.800}\n')
    best = lineage.best_for("IGHV3-23", 18, path=path)
    assert best["design_iiptm"] == 0.800


def test_crash_robustness(tmp_path):
    """An incomplete write (no trailing newline) does not corrupt the ledger."""
    path = tmp_path / "lineage.jsonl"
    lineage.update("IGHV3-23", 18, 26400, "SEQ1", "CDR1", 0.700, path=path)
    # Simulate a partial write (truncated JSON).
    with open(path, "a") as fh:
        fh.write('{"v_gene": "IGHV3-23", "cdr3_leng')
    # best_for should still return the valid entry, ignoring the truncated line.
    best = lineage.best_for("IGHV3-23", 18, path=path)
    assert best is not None
    assert best["design_iiptm"] == 0.700
