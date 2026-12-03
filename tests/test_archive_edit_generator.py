"""Tests for the archive-edit CDR3 generator and propose_from_archive.

The archive-edit strategy takes a whole archive sequence as the donor and
applies minimal conservative point mutations to the interior of its CDR3
(positions 3:-j_tail), preserving the V-encoded head and J-encoded tail.
Mutations use physicochemically similar amino acids (BLOSUM62 neighbours).

    python -m pytest tests/test_archive_edit_generator.py -v
"""
import math
import random

import pandas as pd
import pytest

from nova_lab.cdr3_generators import (AAS, SIMILAR_AA, ArchiveEditGenerator,
                                       _conservative_sub, make_generator)

# A realistic 18-residue CDR3: greasy interior, J-tail GFDY
DONOR = "ARVVLLIIFFWWYYSSGFDY"
J_TAIL = 4


def test_make_generator_returns_archive_edit():
    gen = make_generator("archive_edit")
    assert isinstance(gen, ArchiveEditGenerator)


@pytest.mark.parametrize("length", [9, 11, 14, 18])
def test_length_is_exact(length):
    gen = ArchiveEditGenerator()
    rng = random.Random(42)
    donor = DONOR[:length].ljust(length, "G")
    for _ in range(30):
        out = gen.generate_cdr3(donor, length, J_TAIL, rng)
        assert len(out) == length


@pytest.mark.parametrize("length", [10, 11, 14, 18])
def test_head_preserved(length):
    """The first 3 residues (V-encoded) are never touched."""
    gen = ArchiveEditGenerator()
    rng = random.Random(7)
    donor = DONOR[:length].ljust(length, "G")
    for _ in range(30):
        out = gen.generate_cdr3(donor, length, J_TAIL, rng)
        assert out[:3] == donor[:3], f"head changed: {donor[:3]} -> {out[:3]}"


@pytest.mark.parametrize("length", [9, 11, 14, 18])
def test_j_tail_preserved(length):
    """The last j_tail residues (J-encoded) are never touched."""
    gen = ArchiveEditGenerator()
    rng = random.Random(7)
    donor = DONOR[:length].ljust(length, "G")
    for _ in range(30):
        out = gen.generate_cdr3(donor, length, J_TAIL, rng)
        expected_tail = donor[length - J_TAIL:]
        assert out[length - J_TAIL:] == expected_tail, (
            f"tail changed: {expected_tail} -> {out[length - J_TAIL:]}")


@pytest.mark.parametrize("length", [10, 14, 18])
def test_output_differs_from_input(length):
    """The mutated CDR3 is not identical to the donor."""
    gen = ArchiveEditGenerator()
    rng = random.Random(0)
    donor = DONOR[:length].ljust(length, "G")
    different = 0
    for _ in range(20):
        out = gen.generate_cdr3(donor, length, J_TAIL, rng)
        if out != donor[:length]:
            different += 1
    assert different > 0, "every output was identical to the donor"


@pytest.mark.parametrize("length", [10, 14, 18])
def test_minimum_mutation_count(length):
    """The number of mutations meets the CDR3 identity < 0.85 requirement."""
    gen = ArchiveEditGenerator()
    rng = random.Random(42)
    donor = DONOR[:length].ljust(length, "G")
    expected_min = max(2, int(length * 0.15) + 1)
    for _ in range(30):
        out = gen.generate_cdr3(donor, length, J_TAIL, rng)
        n_changes = sum(a != b for a, b in zip(donor, out))
        assert n_changes >= expected_min, (
            f"only {n_changes} mutations for length {length}, "
            f"expected >= {expected_min}")
        # CDR3 identity must be < 0.85
        identity = sum(a == b for a, b in zip(donor, out)) / length
        assert identity < 0.85, f"CDR3 identity {identity:.2f} >= 0.85"


def test_conservative_substitutions_are_similar():
    """_conservative_sub returns a physicochemically similar amino acid."""
    rng = random.Random(99)
    for aa in AAS:
        for _ in range(10):
            sub = _conservative_sub(aa, rng)
            assert sub != aa or aa not in SIMILAR_AA, (
                f"conservative sub returned the same AA: {aa}")
            assert sub in AAS, f"invalid amino acid: {sub}"
            if aa in SIMILAR_AA:
                assert sub in SIMILAR_AA[aa], (
                    f"{sub} not in SIMILAR_AA[{aa}] = {SIMILAR_AA[aa]}")


def test_mutations_use_conservative_substitutions():
    """Mutated positions use physicochemically similar amino acids."""
    gen = ArchiveEditGenerator()
    rng = random.Random(13)
    donor = "ARVVLLIIFFWWYYSSGFDY"  # length 20
    length = 20
    for _ in range(30):
        out = gen.generate_cdr3(donor, length, J_TAIL, rng)
        for i in range(3, length - J_TAIL):
            if out[i] != donor[i]:
                # The substitution should be in the SIMILAR_AA list
                assert out[i] in SIMILAR_AA.get(donor[i], list(AAS)), (
                    f"position {i}: {donor[i]} -> {out[i]} not conservative")


def test_fallback_for_short_cdr3():
    """CDR3 with no mutable interior returns the padded donor unchanged."""
    gen = ArchiveEditGenerator()
    rng = random.Random(5)
    # 7-residue CDR3: head=3, tail=4 -> interior=0, no room to mutate
    donor = "ARGSFDY"
    length = 7
    out = gen.generate_cdr3(donor, length, J_TAIL, rng)
    assert len(out) == length
    assert out == donor  # no mutable positions


def test_all_outputs_are_valid_amino_acids():
    gen = ArchiveEditGenerator()
    rng = random.Random(13)
    for length in [8, 10, 14, 18]:
        donor = DONOR[:length].ljust(length, "G")
        for _ in range(20):
            out = gen.generate_cdr3(donor, length, J_TAIL, rng)
            assert set(out) <= set(AAS), f"invalid residue in {out}"


# ---------------------------------------------------------------------------
# Tests for dynamic TARGET_MISMATCHES in propose_from_archive
# ---------------------------------------------------------------------------

class TestDynamicTargetMismatches:
    """The whole-sequence identity < 0.95 rule requires a per-donor mismatch
    target based on the donor's sequence length, not a fixed constant."""

    def test_formula_gives_8_for_120(self):
        """A 120-residue nanobody needs 8 mismatches (not 7) because
        SequenceMatcher.ratio() can be ~0.5% higher than Hamming."""
        seq_len = 120
        target = math.ceil(seq_len * 0.055) + 1
        assert target == 8

    def test_formula_gives_9_for_128(self):
        seq_len = 128
        target = math.ceil(seq_len * 0.055) + 1
        assert target == 9

    def test_formula_gives_8_for_113(self):
        seq_len = 113
        target = math.ceil(seq_len * 0.055) + 1
        assert target == 8

    @pytest.mark.parametrize("seq_len", [113, 120, 125, 128, 133])
    def test_target_ensures_sm_ratio_below_095(self, seq_len):
        """With target_mm mutations on a sequence of seq_len, the Hamming-based
        identity is safely below 0.95 even accounting for SequenceMatcher."""
        target = math.ceil(seq_len * 0.055) + 1
        hamming_identity = 1 - target / seq_len
        assert hamming_identity < 0.945, (
            f"L={seq_len}, target={target}: identity {hamming_identity:.4f} not safe")


class TestDonorFeasibility:
    """Infeasible donors (CDR3 interior + v_budget < target) are skipped."""

    def test_cdr3_12_low_v_identity_infeasible(self):
        """CDR3 12 with v_identity 82.5 -> v_budget 0, interior 5.
        Target for ~120 residues = 8. 5 < 8 -> infeasible."""
        cdr3_len = 12
        head, j_tail = 3, 4
        interior = cdr3_len - head - j_tail
        v_identity = 82.5
        v_budget = max(0, int((v_identity - 82.5) * 98 / 100))
        seq_len = 120
        target = math.ceil(seq_len * 0.055) + 1
        assert interior + v_budget < target, "should be infeasible"

    def test_cdr3_21_high_v_identity_feasible(self):
        """CDR3 21 with v_identity 85.0 -> v_budget 2, interior 14.
        Target for ~127 residues = 8. 16 >= 8 -> feasible."""
        cdr3_len = 21
        head, j_tail = 3, 4
        interior = cdr3_len - head - j_tail
        v_identity = 85.0
        v_budget = max(0, int((v_identity - 82.5) * 98 / 100))
        seq_len = 127
        target = math.ceil(seq_len * 0.055) + 1
        assert interior + v_budget >= target, "should be feasible"

    def test_cdr3_12_needs_high_v_to_be_feasible(self):
        """CDR3 12 interior=5. For target=8, needs v_budget>=3,
        so v_identity >= 82.5 + 3*100/98 = 85.6."""
        cdr3_len = 12
        interior = cdr3_len - 3 - 4  # = 5
        target = 8  # for ~120 residues
        needed_v_budget = target - interior  # = 3
        min_v_identity = 82.5 + needed_v_budget * 100 / 98
        assert min_v_identity > 85.5, "needs high v_identity"


class TestCdr3TooShort:
    """CDR3 <= 7 has 0 mutable interior positions and must be skipped."""

    @pytest.mark.parametrize("cdr3_len", [5, 6, 7])
    def test_zero_interior(self, cdr3_len):
        interior = cdr3_len - 3 - min(J_TAIL, cdr3_len)
        assert interior <= 0, f"CDR3 {cdr3_len} should have no mutable interior"

    def test_cdr3_8_has_one_interior(self):
        interior = 8 - 3 - J_TAIL
        assert interior == 1, "CDR3 8 has 1 mutable position"


# ---------------------------------------------------------------------------
# Tests for lineage parent injection in propose_from_archive
# ---------------------------------------------------------------------------

class TestLineageBias:
    """The lineage_parent parameter surfaces in the output dict."""

    def test_lineage_parent_used_key_present_without_parent(self):
        """lineage_parent_used is False when no parent is passed."""
        from scripts.propose_nanobody import propose_from_archive
        # Minimal params that will hit "no_framework_donor" quickly.
        params = {"epoch": 99999, "allowed_v": "IGHV_FAKE", "allowed_cdr3_length": 18}
        result = propose_from_archive(params, candidates=1, n_donors=1,
                                      shortlist=1, log=lambda *a: None)
        assert "lineage_parent_used" in result
        assert result["lineage_parent_used"] is False

    def test_lineage_parent_used_key_present_with_parent(self):
        """lineage_parent_used is in the output when a parent is passed,
        even if the epoch fails for other reasons."""
        from scripts.propose_nanobody import propose_from_archive
        params = {"epoch": 99999, "allowed_v": "IGHV_FAKE", "allowed_cdr3_length": 18}
        parent = {"sequence": "EVQLVESGGGLVQAGG", "design_iiptm": 0.7, "epoch": 99998}
        result = propose_from_archive(params, candidates=1, n_donors=1,
                                      shortlist=1, lineage_parent=parent,
                                      log=lambda *a: None)
        assert "lineage_parent_used" in result


class TestArchiveCutoff:
    """archive_cutoff filters the donor pool to sequences known before that epoch."""

    @staticmethod
    def _make_archive_df(sequences, epochs):
        """Build a minimal archive DataFrame with all required metric columns."""
        import numpy as np
        n = len(sequences)
        return pd.DataFrame({
            "sequence": sequences,
            "cdr3": ["ABCDE"] * n,
            "epoch": epochs,
            "v_genes": ["IGHV3-23"] * n,
            "v_identity": [90.0] * n,
            "j_identity": [90.0] * n,
            "design_iiptm": [0.5] * n,
            "design_ptm": [0.8] * n,
            "design_to_target_iptm": [0.5] * n,
            "min_design_to_target_pae": [2.0] * n,
            "interaction_pae": [10.0] * n,
            "plip_hbonds_refolded": [5.0] * n,
            "plip_saltbridge_refolded": [2.0] * n,
            "delta_sasa_refolded": [500.0] * n,
            "liability_score": [100.0] * n,
            "liability_num_violations": [1.0] * n,
        })

    def test_cutoff_reduces_pool(self, tmp_path):
        """Passing archive_cutoff filters out sequences from later epochs."""
        import numpy as np

        df = self._make_archive_df(
            ["SEQ_OLD", "SEQ_NEW", "SEQ_UNDATED"],
            [100.0, 200.0, np.nan],
        )
        ds = tmp_path / "dataset"
        ds.mkdir()
        df.to_parquet(ds / "P05231_nanobodies.parquet")

        from unittest.mock import patch
        from scripts.propose_nanobody import propose_from_archive

        # Patch DATA_DIR so the function reads our temp parquet.
        # Also patch dated_archive_snapshot to return only SEQ_UNDATED
        # (simulating it being in the pre-cutoff snapshot).
        with patch("scripts.propose_nanobody.DATA_DIR", tmp_path), \
             patch("scripts.propose_nanobody.dated_archive_snapshot",
                   return_value={"SEQ_UNDATED"}):
            logs = []
            params = {"epoch": 150, "allowed_v": "IGHV3-23",
                      "allowed_cdr3_length": 5}
            result = propose_from_archive(
                params, candidates=1, n_donors=10, shortlist=1,
                seed=0, archive_cutoff=150,
                log=lambda msg: logs.append(msg))

        # The cutoff log should report filtering.
        cutoff_logs = [l for l in logs if "archive restricted" in l]
        assert cutoff_logs, f"no cutoff log found in: {logs}"
        # Only SEQ_OLD (epoch 100 < 150) and SEQ_UNDATED (in snapshot) pass.
        # SEQ_NEW (epoch 200 >= 150) is excluded.
        assert "2 of 3" in cutoff_logs[0]

    def test_no_cutoff_keeps_all(self, tmp_path):
        """Without archive_cutoff, no filtering happens."""
        import numpy as np

        df = self._make_archive_df(["SEQ_A", "SEQ_B"], [100.0, 200.0])
        ds = tmp_path / "dataset"
        ds.mkdir()
        df.to_parquet(ds / "P05231_nanobodies.parquet")

        from unittest.mock import patch
        from scripts.propose_nanobody import propose_from_archive

        with patch("scripts.propose_nanobody.DATA_DIR", tmp_path):
            logs = []
            params = {"epoch": 150, "allowed_v": "IGHV3-23",
                      "allowed_cdr3_length": 5}
            result = propose_from_archive(
                params, candidates=1, n_donors=10, shortlist=1,
                seed=0, archive_cutoff=None,
                log=lambda msg: logs.append(msg))

        cutoff_logs = [l for l in logs if "archive restricted" in l]
        assert not cutoff_logs, "cutoff filtering should not happen without archive_cutoff"
