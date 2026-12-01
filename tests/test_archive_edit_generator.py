"""Tests for the archive-edit CDR3 generator and propose_from_archive.

The archive-edit strategy takes a whole archive sequence as the donor and
shuffles the interior of its CDR3, preserving the V-encoded head ([:3]) and
J-encoded tail ([-j_tail:]). It falls back to point mutations when the CDR3
is too short to permute (interior < 3 residues).

    python -m pytest tests/test_archive_edit_generator.py -v
"""
import random

import pytest

from nova_lab.cdr3_generators import AAS, ArchiveEditGenerator, make_generator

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
    """The first 3 residues (V-encoded) are never touched on the permutation path.

    Only tested for lengths where interior >= 3 (length >= 10 with j_tail=4).
    The fallback (point mutations) can touch any mutable position, same as
    ChimericGenerator.
    """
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
def test_permutation_preserves_amino_acid_composition(length):
    """Interior permutation: the sorted amino acids of the interior are the same."""
    gen = ArchiveEditGenerator()
    rng = random.Random(99)
    donor = DONOR[:length].ljust(length, "G")
    interior_start = 3
    interior_end = length - J_TAIL
    if interior_end - interior_start < 3:
        pytest.skip("interior too short for permutation path")
    original_interior = sorted(donor[interior_start:interior_end])
    for _ in range(30):
        out = gen.generate_cdr3(donor, length, J_TAIL, rng)
        permuted_interior = sorted(out[interior_start:interior_end])
        assert permuted_interior == original_interior, (
            f"composition changed: {original_interior} -> {permuted_interior}")


@pytest.mark.parametrize("length", [10, 14, 18])
def test_output_differs_from_input(length):
    """The permuted CDR3 is not identical to the donor."""
    gen = ArchiveEditGenerator()
    rng = random.Random(0)
    donor = DONOR[:length].ljust(length, "G")
    different = 0
    for _ in range(20):
        out = gen.generate_cdr3(donor, length, J_TAIL, rng)
        if out != donor[:length]:
            different += 1
    assert different > 0, "every output was identical to the donor"


def test_fallback_to_point_mutations_for_short_cdr3():
    """CDR3 < 9 residues has interior < 3: falls back to point mutations."""
    gen = ArchiveEditGenerator()
    rng = random.Random(5)
    # 8-residue CDR3: head=3, tail=4 -> interior=1, too short to permute
    donor = "ARGSSFDY"
    length = 8
    different = 0
    for _ in range(30):
        out = gen.generate_cdr3(donor, length, J_TAIL, rng)
        assert len(out) == length
        # Point mutations may change composition (not just permutation)
        if sorted(out[:4]) != sorted(donor[:4]):
            different += 1
    # At least some should have mutated (point mutations with 2-4 changes)
    assert different > 0, "fallback mutations never changed the mutable region"


def test_all_outputs_are_valid_amino_acids():
    gen = ArchiveEditGenerator()
    rng = random.Random(13)
    for length in [8, 10, 14, 18]:
        donor = DONOR[:length].ljust(length, "G")
        for _ in range(20):
            out = gen.generate_cdr3(donor, length, J_TAIL, rng)
            assert set(out) <= set(AAS), f"invalid residue in {out}"
