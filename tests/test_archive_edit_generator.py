"""Tests for the archive-edit CDR3 generator and propose_from_archive.

The archive-edit strategy takes a whole archive sequence as the donor and
applies minimal conservative point mutations to the interior of its CDR3
(positions 3:-j_tail), preserving the V-encoded head and J-encoded tail.
Mutations use physicochemically similar amino acids (BLOSUM62 neighbours).

    python -m pytest tests/test_archive_edit_generator.py -v
"""
import random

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
