"""Tests du lot d'edition appariee : la forme du lot, et chaque verdict sur reponse plantee."""
import numpy as np
import pandas as pd
import pytest

from nova_lab import REPO_ROOT
from scripts.build_edit_operators_batch import (
    ABS_OFFSET, BETTER_MEAN, BETTER_WINS_G1, CDR3_MEAN, CDR3_WINS, K, NOT_PRESERVE,
    PRESERVE_MEDIAN, PRESERVE_SHARE, PRESERVE_SIGMA, SAME, V_MOVES, analyse, verdict)

BATCH = REPO_ROOT / "inputs" / "kaggle_edit_operators.csv"
quiet = lambda *a, **k: None                                        # noqa: E731


def test_thresholds_are_the_pre_registered_ones():
    assert (ABS_OFFSET, PRESERVE_MEDIAN, PRESERVE_SIGMA, PRESERVE_SHARE, NOT_PRESERVE) == \
        (0.027, -0.02, 0.06, 0.50, -0.05)
    assert (BETTER_MEAN, BETTER_WINS_G1, SAME, CDR3_MEAN, CDR3_WINS) == (0.03, 4, 0.02, 0.02, 6)
    assert sum(V_MOVES.values()) == 10 and K == 3


# ---------------------------------------------------------------------------
# aller-retour synthetique : on plante la reponse, analyse doit la retrouver
# ---------------------------------------------------------------------------
def _lot(tmp_path, *, med=None, sigma=None, offset=0.0, seed=0):
    """9 parents (5 G1, 4 G2). `med` et `sigma` donnent, par bras, la loi de delta."""
    med = {"A": -0.08, "B": -0.004, "B0": -0.004, **(med or {})}
    sigma = {"A": 0.12, "B": 0.03, "B0": 0.03, **(sigma or {})}
    rng = np.random.default_rng(seed)
    rows, scores = [], []
    for i in range(9):
        grp = "G1" if i < 5 else "G2"
        base = 0.80 + 0.005 * rng.standard_normal()
        pseq = f"PARENT{i}" + "A" * 100
        rows.append(dict(sequence=pseq, arm="parent", parent_id=i, group=grp, parent_iiptm=base,
                         label=f"parent#{i}"))
        scores.append(dict(sequence=pseq, design_iiptm=base + offset))
        for arm in (["A", "B", "B0"] if grp == "G1" else ["B", "B0"]):
            for j in range(3):
                cseq = f"{arm}X{i}Y{j}" + "C" * 100
                rows.append(dict(sequence=cseq, arm=arm, parent_id=i, group=grp, parent_iiptm=base,
                                 label=f"{arm}#{i}.{j}"))
                scores.append(dict(sequence=cseq,
                                   design_iiptm=base + offset + med[arm] + sigma[arm] * rng.standard_normal()))
    b, s = tmp_path / "b.csv", tmp_path / "s.csv"
    pd.DataFrame(rows).to_csv(b, index=False)
    pd.DataFrame(scores).to_csv(s, index=False)
    return str(s), str(b)


def test_the_field_operator_that_preserves_and_beats_ours_is_found(tmp_path):
    r = analyse(*_lot(tmp_path), log=quiet)
    assert r["reading2"] == "oui"
    assert r["reading3"]["state"] == "B meilleur"
    assert any("PRESERVE LE SCORE SANS SELECTION" in v for v in verdict(r))


def test_no_operator_difference_and_no_preservation_points_at_measurement(tmp_path):
    """Le cas ou l'avantage du champ est de mesurer et de trier : A et B se valent, aucun ne preserve."""
    r = analyse(*_lot(tmp_path, med={"A": -0.10, "B": -0.10, "B0": -0.10},
                      sigma={"A": 0.12, "B": 0.12, "B0": 0.12}), log=quiet)
    assert r["reading2"] == "non"
    assert any("mesurer" in v and "trier" in v for v in verdict(r))


def test_high_noise_makes_a_vs_b_undecided_and_that_is_the_right_answer(tmp_path):
    """Sigma 0,12 et 5 parents : l'erreur-type du contraste est ~0,05, donc « A ~ B » est
    rarement atteignable meme si A et B sont identiques. La conclusion sur B ne doit pas en dependre."""
    states = set()
    for seed in range(12):
        d = tmp_path / f"s{seed}"
        d.mkdir()
        r = analyse(*_lot(d, med={"A": -0.10, "B": -0.10, "B0": -0.10},
                          sigma={"A": 0.12, "B": 0.12, "B0": 0.12}, seed=seed), log=quiet)
        states.add(r["reading3"]["state"])
        assert r["reading2"] == "non"
    assert "indecis" in states                       # le cas courant a ce niveau de bruit


def test_preserving_B_that_does_not_beat_A_is_not_called_a_design_flaw(tmp_path):
    r = analyse(*_lot(tmp_path, med={"A": -0.004, "B": -0.004}, sigma={"A": 0.03}), log=quiet)
    assert r["reading2"] == "oui" and r["reading3"]["state"] == "A ~ B"
    assert any("n'est pas l'operateur" in v or "ne vient pas de l'operateur" in v for v in verdict(r))


def test_a_large_but_unanimous_looking_edge_needs_enough_parents(tmp_path):
    """Contraste moyen > 0,03 mais B ne gagne que sur 3 parents sur 5 : pas « meilleur »."""
    path = _lot(tmp_path, med={"A": -0.004, "B": -0.004}, sigma={"A": 0.001, "B": 0.001})
    r = analyse(*path, log=quiet)
    assert r["reading3"]["state"] != "B meilleur"


def test_intact_cdr3_is_found_when_it_helps(tmp_path):
    r = analyse(*_lot(tmp_path, med={"B": -0.06, "B0": 0.0}, sigma={"B": 0.01, "B0": 0.01}), log=quiet)
    assert r["reading4"]["state"] == "le CDR3 intact apporte"


def test_intact_cdr3_is_not_called_without_a_difference(tmp_path):
    r = analyse(*_lot(tmp_path, sigma={"B": 0.001, "B0": 0.001}), log=quiet)
    assert r["reading4"]["state"] == "pas de difference"


def test_a_drifting_instrument_is_flagged(tmp_path):
    r = analyse(*_lot(tmp_path, offset=0.08), log=quiet)
    assert r["reading0_ok"] is False
    assert any("INSTRUMENT HORS TOLERANCE" in v for v in verdict(r))


def test_a_faithful_instrument_passes(tmp_path):
    r = analyse(*_lot(tmp_path, offset=0.004), log=quiet)
    assert r["reading0_ok"] is True


# ---------------------------------------------------------------------------
# le lot lui-meme, s'il a ete construit
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def batch():
    if not BATCH.exists():
        pytest.skip(f"{BATCH} pas encore construit")
    return pd.read_csv(BATCH)


def test_no_sequence_is_queried_twice(batch):
    assert batch["sequence"].is_unique


def test_every_child_has_a_parent_in_the_lot(batch):
    parents = set(batch[batch["arm"] == "parent"]["parent_id"])
    assert set(batch["parent_id"]) <= parents


def test_each_parent_gets_k_children_per_arm_it_is_eligible_for(batch):
    for (pid, grp), g in batch.groupby(["parent_id", "group"]):
        arms = set(g["arm"]) - {"parent"}
        assert arms == ({"A", "B", "B0"} if grp == "G1" else {"B", "B0"}), (pid, grp, arms)
        for arm in arms:
            assert (g["arm"] == arm).sum() == K, (pid, arm)


def test_our_operator_never_touches_the_framework(batch):
    a = batch[batch["arm"] == "A"]
    assert (a["nfr"] == 0).all()


def test_the_intact_arm_leaves_the_cdr3_alone(batch):
    assert (batch[batch["arm"] == "B0"]["n3"] == 0).all()


def test_the_field_arm_mutates_every_region(batch):
    b = batch[batch["arm"] == "B"]
    assert (b["n3"] >= 1).all() and (b["n12"] >= 1).mean() > 0.8 and (b["nfr"] >= 1).mean() > 0.8


def test_g2_parents_are_the_ones_our_operator_cannot_edit(batch):
    g2 = batch[(batch["group"] == "G2") & (batch["arm"] == "parent")]
    assert (g2["cdr3_length"] <= 13).all()


def test_every_child_is_legal_and_unique_to_the_validator_rules(batch):
    kids = batch[batch["arm"] != "parent"]
    assert (kids["layer1"] == "ok").all()
    assert (kids["v_identity"] >= 82).all() and (kids["j_identity"] >= 86).all()
    assert (kids["hamming"] >= 8).all(), "moins de 8 substitutions : identite entiere trop proche du parent"
    ident = 1 - kids["hamming"] / kids["sequence"].str.len()
    assert (ident < 0.95).all(), "identite entiere au parent >= 0,95 : ne passerait pas la regle d'unicite"
    assert (ident > 0.85).all(), "plus de 15 % de substitutions : ce n'est plus une edition"


@pytest.mark.skipif(__import__("shutil").which("hmmscan") is None, reason="hmmscan absent")
def test_the_legality_recorded_in_the_batch_is_real(batch):
    """Le champ `layer1` est ecrit par le build : on le reverifie, independamment, sur un echantillon."""
    from nova_lab.nanobodies import check_sequence
    kids = batch[batch["arm"] != "parent"].sample(12, random_state=0)
    for r in kids.itertuples():
        assert not check_sequence(r.sequence, r.v_gene, r.cdr3_length), r.label
