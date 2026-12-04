"""Tests du lot qui mesure le replay : chaque verdict possible, sur reponse plantee."""
import numpy as np
import pandas as pd

from scripts.build_replay_check_batch import (
    CALIBRATION_BAD, RHO_NOT, RHO_RANKS, RIVAL_GAP, WINS_FOR_SURROGATE, analyse,
    field_table, verdict)

EPOCHS = list(range(26663, 26687))
quiet = lambda *a, **k: None                                         # noqa: E731


def _lot(tmp_path, *, given_gap=0.0, surrogate_edge=0.0, edge_wins=None, field_gap=-0.05,
         illegal_boost=0.0, rho_planted=False):
    """24 epoques x 3 bras. Les mesures sont plantees, `analyse` doit les retrouver."""
    rng = np.random.default_rng(1)
    rows, scores = [], []
    for i, e in enumerate(EPOCHS):
        base = 0.74 + 0.01 * rng.standard_normal()
        fmed = base - field_gap                  # le champ est a `field_gap` sous nous
        for arm in ("top1_given", "random_pool", "top1_pool"):
            seq = f"{arm.upper()}{e}" + "A" * 90
            meas = base + 0.01 * rng.standard_normal()
            illegal = arm == "top1_given" and i < 6
            if arm == "top1_pool":
                bonus = surrogate_edge if (edge_wins is None or i < edge_wins) else -surrogate_edge
                meas = base + bonus + 0.001 * rng.standard_normal()
            if arm == "random_pool":
                meas = base + 0.001 * rng.standard_normal()
            if illegal:
                meas += illegal_boost
            pred = (meas + given_gap) if arm == "top1_given" else meas
            if arm == "top1_given" and rho_planted:
                pred = 0.5 + 8 * (meas - 0.7)          # monotone : le surrogate classe
            rows.append(dict(sequence=seq, arm=arm, epoch=e, predicted_iiptm=pred,
                             layer1="human V identity 80 < 82" if illegal else "ok",
                             field_med=fmed, field_best=fmed + 0.03))
            scores.append(dict(sequence=seq, design_iiptm=meas))
    b, s = tmp_path / "b.csv", tmp_path / "s.csv"
    pd.DataFrame(rows).to_csv(b, index=False)
    pd.DataFrame(scores).to_csv(s, index=False)
    return str(s), str(b)


def test_thresholds_are_the_pre_registered_ones():
    assert (RHO_RANKS, RHO_NOT, CALIBRATION_BAD, RIVAL_GAP, WINS_FOR_SURROGATE) == \
        (0.50, 0.30, 0.03, 0.014, 17)


def test_a_surrogate_that_helps_is_found(tmp_path):
    r = analyse(*_lot(tmp_path, surrogate_edge=0.06), log=quiet)
    assert r["reading3_useful"] is True and r["reading3_wins"] == 24
    assert any("LE SURROGATE APPORTE" in v for v in verdict(r))


def test_a_surrogate_that_does_not_help_is_not_called_useful(tmp_path):
    r = analyse(*_lot(tmp_path, surrogate_edge=0.0), log=quiet)
    assert r["reading3_useful"] is False
    assert any("N'EST PAS ETABLI" in v for v in verdict(r))


def test_a_small_unanimous_edge_is_not_enough(tmp_path):
    """Unanime mais sous l'ecart entre rivaux : pas une victoire."""
    r = analyse(*_lot(tmp_path, surrogate_edge=0.005), log=quiet)
    assert r["reading3_wins"] == 24 and r["reading3_mean"] < RIVAL_GAP
    assert r["reading3_useful"] is False


def test_a_big_edge_on_too_few_epochs_is_not_enough(tmp_path):
    """Moyenne > seuil mais 16/24 : sous les 17 qui donnent p < 0,05."""
    r = analyse(*_lot(tmp_path, surrogate_edge=0.06, edge_wins=16), log=quiet)
    assert r["reading3_wins"] == 16
    assert r["reading3_useful"] is False


def test_an_inflated_prediction_is_called_invalid(tmp_path):
    r = analyse(*_lot(tmp_path, given_gap=0.05), log=quiet)
    assert r["reading2_invalid"] is True
    assert any("INVALIDE" in v for v in verdict(r))


def test_an_honest_prediction_is_not(tmp_path):
    r = analyse(*_lot(tmp_path, given_gap=0.005), log=quiet)
    assert r["reading2_invalid"] is False


def test_the_field_position_has_three_states(tmp_path):
    states = {}
    for name, gap in (("competitif", -0.002), ("marginal", -0.025), ("non competitif", -0.15)):
        d = tmp_path / name.replace(" ", "_")
        d.mkdir()
        states[name] = analyse(*_lot(d, field_gap=gap), log=quiet)["reading4_state"]
    assert states == {"competitif": "competitif", "marginal": "marginal",
                      "non competitif": "non competitif"}


def test_one_extreme_point_inflates_rho_and_the_verdict_does_not_follow(tmp_path):
    """Le cas de 26685 : une valeur predite tres basse, concordante, gonfle le rho.

    Mesure a part (simulation, n = 24, aucune correlation par ailleurs) : +0,12 en
    moyenne, jusqu'a +0,20. Ici les 23 autres points ne sont PAS correles ; le
    verdict doit porter sur le rho sans le point extreme, et dire « ne classe pas ».
    """
    rng = np.random.default_rng(3)
    rows, scores = [], []
    for i, e in enumerate(EPOCHS):
        seq = f"G{e}" + "A" * 90
        pred, meas = ((0.49, 0.20) if i == 0
                      else (0.78 + 0.03 * rng.random(), 0.74 + 0.03 * rng.random()))
        rows.append(dict(sequence=seq, arm="top1_given", epoch=e, predicted_iiptm=pred,
                         layer1="ok", field_med=0.8, field_best=0.83))
        scores.append(dict(sequence=seq, design_iiptm=meas))
    pd.DataFrame(rows).to_csv(tmp_path / "b.csv", index=False)
    pd.DataFrame(scores).to_csv(tmp_path / "s.csv", index=False)
    r = analyse(str(tmp_path / "s.csv"), str(tmp_path / "b.csv"), log=quiet)
    assert r["reading1_rho_all"] > r["reading1_rho"] + 0.05      # le point extreme gonfle
    assert r["reading1_state"] == "ne classe pas"                # le verdict ne s'y laisse pas prendre


def test_a_surrogate_that_ranks_is_called_so(tmp_path):
    r = analyse(*_lot(tmp_path, rho_planted=True), log=quiet)
    assert r["reading1_state"] == "classe" and r["reading1_rho"] > RHO_RANKS


def test_the_price_of_the_gate_is_established_only_when_it_is_large_and_significant(tmp_path):
    big = analyse(*_lot(tmp_path, illegal_boost=0.08), log=quiet)
    assert big["reading5_costs"] is True and big["reading5_illegal"] > big["reading5_legal"]
    d = tmp_path / "free"
    d.mkdir()
    free = analyse(*_lot(d, illegal_boost=-0.08), log=quiet)
    assert free["reading5_costs"] is False


def test_the_price_of_the_gate_is_not_called_on_noise(tmp_path):
    """Le defaut de la premiere redaction : 6 contre 18, aucun signal, et pourtant « cout »."""
    wrong = 0
    for seed in range(40):
        rng = np.random.default_rng(seed)
        rows, scores = [], []
        for i, e in enumerate(EPOCHS):
            seq = f"N{seed}x{e}" + "A" * 90
            rows.append(dict(sequence=seq, arm="top1_given", epoch=e, predicted_iiptm=0.8,
                             layer1="V < 82" if i < 6 else "ok", field_med=0.8, field_best=0.83))
            scores.append(dict(sequence=seq, design_iiptm=0.75 + 0.04 * rng.standard_normal()))
        d = tmp_path / f"n{seed}"
        d.mkdir()
        pd.DataFrame(rows).to_csv(d / "b.csv", index=False)
        pd.DataFrame(scores).to_csv(d / "s.csv", index=False)
        wrong += analyse(str(d / "s.csv"), str(d / "b.csv"), log=quiet)["reading5_costs"]
    assert wrong <= 6          # ~10 % attendu sous l'hypothese nulle, jamais la moitie


def test_the_field_table_is_read_from_findings_96():
    t = field_table()
    assert len(t) >= 20 and {"epoch", "allowed_v", "cdr3_length", "field_best", "field_med"} <= set(t.columns)
    assert (t["field_best"] > t["field_med"]).all()
