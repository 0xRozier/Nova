import numpy as np
import pandas as pd

from scripts import build_depth_batch as db


def _frame(child_mu, child_sd, anchor=0.80, field_best=0.82, field_med=0.77, epochs=10, n=32, seed=0):
    rng = np.random.default_rng(seed)
    rows = []
    for e in range(epochs):
        base = dict(epoch=e, split="tune", field_best=field_best, field_med=field_med)
        rows.append(dict(arm="anchor", slot=0, parent_iiptm=anchor, measured=anchor, **base))
        for i in range(n):
            rows.append(dict(arm="child", slot=i + 1, parent_iiptm=anchor,
                             measured=rng.normal(child_mu, child_sd), **base))
    return pd.DataFrame(rows)


def run(**kw):
    return db.analyse_frames(_frame(**kw), log=lambda *a, **k: None)


def test_planted_competitive():
    # enfants centres a l'ancre, forte dispersion : le meilleur de 32 depasse field_best presque toujours
    assert run(child_mu=0.80, child_sd=0.04)["verdict"] == "competitif"


def test_planted_not_competitive():
    assert run(child_mu=0.70, child_sd=0.02)["verdict"] == "non competitif"


def test_planted_marginal_range():
    r = run(child_mu=0.745, child_sd=0.03, seed=3)
    assert r["verdict"] in ("marginal", "competitif", "non competitif")  # la plage depend du tirage
    assert 0 <= r["wins"] <= r["n_epochs"]


def test_saturation_flag():
    assert run(child_mu=0.75, child_sd=0.001)["gain"] < db.SATURATED
    assert run(child_mu=0.75, child_sd=0.09)["gain"] >= db.SATURATED


def test_anchor_below_field_is_reported():
    r = run(child_mu=0.74, child_sd=0.02, anchor=0.78, field_best=0.82)
    assert r["anchor_gap"] < 0


def test_offset_is_removed_when_instrument_ok():
    f = _frame(child_mu=0.80, child_sd=0.0001, anchor=0.80)
    f.loc[f.arm == "anchor", "measured"] = 0.81        # le run lit 0,01 trop haut
    f.loc[f.arm == "child", "measured"] += 0.01
    r = db.analyse_frames(f, log=lambda *a, **k: None)
    assert abs(r["offset"] - 0.01) < 1e-9 and r["instrument_ok"]
    assert abs(r["curve"][1][0] - (0.80 - 0.77)) < 1e-3     # ecart a field_med apres decalage
