import numpy as np
import pandas as pd

from scripts import build_evolution_batch as ev


def _frames(gen1_delta, sel_gain, rnd_gain, lineages=9, seed=0, noise=0.02):
    """Reponses plantees : enfants gen1 a parent+gen1_delta ; petits-enfants du meilleur a
    parent_remesure+sel_gain, ceux du temoin a parent_remesure+rnd_gain."""
    rng = np.random.default_rng(seed)
    g1, g2 = [], []
    for l in range(lineages):
        p = 0.80
        g1.append(dict(arm="parent", lineage=l, archive_iiptm=p, measured=p + rng.normal(0, .005)))
        for _ in range(5):
            g1.append(dict(arm="child", lineage=l, archive_iiptm=np.nan,
                           measured=p + gen1_delta + rng.normal(0, noise)))
        m1 = 0.78
        for kind, gain in (("sel", sel_gain), ("rnd", rnd_gain)):
            pr = 0.78 + rng.normal(0, .005)
            g2.append(dict(arm=f"{kind}_parent", lineage=l, m1=m1, measured=pr))
            for _ in range(3):
                g2.append(dict(arm=f"{kind}_child", lineage=l, m1=np.nan,
                               measured=pr + gain + rng.normal(0, noise)))
    return pd.DataFrame(g1), pd.DataFrame(g2)


def run(**kw):
    g1, g2 = _frames(**kw)
    return ev.analyse_frames(g1, g2, log=lambda *a, **k: None)


def test_planted_climb():
    r = run(gen1_delta=-0.04, sel_gain=0.03, rnd_gain=-0.03)
    assert r["verdict"] == "MONTE" and r["helps"]


def test_planted_hold_without_selection_effect():
    r = run(gen1_delta=-0.04, sel_gain=-0.01, rnd_gain=-0.01)
    assert r["verdict"] == "TIENT" and not r["helps"]


def test_planted_degrade():
    r = run(gen1_delta=-0.04, sel_gain=-0.08, rnd_gain=-0.08)
    assert r["verdict"] == "DEGRADE"


def test_gen1_reproduction_flag():
    g1, _ = _frames(gen1_delta=-0.04, sel_gain=0, rnd_gain=0)
    assert ev.analyse_frames(g1, None, log=lambda *a, **k: None)["gen1_median"] < -0.02
    g1, _ = _frames(gen1_delta=-0.2, sel_gain=0, rnd_gain=0)
    assert ev.analyse_frames(g1, None, log=lambda *a, **k: None)["gen1_median"] < -0.08


def test_choose_is_deterministic_and_excludes_collapsed():
    g1 = pd.DataFrame([dict(sequence=f"s{i}", arm="child", lineage=0, v_gene="IGHV3-23") for i in range(5)])
    sc = pd.DataFrame(dict(sequence=[f"s{i}" for i in range(5)], design_iiptm=[0.2, 0.7, 0.75, 0.72, 0.74]))
    a, b = ev.choose(g1, sc), ev.choose(g1, sc)
    assert a.equals(b) and a.loc[0, "sel"] == "s2" and a.loc[0, "rnd"] not in ("s0", "s2")
