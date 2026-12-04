import itertools

import numpy as np
import pandas as pd

from scripts import build_shadow_batch as sb


def test_expected_max_is_exact():
    v = [0.1, 0.4, 0.5, 0.9]
    for n in (1, 2, 3, 4):
        brute = np.mean([max(c) for c in itertools.combinations(v, n)])
        assert abs(sb.expected_max(v, n) - brute) < 1e-12
    assert sb.expected_max(v, 10) == 0.9


def test_split_alternates_and_is_fixed():
    s = sb.split_of([26670, 26663, 26664, 26665])
    assert [s[e] for e in (26663, 26664, 26665, 26670)] == ["tune", "test", "tune", "test"]


def _planted(mu, sigma, field_best, field_med, epochs=10, n=16, seed=0):
    rng = np.random.default_rng(seed)
    rows, scores = [], []
    for e in range(epochs):
        for i in range(n):
            seq = f"S{e}_{i}"
            rows.append(dict(sequence=seq, arm="candidate", epoch=e, slot=i, predicted_iiptm=0.5,
                             split="tune" if e % 2 == 0 else "test", cdr3_length=14,
                             field_best=field_best, field_med=field_med, validator_iiptm=np.nan))
            scores.append(dict(sequence=seq, design_iiptm=rng.normal(mu, sigma)))
    return pd.DataFrame(rows), pd.DataFrame(scores)


def run(tmp_path, **kw):
    b, s = _planted(**kw)
    b.to_csv(tmp_path / "b.csv", index=False)
    s.to_csv(tmp_path / "s.csv", index=False)
    return sb.analyse(str(tmp_path / "s.csv"), str(tmp_path / "b.csv"), log=lambda *a, **k: None)


def test_planted_competitive(tmp_path):
    # candidats centres a 0,75 (sigma 0,05), meilleur du champ 0,78 : best-of-16 le depasse presque toujours
    assert run(tmp_path, mu=0.75, sigma=0.05, field_best=0.78, field_med=0.72)["verdict"] == "competitif"


def test_planted_not_competitive(tmp_path):
    assert run(tmp_path, mu=0.60, sigma=0.03, field_best=0.82, field_med=0.76)["verdict"] == "non competitif"


def test_saturation_when_no_spread(tmp_path):
    r = run(tmp_path, mu=0.70, sigma=0.001, field_best=0.80, field_med=0.75)
    assert r["gain_half_to_N"] < sb.SATURATED


def test_depth_pays_when_spread(tmp_path):
    r = run(tmp_path, mu=0.70, sigma=0.08, field_best=0.80, field_med=0.75)
    assert r["gain_half_to_N"] >= sb.SATURATED
