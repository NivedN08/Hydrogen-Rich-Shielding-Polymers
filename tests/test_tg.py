import numpy as np
import pandas as pd
import pytest

from polyshield import compare_tg, features, tg

FAMILY = [f"*{'C' * n}{side}*" for n in range(1, 9)
          for side in ("", "O", "C(=O)O", "C(C)", "c1ccc(cc1)", "C(=O)N", "S", "C(F)(F)")]


@pytest.fixture(scope="module")
def x():
    return features.table(FAMILY)


def test_similarity(x):
    s = tg.similarity(x, x)
    assert np.allclose(s.diagonal(), 1) and np.allclose(s, s.T, atol=1e-6)
    assert s.min() >= 0 and s.max() <= 1 + 1e-6
    f = x[:, tg.CHAIN:]
    by_hand = [[np.minimum(a, b).sum() / np.maximum(a, b).sum() for b in f] for a in f]
    assert np.allclose(s, by_hand, atol=1e-5)


def test_gaussian_process_matches_a_ready_made_similarity(x):
    y = 300 * x[:, 0] + np.arange(len(x)) % 3
    s = tg.similarity(x, x)
    train, test = np.arange(48), np.arange(48, 64)
    one = tg.GaussianProcess().fit(x[train], y[train]).predict(x[test])
    two = tg.GaussianProcess().fit(x[train], y[train], s[np.ix_(train, train)]).predict(
        x[test], s[np.ix_(test, train)])
    assert np.allclose(one, two, atol=0.01)


def test_error_bars_are_right_when_the_noise_is_known():
    rng = np.random.default_rng(0)
    x = np.abs(rng.normal(size=(500, tg.CHAIN + 30))).astype(np.float32)
    y = 40 * x[:, 0] - 25 * x[:, 1] + rng.normal(0, 10, 500)
    model = tg.GaussianProcess().fit(x[:350], y[:350])
    mean, spread = model.predict(x[350:], spread=True)
    assert 0.80 <= (abs(mean - y[350:]) <= 1.645 * spread).mean() <= 0.98
    assert 8 < np.median(spread) < 16


def test_error_bar_grows_away_from_the_training_data(x):
    y = 300 * x[:, 0]
    model = tg.GaussianProcess().fit(x[:40], y[:40])
    _, near = model.predict(x[:5], spread=True)
    _, far = model.predict(features.table(["*[Si](C)(C)O*", "*N=P(Cl)(Cl)*"]), spread=True)
    assert far.min() > near.max()


def test_scores_by_hand():
    rows = pd.DataFrame({"measured": [100.0, 220, 210, 90], "predicted": [110.0, 190, 230, 205],
                         "hydrogen": [0.05, 0.09, 0.09, 0.09]})
    e = compare_tg.errors(rows)
    assert e["mae"] == pytest.approx((10 + 30 + 20 + 115) / 4)
    assert e["bias"] == pytest.approx((10 - 30 + 20 + 115) / 4)
    h = compare_tg.finding_hits(rows, {"hydrogen_mass_fraction_min": 0.08, "tg_min_c": 200})
    assert (h["hydrogen_rich"], h["passing"], h["predicted_to_pass"], h["correct"]) == (3, 2, 2, 1)
    assert h["passing_bias"] == pytest.approx(-5)


def test_goal_predictions_count_each_polymer_once():
    rows = pd.DataFrame({
        "split": ["random"] * 4 + ["rings", "family"], "row": [1, 1, 2, 3, 1, 4],
        "measured": [150.0, 150.0, 220.0, 250.0, 150.0, 90.0], "predicted": [210.0, 230.0, 205.0, 190.0, 180.0, 300.0],
        "nearest": [0.2, 0.2, 0.6, 0.6, 0.2, 0.1], "hydrogen": [0.1, 0.1, 0.1, 0.1, 0.1, 0.05]})
    out = compare_tg.goal_predictions(rows)
    assert out["unfamiliar"]["random"] == {"predicted_to_pass": 1, "correct": 0}
    assert out["familiar"]["random"] == {"predicted_to_pass": 1, "correct": 1}
    assert out["unfamiliar"]["rings"]["predicted_to_pass"] == out["unfamiliar"]["family"]["predicted_to_pass"] == 0


def test_widening_restores_the_promised_coverage():
    rng = np.random.default_rng(1)
    n = 6000
    rows = pd.DataFrame({
        "split": np.repeat(["random", "rings", "family"], n // 3), "part": np.tile(list("abcd"), n // 4),
        "measured": 0.0, "predicted": rng.normal(0, 20, n), "spread": 10.0,   # bars half as wide as they should be
        "nearest": rng.random(n), "hydrogen": 0.1, "row": np.arange(n)})
    bars = compare_tg.error_bars(rows)
    assert bars["family"]["coverage"]["90%"] < 0.65
    assert bars["widening"] == pytest.approx(2, abs=0.1)
    assert bars["family_after_widening"]["90%"] == pytest.approx(0.90, abs=0.02)
