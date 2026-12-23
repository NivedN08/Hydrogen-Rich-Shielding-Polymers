import numpy as np
import pandas as pd
import pytest
import torch

from polyshield import candidates, tokens
from polyshield.generator import Generator, load, save
from polyshield.train_generator import batches

POLYMERS = ["*CC*", "*CC(*)c1ccccc1", "*O[Si](*)(C)C", "*CC(*)Cl", "*c1ccc(Br)c(*)c1"]


@pytest.fixture(scope="module")
def model():
    torch.manual_seed(0)
    vocabulary = tokens.Vocabulary.from_smiles(POLYMERS)
    return Generator(vocabulary, [0.07, 70.0], [0.025, 75.0]).eval()


def test_atoms_stay_whole():
    assert tokens.split("*[Si]ClBrC%10") == ["*", "[Si]", "Cl", "Br", "C", "%10"]


@pytest.mark.parametrize("smiles", POLYMERS)
def test_encode_then_decode_gives_the_same_string(model, smiles):
    assert model.vocabulary.decode(model.vocabulary.encode(smiles)) == smiles


def test_unfinished_string_is_none(model):
    assert model.vocabulary.decode(model.vocabulary.encode("*CC*")[:-1]) is None


@pytest.mark.parametrize("smiles, reason", [
    ("*CC(", "unreadable"), (None, "unreadable"), ("", "unreadable"), ("CC*", "not a linear repeat unit"),
    ("*CC(*)C*", "not a linear repeat unit"), ("*=CC*", "not a linear repeat unit"),
    ("*CC(*)C[N+](C)(C)C", "net charge"), ("*C[C](*)C", "unpaired electrons"),
    ("*C([2H])C*", "isotope label"), ("*C[U]C*", "element not covered")])
def test_unusable_strings_are_caught(smiles, reason):
    assert candidates.inspect(smiles) == (None, reason)


def test_same_polymer_has_one_identity():
    assert candidates.identity("*CC(*)C") == candidates.identity("*C(C)C*")
    assert candidates.identity("*CC(*)C") != candidates.identity("*CC(*)CC")


def test_later_symbols_do_not_change_earlier_scores(model):
    a = torch.tensor([model.vocabulary.encode("*CC(*)c1ccccc1")])
    b = a.clone()
    b[0, 6:] = model.vocabulary.index["C"]
    labels, hidden = torch.tensor([[0.08, 200.0]]), torch.tensor([False])
    assert torch.allclose(model(a, labels, hidden)[0, :6], model(b, labels, hidden)[0, :6], atol=1e-5)


def test_step_by_step_scores_match_full_pass(model):
    """Sampling keeps earlier results in memory. That must not change the answer."""
    row = torch.tensor([model.vocabulary.encode("*CC(*)Cl")])
    labels, hidden = torch.tensor([[0.08, 200.0]]), torch.tensor([False])
    full = model(row, labels, hidden)
    x = torch.cat([model._first(labels, hidden), model.symbol(row[:, :1])], 1) + model.place.weight[:2]
    past = [None] * len(model.blocks)
    for i in range(row.shape[1]):
        for j, block in enumerate(model.blocks):
            x, past[j] = block(x, past[j])
        assert torch.allclose(model._score(x[:, -1]), full[:, i], atol=1e-4)
        if i + 1 < row.shape[1]:
            x = model.symbol(row[:, i + 1:i + 2]) + model.place.weight[i + 2]


def test_request_matters_only_when_shown(model):
    row = torch.tensor([model.vocabulary.encode("*CC*")])
    low, high = torch.tensor([[0.02, 0.0]]), torch.tensor([[0.12, 300.0]])
    shown, hidden = torch.tensor([False]), torch.tensor([True])
    assert torch.equal(model(row, low, hidden), model(row, high, hidden))
    assert not torch.allclose(model(row, low, shown), model(row, high, shown))


def test_sampling_keeps_every_string_and_repeats_with_the_seed(model):
    a = model.sample(23, seed=5, batch=10)
    assert len(a) == 23 and a == model.sample(23, seed=5, batch=10) and a != model.sample(23, seed=6, batch=10)


def test_batches_use_every_polymer_once():
    lengths = np.random.default_rng(0).integers(5, 90, size=1003)
    made = batches(lengths, 64, np.random.default_rng(1))
    assert sorted(np.concatenate(made)) == list(range(1003))


def test_saved_model_writes_the_same_strings(model, tmp_path):
    save(model, tmp_path / "m.pt")
    again, _ = load(tmp_path / "m.pt", "cpu")
    assert again.sample(8, (0.09, 230.0), seed=1) == model.sample(8, (0.09, 230.0), seed=1)


@pytest.mark.data
def test_no_polymer_is_in_both_training_and_validation():
    from polyshield.label_pi1m import folders
    from polyshield.train_generator import load_polymers
    if not (folders()[0] / "000.csv").exists():
        pytest.skip("PI1M is not labelled yet")
    train, valid, vocabulary = load_polymers(1)
    assert len(valid) > 1000 and not set(train.identity) & set(valid.identity)
    assert not [c for c in train if "judge" in c]


def test_failures_and_repeats_stay_in_the_count():
    from polyshield.evaluate_generator import summarise
    table = pd.DataFrame({
        "smiles": ["*CC*", "*CC*", None, "*CC(*)C", None], "identity": ["a", "a", None, "b", None],
        "problem": ["", "", "unreadable", "", "net charge"],
        "hydrogen_mass_fraction": [0.14, 0.14, np.nan, 0.09, np.nan],
        "tg_steering_c": [-50.0, -50.0, np.nan, 210.0, np.nan],
        "tg_steering_spread_c": 10.0, "nearest_measured": [0.9, 0.9, np.nan, 0.2, np.nan]})
    goal = {"hydrogen_mass_fraction_min": 0.08, "tg_min_c": 200.0}
    out = summarise(table, {"a"}, None, goal)
    assert (out["strings_written"], out["usable"], out["unique"], out["new"]) == (5, 3, 2, 1)
    assert out["usable_share"] == 0.6 and out["unique_share"] == 0.4 and out["new_share"] == 0.2
    hits = out["meeting_goal_by_steering_model"]
    assert (hits["polymers"], hits["new"], hits["groups"], hits["unfamiliar"]) == (1, 1, 1, 1)
    assert hits["whole_90_percent_range_passes"] == 0        # 210 °C with a range of +-16 °C reaches below 200
    assert hits["median_90_percent_range_c"] == pytest.approx(32.9, abs=0.1)
    assert out["median_similarity_to_measured"] == pytest.approx(0.55)


def test_known_polymers_are_found_wherever_the_unit_is_cut():
    from multiprocessing.pool import ThreadPool

    from polyshield.evaluate_generator import _identity, already_in
    existing = ["*CC(C)O*", "*CCCCCC*", "*CC(*)c1ccccc1", "not a polymer"]        # the second is polyethylene
    with ThreadPool(1) as pool:
        known = already_in(existing, ["*OCC(*)C", "*CC*", "*CC(*)C#N"], pool)
    assert _identity("*OCC(*)C") in known and _identity("*CC*") in known
    assert _identity("*CC(*)C#N") not in known


def test_near_copies_are_one_group():
    from polyshield.evaluate_generator import groups
    assert groups(["*CCCCCCCC*", "*CCCCCCCCC*", "*c1ccc(*)cc1"]) == 2
