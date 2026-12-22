import numpy as np
import pytest
from test_polymer import DIFFERENT, SAME

from polyshield import features, splits


@pytest.mark.parametrize("one, other", SAME)
def test_features_do_not_depend_on_how_the_unit_is_written(one, other):
    a, b = features.table([one, other])
    assert np.allclose(a, b, atol=1e-5)
    assert features.ring_set(one) == features.ring_set(other)


@pytest.mark.parametrize("one, other", DIFFERENT)
def test_different_polymers_have_different_features(one, other):
    a, b = features.table([one, other])
    assert not np.allclose(a, b, atol=1e-3)


def named(smiles):
    return dict(zip(features.CHAIN_NAMES, features.chain_values(smiles)))


def test_chain_values_by_hand():
    pe = named("*CC*")
    assert pe["hydrogen_mass_fraction"] == pytest.approx(0.1437, abs=1e-4)
    assert pe["main_chain_fraction"] == 1 and pe["main_chain_flexible_bonds"] == 1
    ps = named("*CC(*)c1ccccc1")
    assert ps["main_chain_fraction"] == pytest.approx(2 / 8)
    assert ps["main_chain_flexible_bonds"] == pytest.approx(2 / 8)
    assert ps["side_chain_flexible_bonds"] == pytest.approx(1 / 8)
    peo = named("*c1ccc(O*)cc1")
    assert peo["main_chain_fraction"] == 1 and peo["main_chain_ring_fraction"] == pytest.approx(6 / 7)
    nylon6 = named("*CCCCCC(=O)N*")
    assert nylon6["amide_fraction"] == nylon6["donor_fraction"] == pytest.approx(1 / 8)


def test_ring_sets():
    assert features.ring_set("*CC*") == ""
    assert features.ring_set("*CC(*)c1ccccc1") == features.ring_set("*Oc1ccc(*)cc1") == "c1ccccc1"
    assert features.ring_set("*C1C2CCC(C2)C1*") != features.ring_set("*C1CCC(*)CC1")


def test_unusable_units_give_blank_rows():
    assert np.isnan(features.table(["*CC", "not a polymer"])).all()


CLASSES = ["Polyesters", "Polyesters, Polyethers", "Polyethers", None, "Polyolefins"] * 8
RINGS = ["a", "b", "a", "", "c", "d", "e", "b"] * 5


def test_random_and_ring_splits_test_every_polymer_once():
    for parts in (splits.random(40, 5, 0), splits.rings(RINGS, 5, 0)):
        tested = np.concatenate([test for _, train, test in parts if not set(train) & set(test)])
        assert sorted(tested) == list(range(40))


def test_ring_split_never_shares_a_ring_set():
    for _, train, test in splits.rings(RINGS, 5, 1):
        assert not {RINGS[i] for i in train} & {RINGS[i] for i in test}


def test_family_split_removes_every_member_and_unknowns():
    for name, train, test in splits.family(CLASSES):
        assert all(name in splits.labels(CLASSES[i]) for i in test)
        assert all(CLASSES[i] and name not in splits.labels(CLASSES[i]) for i in train)


def test_clusters_follow_links():
    s = np.eye(4)
    s[0, 1] = s[1, 0] = s[1, 2] = s[2, 1] = 0.7
    found = splits.clusters(s, 0.6)
    assert found[0] == found[1] == found[2] != found[3]


def test_halves_keep_relatives_together_and_share_out_goal_polymers():
    rng = np.random.default_rng(0)
    s = rng.random((60, 60)) * 0.6
    for i in range(0, 60, 3):
        s[i:i + 3, i:i + 3] = 0.9
    s = np.maximum(s, s.T)
    passes = np.arange(60) < 12                      # four groups of three
    first = splits.halves(s, 0.7, passes)
    assert s[np.ix_(first, ~first)].max() < 0.7
    assert passes[first].sum() == passes[~first].sum() == 6
    assert 27 <= first.sum() <= 33
