from polyshield import config


def test_settings_that_v1_contradicted_have_one_value():
    c = config.load()
    assert c["loop"]["rounds"] == 10
    assert c["diversity"]["butina_distance_cutoff"] == 0.4
    assert len(c["descriptors_v1"]) == len(set(c["descriptors_v1"])) == 17


def test_every_arm_gets_the_same_budget():
    loop = config.load()["loop"]
    assert loop["rounds"] * loop["samples_per_round"] == 20_000
    assert len(loop["arms"]) == len(set(loop["arms"])) == 6
