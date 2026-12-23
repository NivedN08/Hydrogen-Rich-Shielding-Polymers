import numpy as np
import pandas as pd
import pytest
from rdkit import Chem

from polyshield import candidates, config, genetic, polymer, scoring


def table(rows):
    """rows: (smiles, hydrogen, Tg, spread)"""
    t = pd.DataFrame(rows, columns=["smiles", "hydrogen_mass_fraction", "tg_steering_c", "tg_steering_spread_c"])
    t["nearest_measured"], t["not_feasible"] = 0.5, pd.Series(np.nan, index=t.index, dtype=object)
    t["identity"] = [candidates.identity(s) if isinstance(s, str) else None for s in t.smiles]
    return t


def test_cautious_tg_is_the_low_end_of_the_90_percent_range():
    assert config.load()["loop"]["error_bar"] == 0.90
    assert scoring.cautious_tg(200.0, 10.0, wider=1.0) == pytest.approx(200 - 16.45, abs=0.01)
    assert scoring.cautious_tg(200.0, 10.0) == pytest.approx(200 - 16.45 * scoring.widening(), abs=0.01)


def test_a_sure_polymer_beats_a_higher_but_unsure_one():
    t = table([("*CC(*)C", 0.10, 220.0, 60.0), ("*CC(*)c1ccccc1", 0.10, 200.0, 20.0)])
    assert scoring.choose(t, 1).smiles.tolist() == ["*CC(*)c1ccccc1"]


def test_only_usable_hydrogen_rich_unmeasured_polymers_are_chosen():
    t = table([("*CC(*)C", 0.0799, 300.0, 10.0), (None, np.nan, np.nan, np.nan), ("*CC*", 0.14, 250.0, 10.0),
               ("*CC(*)c1ccccc1", 0.08, 100.0, 10.0)])
    assert scoring.choose(t, 5, measured={candidates.identity("*CC*")}).smiles.tolist() == ["*CC(*)c1ccccc1"]


def test_unfamiliar_or_infeasible_polymers_are_not_chosen():
    t = table([("*CC(*)C", 0.10, 220.0, 10.0), ("*CC(*)c1ccccc1", 0.10, 210.0, 10.0), ("*c1ccc(*)cc1", 0.10, 90.0, 10.0)])
    t.loc[0, "nearest_measured"] = config.load()["tg_model"]["unfamiliar_similarity"] - 0.01
    t.loc[1, "not_feasible"] = "high SA score"
    assert scoring.choose(t, 5).smiles.tolist() == ["*c1ccc(*)cc1"]


def test_repeats_and_near_copies_are_chosen_once():
    t = table([("*CCCCCCCCO*", 0.12, 100.0, 10.0), ("*OCCCCCCCC*", 0.12, 100.0, 10.0),
               ("*CCCCCCCCCO*", 0.12, 90.0, 10.0), ("*c1ccc(*)cc1", 0.09, 50.0, 10.0)])
    assert scoring.choose(t, 5).smiles.tolist() == ["*CCCCCCCCO*", "*c1ccc(*)cc1"]


def test_children_of_two_polymers_are_linear_units():
    rng, a, b = np.random.default_rng(0), "*CC(*)c1ccc(OC)cc1", "*Nc1ccc(C(C)(C)CNC(*)=O)cc1"
    made = [genetic.cross(a, b, rng) for _ in range(60)]
    assert all(polymer.ends(Chem.MolFromSmiles(s)) for s in made)
    assert len(set(made)) > 10


def test_small_changes_mostly_give_usable_polymers():
    rng = np.random.default_rng(0)
    made = [genetic.mutate("*Nc1ccc(C(C)(C)CNC(*)=O)cc1", rng) for _ in range(200)]
    usable = [s for s in made if candidates.inspect(s)[0]]
    assert len(made) == 200 and len(usable) > 140 and len(set(usable)) > 40


def test_every_child_is_counted_and_repeats_with_the_seed():
    parents = ["*CC(*)C", "*CC(*)c1ccccc1", "*OCC*"]
    made = genetic.children(parents, 50, np.random.default_rng(3))
    assert len(made) == 50 and made == genetic.children(parents, 50, np.random.default_rng(3))


def test_learning_makes_the_chosen_polymers_more_likely():
    import torch

    from polyshield import loop, tokens
    from polyshield.generator import Generator
    torch.manual_seed(0)
    smiles = ["*CC(*)C", "*CC(*)c1ccccc1", "*OCC*", "*CC(*)C#N", "*NCC(*)=O"]
    model = Generator(tokens.Vocabulary.from_smiles(smiles), [0.07, 60.0], [0.02, 80.0])
    rows = pd.DataFrame({"smiles": smiles, "hydrogen_mass_fraction": 0.1, "tg_steering_c": 100.0})
    chosen, rest = rows.iloc[:2], rows.iloc[2:]

    def likely(asked):
        data = loop.Data(chosen.assign(hydrogen_mass_fraction=loop.request()[0], tg_steering_c=loop.request()[1]),
                         model.vocabulary, "cpu")
        numbers, labels = data.take(np.arange(2))
        with torch.no_grad():
            return model.eval().loss(numbers, labels, torch.full((2,), not asked)).item()

    for asked in (True, False):
        before = likely(asked)
        loop.learn(model, chosen, rest, asked, [0, 2])
        assert likely(asked) < before


def test_the_search_never_loads_the_judge():
    code = (config.ROOT / "src" / "polyshield" / "loop.py").read_text()
    assert 'load_model("judge")' not in code and "judge_only" not in code and "tg_judge" not in code
