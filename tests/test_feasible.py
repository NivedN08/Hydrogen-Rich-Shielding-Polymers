from collections import Counter

import pytest
from rdkit import Chem

from polyshield import candidates, config, feasible


@pytest.mark.parametrize("a, b", [
    ("*Oc1ccc(C(C)(C)c2ccc(OC(*)=O)cc2)cc1", "*c1ccc(OC(=O)Oc2ccc(C(*)(C)C)cc2)cc1"),
    ("*NCCCCCC(*)=O", "*C(=O)NCCCCC*"), ("*CC(*)c1ccccc1", "*C(c1ccccc1)C*"), ("*CC(C)O*", "*OCC(*)C")])
def test_sa_score_does_not_depend_on_where_the_unit_is_cut(a, b):
    assert feasible.sa_score(a) == pytest.approx(feasible.sa_score(b))


def test_every_cut_is_the_same_polymer():
    smiles = "*Oc1ccc(C(C)(C)c2ccc(OC(*)=O)cc2)cc1"
    made = {candidates.identity(Chem.MolToSmiles(m)) for m in feasible.ways_to_cut(smiles)}
    assert len(feasible.ways_to_cut(smiles)) > 5 and made == {candidates.identity(smiles)}


def test_unseen_parts_are_caught():
    known = [feasible.parts(s) for s in ("*CC(*)c1ccccc1", "*CC(*)C", "*OCC*")]
    ref = {"surroundings": Counter(x for f in known for x in f[1]), "rings": Counter(x for f in known for x in f[2]),
           "sa_limit": 9.0}
    assert feasible.reasons(feasible.parts("*CC(*)c1ccccc1"), ref) == []
    assert feasible.ODD_ATOMS in feasible.reasons(feasible.parts("*OOC*"), ref)
    assert feasible.reasons(feasible.parts("*CC(*)C1CC1"), ref)[:2] == [feasible.ODD_ATOMS, feasible.ODD_RINGS]
    assert feasible.reasons(feasible.parts("*CC(*)C"), {**ref, "sa_limit": 0.5}) == [feasible.TOO_HARD]
    assert feasible.ODD_RINGS in feasible.reasons(feasible.parts("*CC(*)c1ccccc1"), ref, own=1)


@pytest.mark.data
def test_common_plastics_pass_and_a_strained_ring_does_not():
    if not (config.local_dir() / "models" / "feasible.pkl").exists():
        pytest.skip("run python -m polyshield.feasible first")
    for smiles in ("*CC*", "*CC(*)c1ccccc1", "*Oc1ccc(C(C)(C)c2ccc(OC(*)=O)cc2)cc1", "*OCCOC(=O)c1ccc(C(*)=O)cc1"):
        assert feasible.check(smiles)[1] == ""
    assert feasible.check("*C=C1CC2CCC(C#CC(C)(C)CC2)NC(=O)C1*")[1]
