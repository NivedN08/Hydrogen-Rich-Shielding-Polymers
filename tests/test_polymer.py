import pytest

from polyshield import polymer

SAME = [
    ("*CC(*)C", "*C(C)C*"),                                   # cut at a different bond
    ("*C*", "*CC*"),                                          # shorter unit
    ("*CC(*)c1ccccc1", "*C(c1ccccc1)CC(c1ccccc1)C*"),         # doubled unit
    ("*CCO*", "*COC*"),                                       # cut inside the unit
    ("*C=C*", "*=CC=*"),                                      # polyacetylene, cut at either bond
    ("*Oc1ccc(*)cc1", "*c1ccc(O*)cc1"),                       # written backwards
    ("*C1C2CCC(C2)C1*", "*C1C(*)C2CCC1C2"),
]
DIFFERENT = [
    ("*CC(*)C", "*CC*"),
    ("*CCO*", "*CO*"),
    ("*c1ccc(*)cc1", "*c1cccc(*)c1"),                         # para and meta
    ("*C1CCC(*)CC1", "*CCCC(*)CC"),
    ("*CC(*)c1ccccc1", "*CC(*)C1CCCCC1"),
]


@pytest.mark.parametrize("one, other", SAME)
def test_same_polymer_same_key(one, other):
    assert polymer.key(one) == polymer.key(other) is not None


@pytest.mark.parametrize("one, other", DIFFERENT)
def test_different_polymers_have_different_keys(one, other):
    assert polymer.key(one) != polymer.key(other)


def test_middle_unit_has_the_right_atoms():
    mol, middle = polymer.chain("*CC(*)c1ccccc1", 5)
    assert len(middle) == 8
    assert sum(mol.GetAtomWithIdx(i).GetTotalNumHs() for i in middle) == 8


def test_no_artificial_rings():
    mol, _ = polymer.chain("*CC*", 5)
    assert mol.GetRingInfo().NumRings() == 0


@pytest.mark.parametrize("smiles", ["CCO", "*CC", "*CC(*)C*", "bad(", "**"])
def test_non_linear_or_unreadable_units_are_refused(smiles):
    assert polymer.key(smiles) is None
