import math

import pandas as pd
import pytest
import xraylib
from rdkit import Chem

from polyshield import config, shielding

PE, PS, PMMA = "*CC*", "*CC(*)c1ccccc1", "*CC(*)(C)C(=O)OC"
PET, PTFE = "*OCCOC(=O)c1ccc(cc1)C(*)=O", "*C(F)(F)C(*)(F)F"
PEEK = "*Oc1ccc(cc1)Oc1ccc(cc1)C(=O)c1ccc(*)cc1"

# NIST "X-Ray Mass Attenuation Coefficients", compound tables: 60 keV, 100 keV, 1.25 MeV.
NIST_POLYMERS = {
    PE: (0.1970, 0.1719, 0.06495),
    PS: (0.1870, 0.1624, 0.06123),
    PMMA: (0.1924, 0.1641, 0.06143),
    PET: (0.1868, 0.1586, 0.05927),
    PTFE: (0.1880, 0.1500, 0.05469),
}


@pytest.mark.parametrize("smiles, expected", [(PE, 0.1437), (PS, 0.0774), (PEEK, 0.0420), (PTFE, 0.0)])
def test_hydrogen_mass_fraction(smiles, expected):
    assert shielding.properties(smiles)["hydrogen_mass_fraction"] == pytest.approx(expected, abs=1e-4)


@pytest.mark.parametrize("smiles", NIST_POLYMERS)
def test_mac_matches_published_nist_polymers(smiles):
    got = shielding.properties(smiles)
    for kev, expected in zip((60, 100, 1250), NIST_POLYMERS[smiles]):
        assert got[f"mac_{kev}_kev"] == pytest.approx(expected, rel=0.002)


@pytest.mark.parametrize("kev", [60, 100, 662])
def test_elements_agree_with_an_independent_library(kev):
    table = pd.read_csv(config.ROOT / "src/polyshield/data/nist_xcom.csv", keep_default_na=False)
    for symbol, z, value in zip(table.symbol, table.z, table[f"kev_{kev}"]):
        assert value == pytest.approx(xraylib.CS_Total(int(z), float(kev)), rel=0.02), symbol


def klein_nishina(mev):
    """Compton cross-section of a free electron, in cm2."""
    a = mev / 0.51099895
    r2 = 2.8179403e-13 ** 2
    return 2 * math.pi * r2 * (
        (1 + a) / a ** 2 * (2 * (1 + a) / (1 + 2 * a) - math.log(1 + 2 * a) / a)
        + math.log(1 + 2 * a) / (2 * a) - (1 + 3 * a) / (1 + 2 * a) ** 2)


@pytest.mark.parametrize("symbol", ["H", "C", "N", "O", "F"])
def test_highest_energy_agrees_with_compton_theory(symbol):
    """xraylib stops below 1 MeV, so 1.25 MeV is checked against first principles."""
    pt = Chem.GetPeriodicTable()
    electrons_per_gram = 6.02214076e23 * pt.GetAtomicNumber(symbol) / pt.GetAtomicWeight(symbol)
    value = shielding._elements()[symbol][1][-1]
    assert value == pytest.approx(electrons_per_gram * klein_nishina(1.25), rel=0.005)


@pytest.mark.parametrize("one, other", [
    ("*CC(*)c1ccccc1", "*C(C*)c1ccccc1"),      # same chain, cut at a different bond
    ("*C*", "*CC*"),                            # same chain, longer repeat unit
    ("*CC*", "*C([2H])([2H])C([2H])([2H])*"),   # isotope labels are ignored
])
def test_equivalent_repeat_units_give_the_same_answer(one, other):
    assert shielding.properties(one) == pytest.approx(shielding.properties(other))


def test_aromatic_fraction_counts_heavy_atoms_only():
    assert shielding.properties(PS)["aromatic_atom_fraction"] == pytest.approx(6 / 8)
    assert shielding.properties(PE)["aromatic_atom_fraction"] == 0


def test_unreadable_or_uncovered_input_gives_no_value():
    assert shielding.properties("not a molecule") is None
    assert shielding.properties("**") is None
    assert shielding.properties("*C[U]C*") is None
    t = shielding.table([PE, "bad(", PS])
    assert t.hydrogen_mass_fraction.isna().tolist() == [False, True, False]
