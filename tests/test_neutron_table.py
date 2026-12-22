"""Catch typing errors in the table copied from ORNL-1843 (1955), Table 2, page 22."""

import pandas as pd
import pytest
from rdkit import Chem

from polyshield import config

TABLE = pd.read_csv(config.ROOT / "src/polyshield/data/neutron_removal_ornl1843.csv").set_index("symbol")


@pytest.mark.parametrize("symbol", TABLE.index)
def test_both_columns_describe_the_same_measurement(symbol):
    row = TABLE.loc[symbol]
    atoms_per_gram = 0.6022 / Chem.GetPeriodicTable().GetAtomicWeight(symbol)
    assert row.cm2_per_g == pytest.approx(row.barns * atoms_per_gram, rel=0.03)  # nickel is 2% off in print
    assert row.cm2_per_g_error / row.cm2_per_g == pytest.approx(row.barns_error / row.barns, rel=0.15)


@pytest.mark.parametrize("formula, measured, error", [
    ({"C": 1, "H": 2}, 2.84, 0.11),       # oil, Table 3
    ({"C": 30, "H": 62}, 80.5, 5.2),      # paraffin, Table 3
    ({"C": 7, "F": 16}, 26.3, 0.8),       # perfluoroheptane, Table 3
])
def test_adding_elements_reproduces_measured_compounds(formula, measured, error):
    total = sum(n * TABLE.barns[s] for s, n in formula.items())
    own_error = sum((n * TABLE.barns_error[s]) ** 2 for s, n in formula.items()) ** 0.5
    assert abs(total - measured) < 2 * (error ** 2 + own_error ** 2) ** 0.5
