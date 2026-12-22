import pandas as pd
import pytest

from polyshield import measured


def rows(*items):
    return pd.DataFrame(items, columns=["smiles", "tg_c", "polymer_class", "source"])


def test_one_polymer_written_two_ways_becomes_one_row():
    table, counts = measured.merge(rows(
        ("*CC(*)C", -10.0, "Polyolefins", "polyinfo"),
        ("*C(C)C*", -20.0, None, "bicerano"),
        ("*CC*", -80.0, "Polyolefins", "polyinfo")), 40)
    assert len(table) == 2
    assert table.tg_c[0] == pytest.approx(-15.0)
    assert table.sources[0] == "bicerano+polyinfo"
    assert counts["polymers_reported_more_than_once"] == 1


def test_values_that_disagree_too_much_are_dropped_and_counted():
    table, counts = measured.merge(rows(
        ("*CC(*)C", -10.0, None, "polyinfo"), ("*C(C)C*", 60.0, None, "bicerano")), 40)
    assert table.empty
    assert counts["polymers_dropped_for_disagreement"] == 1


def test_isotopes_and_branched_units_are_dropped_and_counted():
    table, counts = measured.merge(rows(
        ("*C([2H])([2H])C*", 0.0, None, "polyinfo"),
        ("*CC(*)C*", 0.0, None, "polyinfo"),
        ("*CC*", -80.0, None, "polyinfo")), 40)
    assert table.smiles.tolist() == ["*CC*"]
    assert counts["rows_with_isotope_labels_dropped"] == 1
    assert counts["rows_not_linear_dropped"] == 1


@pytest.mark.parametrize("smiles, tg_c, verdict", [
    ("*CCCCCCNC(=O)CCCCC(=O)N*", 50.0, "ok"),        # ordinary nylon value
    ("*CCCCCCNC(=O)CCCCC(=O)N*", 260.0, "drop"),     # its melting point
    ("*CC(*)C(N)=O", 165.0, "ok"),                   # carbon backbone, really this stiff
    ("*C(C)=C(*)CCC", 200.0, "drop"),                # reporting limit
    ("*C(C)=C(*)CCC", 180.0, "ok"),
    ("*CC(*)c1cc[n+](C)cc1", 100.0, "drop"),         # counter-ion missing
    ("*CC(*)C(=O)[O-].[Na+]", 230.0, "ok"),          # counter-ion present
    ("*CC(*)C(=O)Oc1ccc(CCCCCCCCCCCC)cc1", 210.0, "check"),
    ("*C1C2CCC(C2)C1*", 330.0, "ok"),
])
def test_quality_rules(smiles, tg_c, verdict):
    settings = {"implausible_above_c": 150.0, "polyacetylene_reporting_limit_c": 200.0}
    assert measured.quality(smiles, tg_c, settings)[0] == verdict


@pytest.mark.parametrize("smiles, expected", [
    ("*C1C2CCC(C2)C1*", True),                       # addition polynorbornene
    ("*C1CC2CC1C(*)C2CCCC", True),                   # butyl version, cut elsewhere
    ("*/C=C/C1CC(*)CC1", False),                     # ring-opened, so no norbornane is left
    ("*CC(*)(C)C(=O)OC1CC2CCC1C2", False),           # norbornane only in the side group
    ("*C1CCC(*)CC1", False),
])
def test_polynorbornene(smiles, expected):
    assert measured.is_polynorbornene(smiles) == expected
