"""Checks on the v1 audit that need only the archived v1 files."""

import json
import sys

import pytest

from polyshield import config

sys.path.insert(0, str(config.ROOT / "audit"))
import reproduce_v1 as audit  # noqa: E402


@pytest.mark.parametrize("smiles, stored", [
    ("*CC*", 0.05687),                    # polyethylene: carbon only, no hydrogen
    ("*CCO*", (2 * 12.0107 * 0.05687 + 15.999 * 0.05693) / (2 * 12.0107 + 15.999)),
])
def test_v1_label_is_the_average_without_hydrogen(smiles, stored):
    heavy, _ = audit.count_atoms(smiles)
    assert audit.mixture(heavy, audit.MAC) == pytest.approx(stored, abs=1e-12)


def test_hydrogen_is_counted_in_the_corrected_formula():
    _, full = audit.count_atoms("*CC*")
    assert full[audit.INDEX["C"]] == 2
    assert full[audit.INDEX["H"]] == 4
    assert audit.mixture(full, audit.MAC) == pytest.approx(0.06492, abs=1e-5)


def test_hit_rate_jump_is_a_switch_of_predictions():
    r = audit.check_rounds()
    assert r["runs"] == 15
    assert r["different_molecules_across_all_runs"] == 9
    assert r["every_run_with_hits_reuses_original_predictions"]
    assert not r["any_run_without_hits_reuses_original_predictions"]


def test_loop_descriptors_did_not_match_their_names():
    r = audit.check_descriptor_mixup()
    assert len(r["descriptors_that_do_not"]) == 14


def test_retraining_labels_were_predictions():
    r = audit.check_retraining()
    assert r["labels_marked_as_copies_or_averages_of_predictions"] == r["labels"] == 5
    assert r["pool_rows_marked_as_proxy"] == r["pool_rows"] == 7


def test_described_methods_are_absent_from_the_code():
    assert set(audit.check_described_methods().values()) == {0}


def test_audit_page_agrees_with_the_results_file():
    r = json.loads((config.ROOT / "audit/results.json").read_text())
    page = (config.ROOT / "AUDIT.md").read_text()
    mac, tg, model, gen = r["mac_labels"], r["tg_labels"], r["tg_model"], r["generator"]
    expected = [
        f"{mac['rows_parsed']:,} readable rows",
        f"{mac['rows_current_rdkit_rejects_for_impossible_valence']:,} rows",
        f"spans {mac['stored_middle_half_spread_percent']:.3f}%",
        f"spans {mac['with_hydrogen_middle_half_spread_percent']:.1f}%",
        f"{mac['stored_percent_at_or_above_cutoff']:.1f}% of rows reach",
        f"With hydrogen, {mac['with_hydrogen_percent_at_or_above_cutoff']:.1f}% do",
        f"correlation {mac['with_hydrogen_correlation_with_hydrogen_fraction']:.2f}",
        f"Only {mac['percent_of_rows_at_or_above_polyethylene']:.2f}% of rows",
        f"{tg['equal_to_another_models_prediction']:,} of the {tg['marked_not_predicted']:,}",
        f"other {tg['remaining']}, {tg['remaining_equal_to_polyinfo_celsius']} match PolyInfo",
        f"{tg['remaining_equal_to_bicerano_kelvin']} are Bicerano values",
        f"R² {model['logged_r2']:.3f}",
        f"logged error of {model['logged_mae']:.1f} °C",
        f"R² of about {model['r2_implied_by_best_cross_validated_rmse']:.2f}",
        f"{gen['native_valid']} of {gen['native_drawn']} ({gen['native_validity_percent']:.0f}%)",
        f"{gen['unique_strings']:,} of {gen['kept_strings']:,} ({gen['uniqueness_percent']:.0f}%)",
        f"appears {gen['most_repeated_string_count']:,} times",
        f"({gen['hits_percent_of_unique']:.2f}%)",
        f"{gen['existing_pi1m_passing']:,} of {mac['rows']:,} did ({gen['existing_pi1m_passing_percent']:.2f}%)",
    ]
    elements = r["elemental_values"]
    expected.append(f"affected {elements['rows_containing_a_wrong_element']:,} rows")
    expected += [f"NIST: {v['nist']:.5f}" for v in elements["wrong"].values()]
    for lead in (1, 2, 3):
        ranks = [r["leads_shielding"][f"{kev}_kev"][f"lead_{lead}_percent_of_dataset_below"]
                 for kev in (100, 662)]
        expected.append(f"| Lead {lead} | {ranks[0]:.1f}% | {ranks[1]:.1f}% |")
    missing = [text for text in expected if text not in page]
    assert not missing
