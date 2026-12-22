"""Recheck the version 1 claims against its own data, code and logs.

Run from the repo root:  python audit/reproduce_v1.py
Needs the local datasets (see config.yaml). Writes audit/results.json.
Atom counts are cached in local/. Add --fresh to recount them.
Only totals are written, never rows of the restricted PolyInfo data.
"""

import json
import re
import sys
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import xraylib
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdMolDescriptors

from polyshield import config

RDLogger.DisableLog("rdApp.*")

HERE = Path(__file__).resolve().parent
V1 = HERE.parent / "archive_v1"
OUTPUTS = V1 / "4Validation" / "Outputs"

# Copied from archive_v1/1Dataset/data_mac.py (1.25 MeV, cm2/g and g/mol).
V1_MAC = {
    "H": 0.1129, "C": 0.05687, "N": 0.05690, "O": 0.05693, "F": 0.05394,
    "P": 0.05150, "S": 0.05683, "Cl": 0.05463, "Br": 0.05049, "I": 0.05021,
    "Si": 0.05677, "B": 0.05265, "As": 0.05065, "Ca": 0.0569, "Cd": 0.05052,
    "Co": 0.0524, "Fe": 0.05322, "Ge": 0.05062, "K": 0.05539, "Na": 0.05447,
    "Ni": 0.05461, "Pb": 0.05682, "Se": 0.04957, "Sn": 0.05013, "Te": 0.04822,
    "Zn": 0.0526,
}
V1_MASS = {
    "H": 1.0079, "C": 12.0107, "N": 14.0067, "O": 15.999, "F": 18.998,
    "P": 30.9738, "S": 32.065, "Cl": 35.453, "Br": 79.904, "I": 126.904,
    "Si": 28.085, "B": 10.811, "As": 74.9216, "Ca": 40.078, "Cd": 112.411,
    "Co": 58.9332, "Fe": 55.845, "Ge": 72.63, "K": 39.0983, "Na": 22.9897,
    "Ni": 58.6934, "Pb": 207.2, "Se": 78.971, "Sn": 118.710, "Te": 127.60,
    "Zn": 65.38,
}
ELEMENTS = list(V1_MAC)
INDEX = {e: i for i, e in enumerate(ELEMENTS)}
MASS = np.array([V1_MASS[e] for e in ELEMENTS])
MAC = np.array([V1_MAC[e] for e in ELEMENTS])

TG_CUT, MAC_CUT = 215.0, 0.0569   # the paper's thresholds
LEADS = {
    "lead_1": "*C(=O)Nc1ccc(*)nc1O",
    "lead_2": "*C(=O)Nc1ccc(*)nc1C(=O)O",
    "lead_3": "*C(=O)Nc1ccc(*)c(O)c1O",
}
POLYETHYLENE = "*CC*"


def count_atoms(smiles):
    """Atom counts two ways: as v1 did (row 0), and with all hydrogens (row 1)."""
    out = np.zeros((2, len(ELEMENTS)), dtype=np.int16)
    v1 = Chem.MolFromSmiles(smiles.replace("*", "[H]"))
    mol = Chem.MolFromSmiles(smiles)
    if v1 is None or mol is None:
        return None
    for atom in v1.GetAtoms():
        if atom.GetSymbol() not in INDEX:
            return None
        out[0, INDEX[atom.GetSymbol()]] += 1
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0:
            continue
        if atom.GetSymbol() not in INDEX:
            return None
        out[1, INDEX[atom.GetSymbol()]] += 1
        out[1, INDEX["H"]] += atom.GetTotalNumHs()
    return out


def mixture(counts, coefficients):
    """Mass-weighted average of elemental coefficients."""
    grams = counts * MASS
    return grams @ coefficients / grams.sum(axis=-1)


def iqr_percent(x):
    q1, q2, q3 = np.percentile(x, [25, 50, 75])
    return 100 * (q3 - q1) / q2


def load_v1_table(fresh=False):
    table = pd.read_csv(
        config.data_path("v1_table"),
        usecols=["SMILES", "MolWt", "HeavyAtomMolWt", "Tg", "Tg_predicted", "MAC"],
    )
    cache = config.local_dir() / "v1_atom_counts.npz"
    if fresh or not cache.exists():
        with Pool(6) as pool:
            counts = pool.map(count_atoms, table.SMILES, chunksize=4000)
        ok = np.array([c is not None for c in counts])
        stacked = np.stack([c for c in counts if c is not None])
        np.savez_compressed(cache, ok=ok, stacked=stacked)
    saved = np.load(cache)
    ok, stacked = saved["ok"], saved["stacked"]
    assert len(ok) == len(table), "stale cache: rerun with --fresh"
    return table, ok, stacked[:, 0], stacked[:, 1]


def check_mac(table, ok, heavy, full):
    stored = table.MAC.to_numpy()[ok]
    rebuilt = mixture(heavy, MAC)
    fixed = mixture(full, MAC)
    w_h = full[:, INDEX["H"]] * V1_MASS["H"] / (full * MASS).sum(axis=1)
    pe = mixture(count_atoms(POLYETHYLENE)[1], MAC)
    return {
        "rows": len(table),
        "rows_parsed": int(ok.sum()),
        "largest_gap_stored_vs_rebuilt_without_hydrogen": float(np.abs(stored - rebuilt).max()),
        "stored_median": float(np.median(stored)),
        "stored_middle_half_spread_percent": iqr_percent(stored),
        "stored_percent_between_0.05685_and_0.05690": float(
            100 * ((stored >= 0.05685) & (stored <= 0.05690)).mean()),
        "stored_percent_at_or_above_cutoff": float(100 * (stored >= MAC_CUT).mean()),
        "rows_current_rdkit_rejects_for_impossible_valence": int((~ok).sum()),
        "with_hydrogen_percent_at_or_above_cutoff": float(100 * (fixed >= MAC_CUT).mean()),
        "with_hydrogen_median": float(np.median(fixed)),
        "with_hydrogen_middle_half_spread_percent": iqr_percent(fixed),
        "with_hydrogen_correlation_with_hydrogen_fraction": float(np.corrcoef(fixed, w_h)[0, 1]),
        "polyethylene_with_hydrogen": float(pe),
        "percent_of_rows_at_or_above_polyethylene": float(100 * (fixed >= pe - 1e-12).mean()),
        "correlation_hydrogen_fraction_vs_tg_label": float(
            np.corrcoef(w_h, table.Tg.to_numpy()[ok])[0, 1]),
    }


def check_elemental_values(full):
    """Compare v1's typed-in elemental values with NIST XCOM."""
    nist = pd.read_csv(config.ROOT / "src/polyshield/data/nist_xcom.csv", keep_default_na=False)
    nist = nist.set_index("symbol").kev_1250_without_coherent
    wrong = {e: {"v1": V1_MAC[e], "nist": float(nist[e])}
             for e in ELEMENTS if abs(V1_MAC[e] - nist[e]) > 5e-6}
    return {
        "elements": len(ELEMENTS),
        "wrong": wrong,
        "rows_containing_a_wrong_element": int(
            (full[:, [INDEX[e] for e in wrong]] > 0).any(axis=1).sum()),
    }


def check_leads(full):
    """Rank the three leads against the dataset using an independent library."""
    out = {}
    for kev in (100, 662):
        coef = np.array([xraylib.CS_Total(xraylib.SymbolToAtomicNumber(e), float(kev))
                         for e in ELEMENTS])
        everyone = mixture(full, coef)
        row = {"polyethylene": float(mixture(count_atoms(POLYETHYLENE)[1], coef))}
        for name, smiles in LEADS.items():
            value = float(mixture(count_atoms(smiles)[1], coef))
            row[name] = value
            row[name + "_percent_of_dataset_below"] = float(100 * (everyone < value).mean())
        out[f"{kev}_kev"] = row
    return out


def check_tg_labels(table):
    """Where did the labels marked 'not predicted' come from?"""
    mf1 = pd.read_csv(config.data_path("pi1m_mf1"), usecols=["Smiles", "Tg_pred"])
    model = mf1.drop_duplicates("Smiles").set_index("Smiles").Tg_pred
    marked = table[table.Tg_predicted == 0]
    from_model = np.isclose(marked.Tg, marked.SMILES.map(model), atol=0.01)
    rest = marked[~from_model]

    bic = pd.read_csv(config.data_path("bicerano"), encoding="mac_roman")
    kelvin = bic.drop_duplicates("SMILES").set_index("SMILES")["Tg (K) exp"]
    is_kelvin = np.isclose(rest.Tg, rest.SMILES.map(kelvin).astype(float), atol=0.01)

    info = pd.read_csv(config.data_path("polyinfo"), encoding="utf-8-sig")
    celsius = info.drop_duplicates("SMILES").set_index("SMILES").Tg
    is_measured = np.isclose(rest.Tg, rest.SMILES.map(celsius).astype(float), atol=0.01)

    pe = table[table.SMILES == POLYETHYLENE].Tg
    return {
        "marked_not_predicted": len(marked),
        "equal_to_another_models_prediction": int(from_model.sum()),
        "remaining": len(rest),
        "remaining_equal_to_polyinfo_celsius": int(is_measured.sum()),
        "remaining_equal_to_bicerano_kelvin": int((is_kelvin & ~is_measured).sum()),
        "polyethylene_label_stored_as_celsius": float(pe.iloc[0]),
        "polyethylene_kelvin_value_in_bicerano": float(kelvin[POLYETHYLENE]),
        "label_standard_deviation": float(table.Tg.std()),
    }


def check_tg_model(label_std):
    log = (V1 / "2Predictors/OgPredictors/grid_log.txt").read_text(errors="ignore")
    cv = -np.array([float(x) for x in re.findall(r"score=(-?[\d.]+)", log)])
    final = {k: float(v) for k, v in re.findall(r"Final Model (MAE|RMSE|R²):\s+([\d.]+)", log)}
    code = (V1 / "2Predictors/OgPredictors/train_rf_gridsearch.py").read_text()
    return {
        "logged_mae": final["MAE"],
        "logged_rmse": final["RMSE"],
        "logged_r2": final["R²"],
        "final_model_fitted_before_test_split":
            code.index("final_model.fit(X_full") < code.index("X_train_full, X_test_full"),
        "cross_validated_rmse_min": float(cv.min()),
        "cross_validated_rmse_max": float(cv.max()),
        "r2_implied_by_best_cross_validated_rmse": float(1 - (cv.min() / label_std) ** 2),
        "r2_implied_by_worst_cross_validated_rmse": float(1 - (cv.max() / label_std) ** 2),
    }


def check_mac_model():
    log = (V1 / "2Predictors/OgPredictors/mactrain_log.txt").read_text(errors="ignore")
    return {
        "log_ends_in_crash": "TerminatedWorkerError" in log[-1500:],
        "log_contains_final_score": bool(re.search(r"(R²|R2|r2)\s*[:=]", log)),
    }


def check_generator(table):
    train_log = (V1 / "3Smile_Generation/Transformer/Scripts/trans_log.txt").read_text(errors="ignore")
    valid, drawn = map(int, re.findall(r"Valid: (\d+)/(\d+)", train_log)[-1])

    logs = {i: pd.read_csv(OUTPUTS / f"Out{i}/raw_smiles_log.csv").SMILES.tolist()
            for i in range(1, 8)}
    counts = Counter(logs[1])
    first = logs[1][:10_000]
    passed = pd.read_csv(OUTPUTS / "Out1/polymer_passed_all.csv").drop_duplicates("SMILES")
    hits = int(((passed.Tg_pred >= TG_CUT) & (passed.MAC_pred >= MAC_CUT)).sum())
    pool = int(((table.Tg >= TG_CUT) & (table.MAC >= MAC_CUT)).sum())
    return {
        "native_valid": valid,
        "native_drawn": drawn,
        "native_validity_percent": 100 * valid / drawn,
        "kept_strings": len(logs[1]),
        "unique_strings": len(counts),
        "uniqueness_percent": 100 * len(counts) / len(logs[1]),
        "most_repeated_string_count": counts.most_common(1)[0][1],
        "unique_in_first_10000": len(set(first)),
        "output_folders_that_repeat_the_same_strings": sum(
            logs[i] == logs[1][: len(logs[i])] for i in logs),
        "output_folders": len(logs),
        "hits": hits,
        "hits_percent_of_unique": 100 * hits / len(counts),
        "hits_percent_of_all_kept": 100 * hits / len(logs[1]),
        "existing_pi1m_passing": pool,
        "existing_pi1m_passing_percent": 100 * pool / len(table),
    }


def check_rounds():
    """The hit-rate plot: what changed between runs, the molecules or the numbers?"""
    metrics = pd.read_csv(V1 / "logs/round_metrics.csv")
    original = pd.read_csv(OUTPUTS / "Out1/polymer_passed_all.csv").drop_duplicates("SMILES")
    original = original.set_index("SMILES").Tg_pred
    runs, molecules = [], set()
    for path in sorted((V1 / "Runs").glob("*/predicted.csv")):
        run = pd.read_csv(path)
        molecules |= set(run.SMILES)
        gap = (run.set_index("SMILES").Tg_pred - original.reindex(run.SMILES)).abs()
        runs.append({
            "run": path.parent.name,
            "molecules": len(run),
            "tg_pred_min": float(run.Tg_pred.min()),
            "tg_pred_max": float(run.Tg_pred.max()),
            "same_as_original_sampling_run": bool(gap.max() < 1e-6),
        })
    per_run = {r["run"]: r["same_as_original_sampling_run"] for r in runs}
    with_hits = metrics[metrics.hit_count > 0]
    return {
        "runs": len(runs),
        "different_molecules_across_all_runs": len(molecules),
        "molecules_in_every_run_found_in_original_sampling": molecules <= set(original.index),
        "runs_with_hits": len(with_hits),
        "hits_over_molecules_in_those_runs": sorted(
            {f"{h}/{n}" for h, n in zip(with_hits.hit_count, with_hits.n_samples)}),
        "every_run_with_hits_reuses_original_predictions": all(per_run[r] for r in with_hits.run),
        "any_run_without_hits_reuses_original_predictions": any(
            per_run[r] for r in metrics[metrics.hit_count == 0].run),
        "per_run": runs,
    }


def check_descriptor_mixup():
    """The loop's descriptor cache used a different set of 17 under v1's names."""
    names = config.load()["descriptors_v1"]
    functions = {n: getattr(Descriptors, n) for n in names
                 if n not in ("NumRings", "NumHeavyAtoms", "LabuteASA")}
    functions["NumRings"] = rdMolDescriptors.CalcNumRings
    functions["LabuteASA"] = rdMolDescriptors.CalcLabuteASA
    functions["NumHeavyAtoms"] = lambda m: m.GetNumHeavyAtoms()

    cache = pd.read_csv(V1 / "data/desc_cache.csv")
    used = cache.set_axis(["SMILES"] + names, axis=1)
    right = pd.DataFrame(
        [[functions[n](Chem.MolFromSmiles(s)) for n in names] for s in used.SMILES],
        columns=names)
    match = {n: bool(np.allclose(used[n], right[n], atol=0.01, rtol=0.001)) for n in names}
    return {
        "molecules_in_cache": len(cache),
        "descriptors_that_match_their_name": [n for n in names if match[n]],
        "descriptors_that_do_not": [n for n in names if not match[n]],
        "example_exact_mol_wt_stored": float(used.ExactMolWt[0]),
        "example_exact_mol_wt_correct": float(right.ExactMolWt[0]),
    }


def check_retraining():
    labels = pd.read_csv(V1 / "out_next/promotion_labels.csv")
    pool = pd.read_csv(V1 / "data/pool.csv")
    meta = json.loads((V1 / "2Predictors/Retrained/models/metadata.json").read_text())
    return {
        "labels_marked_as_copies_or_averages_of_predictions": int(
            labels.notes.str.startswith("proxy=").sum()),
        "labels": len(labels),
        "pool_rows": meta["n_pool_rows"],
        "pool_rows_marked_as_proxy": int(pool.notes.astype(str).str.startswith("proxy=").sum()),
        "score_used_as_input_feature": "Score" in meta["desc_cols"],
    }


# Methods the paper describes, and a pattern that any implementation would contain.
DESCRIBED_METHODS = {
    "scaffold-aware splits": r"scaffold|murcko|groupkfold",
    "quantile regression forests": r"quantile_forest|quantileregress|quantiles\s*=",
    "randomized SMILES augmentation": r"dorandom|randomi[sz]e",
    "early stopping": r"early.?stop|patience",
    "novelty term in the score": r"gamma\s*\*|1\s*-\s*novelty|novelty\s*=",
    "ablation runs": r"ablation",
}


def check_described_methods():
    code = []
    for path in sorted(V1.rglob("*.py")):
        code += [line.split("#")[0] for line in path.read_text(errors="ignore").splitlines()]
    for path in sorted(V1.rglob("*.ipynb")):
        for cell in json.loads(path.read_text())["cells"]:
            if cell["cell_type"] == "code":
                code += [line.split("#")[0] for line in cell["source"]]
    return {name: sum(bool(re.search(pattern, line, re.I)) for line in code)
            for name, pattern in DESCRIBED_METHODS.items()}


# Results the paper reports, searched for in code, notebooks and logs (not the README).
HEADLINE_NUMBERS = {
    "8,752 valid of 10,000": r"\b8,?752\b",
    "8,123 unique": r"\b8,?123\b",
    "426 clusters": r"\b426\b",
    "3.7x hit rate": r"\b3\.7\s?(x|×|\\times|fold)",
    "+42% novelty": r"\b42\s?%",
    "41% diversity loss": r"\b41\s?%",
}


def check_headline_numbers():
    skip = {"seen_smiles.txt", "passed_smiles.txt"}
    paths = [p for ext in ("py", "ipynb", "txt", "json") for p in V1.rglob(f"*.{ext}")
             if p.name not in skip]
    text = "\n".join(p.read_text(errors="ignore") for p in paths)
    return {name: len(re.findall(pattern, text)) for name, pattern in HEADLINE_NUMBERS.items()}


def main():
    start = time.time()
    table, ok, heavy, full = load_v1_table(fresh="--fresh" in sys.argv)
    tg_labels = check_tg_labels(table)
    results = {
        "mac_labels": check_mac(table, ok, heavy, full),
        "elemental_values": check_elemental_values(full),
        "leads_shielding": check_leads(full),
        "tg_labels": tg_labels,
        "tg_model": check_tg_model(tg_labels["label_standard_deviation"]),
        "mac_model": check_mac_model(),
        "generator": check_generator(table),
        "rounds": check_rounds(),
        "descriptor_mixup": check_descriptor_mixup(),
        "retraining": check_retraining(),
        "lines_of_code_matching_described_methods": check_described_methods(),
        "times_headline_numbers_appear_in_code_or_logs": check_headline_numbers(),
    }
    (HERE / "results.json").write_text(json.dumps(results, indent=2, ensure_ascii=False) + "\n")
    print(json.dumps(results, indent=2, ensure_ascii=False))
    print(f"\nDone in {time.time() - start:.0f} s")


if __name__ == "__main__":
    main()
