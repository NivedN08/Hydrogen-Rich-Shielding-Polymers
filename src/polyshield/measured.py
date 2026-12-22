"""Build the table of measured glass transition temperatures.

Combines PolyInfo and Bicerano, one row per distinct polymer. The result stays in
local/ because PolyInfo's terms do not allow sharing it. Only totals go in results/.
Run: python -m polyshield.measured
"""

import json

import pandas as pd
from rdkit import Chem

from . import config, polymer, shielding

KELVIN = 273.15


def load_sources():
    info = pd.read_csv(config.data_path("polyinfo"), encoding="utf-8-sig")
    info = info.rename(columns={"SMILES": "smiles", "Tg": "tg_c", "Polymer Class": "polymer_class"})
    info["source"] = "polyinfo"
    bic = pd.read_csv(config.data_path("bicerano"), encoding="mac_roman")
    bic = bic.rename(columns={"SMILES": "smiles", "Tg (K) exp": "tg_c"})
    bic["tg_c"] -= KELVIN
    bic["source"] = "bicerano"
    columns = ["smiles", "tg_c", "polymer_class", "source"]
    return pd.concat([info, bic], ignore_index=True).reindex(columns=columns)


def merge(rows, max_disagreement):
    """One row per polymer. Returns (table, counts of what was left out and why)."""
    rows = rows.copy()
    isotope = rows.smiles.str.contains(r"\[\d", regex=True)
    rows["key"] = rows.smiles.where(~isotope).map(polymer.key, na_action="ignore")
    unusable = rows.key.isna() & ~isotope
    usable = rows[rows.key.notna()]

    groups = usable.groupby("key", sort=False)
    table = groups.agg(
        smiles=("smiles", "first"),
        tg_c=("tg_c", "median"),
        tg_low=("tg_c", "min"),
        tg_high=("tg_c", "max"),
        reports=("tg_c", "size"),
        polymer_class=("polymer_class", "first"),
        sources=("source", lambda s: "+".join(sorted(set(s)))),
    ).reset_index()
    conflict = table.tg_high - table.tg_low > max_disagreement
    counts = {
        "rows_read": len(rows),
        "rows_with_isotope_labels_dropped": int(isotope.sum()),
        "rows_not_linear_dropped": int(unusable.sum()),
        "distinct_polymers": len(table),
        "polymers_reported_more_than_once": int((table.reports > 1).sum()),
        "polymers_dropped_for_disagreement": int(conflict.sum()),
        "polymers_kept": int((~conflict).sum()),
    }
    return table[~conflict].reset_index(drop=True), counts


LONG_ALKYL = Chem.MolFromSmarts("[CH2]" * 10)
NORBORNANE = Chem.MolFromSmarts("[#6]1~[#6]~[#6]2~[#6]~[#6]~[#6]1~[#6]2")


def is_polynorbornene(smiles):
    """True if the main chain runs through a norbornane ring (addition polynorbornene)."""
    mol = Chem.MolFromSmiles(smiles)
    ends = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    path = set(Chem.GetShortestPath(mol, *ends))
    return any(len(path & set(m)) >= 2 for m in mol.GetSubstructMatches(NORBORNANE, uniquify=False))


def quality(smiles, tg_c, settings):
    """Decide whether a reported value can be trusted as a Tg.

    Returns ("drop" | "check" | "ok", reason). The rules use only the structure and
    the value, never a model's error, so they can't make a model look better.
    """
    mol = Chem.MolFromSmiles(smiles)
    if Chem.GetFormalCharge(mol) != 0:
        return "drop", "charged unit with its counter-ion missing, so the formula is wrong"

    ends = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    backbone = list(Chem.GetShortestPath(mol, *ends))[1:-1]
    high = tg_c >= settings["implausible_above_c"]
    hetero = any(mol.GetAtomWithIdx(i).GetAtomicNum() in (7, 8) for i in backbone)
    if high and hetero and mol.GetRingInfo().NumRings() == 0:
        return "drop", "flexible chain without rings, value is probably a melting point"

    double = len(backbone) == 2 and (
        mol.GetBondBetweenAtoms(*backbone).GetBondType() == Chem.BondType.DOUBLE)
    if double and tg_c == settings["polyacetylene_reporting_limit_c"]:
        return "drop", "polyacetylene at exactly the reporting limit, Tg probably not observed"

    if high and mol.HasSubstructMatch(LONG_ALKYL):
        return "check", "long alkyl chain with a high value"
    return "ok", ""


def build():
    settings = config.load()["measured_tg"]
    table, counts = merge(load_sources(), settings["max_disagreement_c"])
    verdicts = [quality(s, t, settings) for s, t in zip(table.smiles, table.tg_c)]
    table["quality"], table["quality_reason"] = zip(*verdicts)
    table = pd.concat([table, shielding.table(table.smiles)], axis=1)

    goal = config.load()["goal"]
    hits = (table.hydrogen_mass_fraction >= goal["hydrogen_mass_fraction_min"]) & (
        table.tg_c >= goal["tg_min_c"])
    aromatic = table.aromatic_atom_fraction >= goal["aromatic_atom_fraction_min"]
    kept = table.quality != "drop"
    counts["dropped_by_quality_rule"] = table[~kept].quality_reason.value_counts().to_dict()
    counts["flagged_to_check"] = int((table.quality == "check").sum())
    counts["polymers_used"] = int(kept.sum())
    counts["meeting_goal_before_quality_rules"] = int(hits.sum())
    counts["meeting_goal"] = int((hits & kept).sum())
    counts["meeting_goal_and_flagged_to_check"] = int((hits & (table.quality == "check")).sum())
    reliable = table[hits & (table.quality == "ok")]
    counts["meeting_goal_not_flagged"] = len(reliable)
    counts["meeting_goal_not_flagged_polynorbornene"] = int(reliable.smiles.map(is_polynorbornene).sum())
    counts["meeting_goal_and_aromatic"] = int((hits & kept & aromatic).sum())
    counts["correlation_hydrogen_vs_tg"] = float(
        table[kept].hydrogen_mass_fraction.corr(table[kept].tg_c))

    table.to_csv(config.local_dir() / "measured_tg.csv", index=False)
    results = config.ROOT / "results"
    results.mkdir(exist_ok=True)
    (results / "measured_tg_summary.json").write_text(json.dumps(counts, indent=2) + "\n")
    return table, counts


if __name__ == "__main__":
    _, summary = build()
    print(json.dumps(summary, indent=2))
