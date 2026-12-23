"""What the improvement loop rewards: a cautious Tg among hydrogen-rich, familiar, feasible polymers.

The cautious Tg is the low end of the steering model's error bar, so a polymer has to look
good even if the model is somewhat wrong. Familiar means similar enough to a polymer the
model learned from, because its high predictions for other polymers are often wrong. Feasible
is defined in feasible.py. This only steers the search. A hit is still judged
against the goal in config.yaml, by the separate judge model.
"""

import json
from functools import lru_cache
from statistics import NormalDist

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from . import config


@lru_cache(maxsize=1)
def widening():
    """How much the model's own error bars had to grow to be right on unseen families."""
    return json.loads((config.ROOT / "results" / "tg_error_bars.json").read_text())["widening"]


def cautious_tg(value, spread, wider=None):
    """Low end of the central range that should hold the true Tg (90% by default in the config)."""
    steps = NormalDist().inv_cdf(0.5 + config.load()["loop"]["error_bar"] / 2)
    return value - steps * (widening() if wider is None else wider) * spread


def fingerprints(smiles):
    settings = config.load()["diversity"]
    maker = rdFingerprintGenerator.GetMorganGenerator(radius=settings["fingerprint_radius"],
                                                      fpSize=settings["fingerprint_bits"])
    return [maker.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles]


def allowed(table, measured=frozenset()):
    """Rows the search may learn from: usable, hydrogen-rich, familiar, feasible and not yet measured."""
    c = config.load()
    return (table.smiles.notna() & (table.hydrogen_mass_fraction >= c["goal"]["hydrogen_mass_fraction_min"])
            & (table.nearest_measured >= c["tg_model"]["unfamiliar_similarity"])
            & table.not_feasible.isna() & ~table.identity.isin(measured))


def choose(table, count, measured=frozenset()):
    """The best `count` allowed polymers, best first, without repeats or near-copies."""
    alike = 1 - config.load()["diversity"]["butina_distance_cutoff"]
    good = table[allowed(table, measured)].drop_duplicates("identity")
    good = good.assign(cautious_tg_c=cautious_tg(good.tg_steering_c, good.tg_steering_spread_c))
    good = good.sort_values("cautious_tg_c", ascending=False, kind="stable")
    rows, kept = [], []
    for i, smiles in enumerate(good.smiles):
        if len(rows) == count:
            break
        mark = fingerprints([smiles])[0]
        if not kept or max(DataStructs.BulkTanimotoSimilarity(mark, kept)) < alike:
            rows.append(i)
            kept.append(mark)
    return good.iloc[rows]
