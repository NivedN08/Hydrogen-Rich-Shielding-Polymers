"""Label PI1M: hydrogen content, aromatic content and predicted Tg for every usable polymer.

PI1M is shuffled once and worked through in parts, so the first parts are a random sample
and the job can be stopped and resumed. The judge's predictions go in a separate folder,
which the generator's training code never reads.
Run: python -m polyshield.label_pi1m [number of parts]
"""

import json
import pickle
import sys
from collections import Counter
from multiprocessing import Pool

import numpy as np
import pandas as pd

from . import candidates, config

PART = 10_000


def folders():
    root = config.local_dir() / "pi1m"
    out = root / "labels", root / "judge_only"
    for folder in out:
        folder.mkdir(parents=True, exist_ok=True)
    return out


def load_model(name):
    with open(config.local_dir() / "models" / f"tg_{name}.pkl", "rb") as f:
        return pickle.load(f)


def label(smiles, pool, steering, judge):
    """Labels for usable polymers, the judge's predictions, and why the rest were left out."""
    found = pool.map(candidates.describe, smiles, chunksize=50)
    good = [f for f in found if f[0] is not None]
    x = np.stack([f[2] for f in good])
    tg, spread = steering.predict(x, spread=True)
    labels = pd.DataFrame({
        "smiles": [f[0] for f in good], "identity": [f[1] for f in good],
        "hydrogen_mass_fraction": x[:, 0], "aromatic_atom_fraction": x[:, 1],
        "tg_steering_c": tg, "tg_steering_spread_c": spread})
    judged = pd.DataFrame({"identity": labels.identity, "tg_judge_c": judge.predict(x)})
    return labels, judged, Counter(f[3] for f in found if f[0] is None)


def main(parts=None, workers=2):
    smiles = pd.read_csv(config.data_path("pi1m")).SMILES
    order = np.random.default_rng(0).permutation(len(smiles))
    total = int(np.ceil(len(smiles) / PART))
    out, judge_only = folders()
    steering, judge = load_model("steering"), load_model("judge")
    with Pool(workers) as pool:
        for i in range(min(parts or total, total)):
            target = out / f"{i:03d}.csv"
            if target.exists():
                continue
            rows = smiles.iloc[order[i * PART:(i + 1) * PART]].tolist()
            labels, judged, reasons = label(rows, pool, steering, judge)
            judged.to_csv(judge_only / f"{i:03d}.csv", index=False)
            (out / f"{i:03d}.json").write_text(json.dumps({"read": len(rows), "left_out": reasons}))
            labels.to_csv(target, index=False)      # written last, so a part is complete or absent
            print(f"part {i + 1}/{total}: {len(labels)} usable of {len(rows)}", flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else None)
