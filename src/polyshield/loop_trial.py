"""Pick the search settings with a short trial, before any full search.

Each option in config.yaml gets the same small number of strings. The one whose chosen polymers
have the best median cautious Tg wins, unless too few of its last strings are usable and
different. The judge model is not used. Results go to results/search_settings.json.
Run: python -m polyshield.loop_trial conditioning_loop|genetic
"""

import json
import shutil
import sys
from multiprocessing import Pool

from . import config
from .label_pi1m import load_model
from .loop import Search


def main(arm, version="mac_version", workers=2):
    s = config.load()["loop"]
    trial, tried, steering = s["trial"], [], load_model("steering")
    kept = {k: s[k] for option in trial[arm] for k in option}
    with Pool(workers) as pool:
        for i, option in enumerate(trial[arm]):
            s.update(option)
            folder = config.local_dir() / "loop" / "trial" / f"{arm}_{i}"
            shutil.rmtree(folder, ignore_errors=True)
            search = Search(version, arm, 0, folder, trial["stream"])
            rounds = search.run(pool, steering, trial["rounds"], trial["samples_per_round"], log=lambda m: None)
            best, last = search.best(), rounds[-1]
            tried.append({**option, "median_cautious_tg_c": float(best.cautious_tg_c.median()),
                          "median_tg_steering_c": float(best.tg_steering_c.median()), "chosen": len(best),
                          "usable_share": float(last.smiles.notna().mean()),
                          "different_share": last.identity.dropna().nunique() / len(last)})
            print(json.dumps(tried[-1]), flush=True)
    s.update(kept)
    able = [t for t in tried if t["different_share"] >= trial["min_different_share"]]
    won = max(able, key=lambda t: t["median_cautious_tg_c"])
    return {"tried": tried, "won": {k: won[k] for k in kept}}


if __name__ == "__main__":
    path = config.ROOT / "results" / "search_settings.json"
    found = main(sys.argv[1])
    path.write_text(json.dumps({**(json.loads(path.read_text()) if path.exists() else {}), sys.argv[1]: found}, indent=2) + "\n")
    print(json.dumps(found["won"]))
