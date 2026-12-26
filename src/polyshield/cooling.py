"""Cool simulated polymers slowly and read off their glass transition temperature.

    python -m polyshield.cooling known --hours 8     run the known polymers. Stops and resumes safely
    python -m polyshield.cooling report              compare the finished runs with the measured values

Each run is saved after every temperature, in local/simulations/. To stop a run early, create the file
local/simulations/stop. It then ends at the next temperature, up to about 10 minutes later.
"""

import argparse
import json
import platform
import re
import subprocess
import time

import numpy as np

from . import config
from .simulate import Block, settle


def bend(celsius, volume):
    """The temperature where two straight lines that meet fit the volume best."""
    celsius, volume = np.asarray(celsius, float), np.asarray(volume, float)
    order = np.sort(celsius)
    best = (np.inf, None)
    for at in np.arange(order[2], order[-3] + 0.5, 1.0):
        columns = np.stack([np.ones_like(celsius), celsius, np.maximum(celsius - at, 0)], 1)
        line, *_ = np.linalg.lstsq(columns, volume, rcond=None)
        miss = ((columns @ line - volume) ** 2).sum()
        if line[2] > 0 and miss < best[0]:
            best = (miss, at)
    return best[1]


def glass_transition(celsius, density, window=200):
    """Tg from densities at many temperatures, or None if the volume has no bend.

    A hot liquid does not expand along a straight line, so points far from the bend mislead the fit. The fit
    is repeated with only the points within `window` degrees of the last answer. No measured Tg is used.
    """
    celsius, volume = np.asarray(celsius, float), 1 / np.asarray(density, float)
    found, seen = bend(celsius, volume), []
    while found is not None and found not in seen:
        seen.append(found)
        near = np.abs(celsius - found) <= window
        found = bend(celsius[near], volume[near]) if near.sum() >= 7 else None
    return found


def temperatures(settings):
    return list(range(settings["hot_c"], settings["cold_c"] - 1, -settings["step_c"]))


def cool(name, smiles, number, settings, stop):
    """One run: build, settle, then cool in steps. Returns True once finished, False if told to stop.

    A step that crashes is tried again from the last saved state with new random numbers, up to three times.
    """
    from openmm import OpenMMException
    folder = config.local_dir() / "simulations" / f"{name}_run{number}"
    record = folder / "densities.json"
    done = json.loads(record.read_text()) if record.exists() else []
    plan = temperatures(settings)
    if len(done) == len(plan):
        return True
    if stop():
        return False
    say = lambda text: print(f"{time.strftime('%H:%M')}  {name} run {number}  {text}", flush=True)
    if (folder / "state.xml").exists():
        block = Block.load(folder, settings["platform"], number * 1000 + len(done))
        say(f"picking up at {plan[len(done)]} C")
    else:
        block = Block.build(smiles, settings, seed=number)
        settle(block, settings["hot_c"])
        if not block.rings_are_clear(smiles, settings["atoms_per_chain"]):
            raise ValueError(f"{name} run {number}: a chain passes through a ring")
        block.save(folder)
        say("built and settled")
    picoseconds = settings["nanoseconds_per_step"] * 1000
    for celsius in plan[len(done):]:
        for crashes in range(4):
            if stop():
                return False
            try:
                found = block.go(picoseconds, celsius, femtoseconds=settings["femtoseconds"])
                break
            except OpenMMException as problem:
                if crashes == 3:
                    raise
                say(f"{celsius} C: crashed, trying again from the last saved state ({str(problem)[:40]})")
                block = Block.load(folder, settings["platform"], number * 1000 + len(done) + 100 * (crashes + 1))
        done.append({"celsius": celsius, "density": float(np.mean(found[len(found) // 2:])), "crashes": crashes})
        block.save(folder)
        (folder / "part").write_text(json.dumps(done, indent=1))
        (folder / "part").replace(record)
        say(f"{celsius} C: density {done[-1]['density']:.3f}")
    return True


def on_battery_or_hot():
    """On a Mac, whether the charger is out or the system reports a heat warning."""
    if platform.system() != "Darwin":
        return False
    ask = lambda *what: subprocess.run(["pmset", "-g", *what], capture_output=True, text=True).stdout
    slowed = re.search(r"CPU_Speed_Limit\s*=\s*(\d+)", ask("therm"))
    return "AC Power" not in ask("batt") or bool(slowed and int(slowed[1]) < 100)


def run_known(settings, hours):
    from openmm import OpenMMException
    end, flag = time.time() + hours * 3600, config.local_dir() / "simulations" / "stop"

    def stop():
        reason = ("time is up" if time.time() > end else "asked to stop" if flag.exists()
                  else "on battery, or too hot" if on_battery_or_hot() else None)
        if reason:
            print(f"{time.strftime('%H:%M')}  stopping: {reason}", flush=True)
        return reason is not None
    failed = False
    # Every polymer gets its first run before any gets a second
    for number in range(1, settings["runs"] + 1):
        for known in settings["known"]:
            try:
                if not cool(known["name"], known["smiles"], number, settings, stop):
                    return False
            except (ValueError, OpenMMException) as problem:        # one bad run should not end the night
                print(f"{time.strftime('%H:%M')}  {known['name']} run {number}  FAILED: {problem}", flush=True)
                failed = True
    return not failed


def verdict(measured, simulated, largest_error):
    """Whether simulation can be trusted on known polymers, by the rule in SIMULATION.md."""
    measured, simulated = np.asarray(measured, float), np.asarray(simulated, float)
    ordered = bool((np.diff(simulated[np.argsort(measured)]) > 0).all())
    misses = []
    for i in range(len(measured)):
        others = np.arange(len(measured)) != i
        slope, start = np.polyfit(simulated[others], measured[others], 1)
        misses.append(slope * simulated[i] + start - measured[i])
    error = float(np.abs(misses).mean())
    return {"right_order": ordered, "average_error_c": error, "errors_c": [float(m) for m in misses],
            "passed": ordered and error <= largest_error}


def chance_of_passing(settings, polymers, spread, draws=4000):
    """How often stage 1 would still pass if repeat runs of one polymer differ by `spread` degrees (one standard deviation).

    The readings so far are kept and the missing ones are drawn at random around them. This is a forecast to help
    decide whether to go on. It is not part of the pass mark.
    """
    rng = np.random.default_rng(0)
    averages = np.empty((draws, len(polymers)))
    for i, row in enumerate(polymers):
        seen = np.array([x["tg_c"] for x in row["runs"]], float)
        missing = settings["runs"] - len(seen)
        true = seen.mean() + rng.normal(0, spread / np.sqrt(len(seen)), draws)
        averages[:, i] = (seen.sum() + (true[:, None] + rng.normal(0, spread, (draws, missing))).sum(1)) / settings["runs"]
    measured = [row["measured_tg_c"] for row in polymers]
    return float(np.mean([verdict(measured, a, settings["largest_error_c"])["passed"] for a in averages]))


def report(settings):
    rows, points = [], temperatures(settings)
    for known in settings["known"]:
        runs = []
        for number in range(1, settings["runs"] + 1):
            record = config.local_dir() / "simulations" / f"{known['name']}_run{number}" / "densities.json"
            done = json.loads(record.read_text()) if record.exists() else []
            if len(done) == len(points):
                runs.append({"tg_c": glass_transition([d["celsius"] for d in done], [d["density"] for d in done]), "cooling": done})
        rows.append({"name": known["name"], "smiles": known["smiles"], "measured_tg_c": known["tg_c"], "runs": runs})
    outcome = {"polymers": rows}
    if any(len(r["runs"]) < settings["runs"] for r in rows):
        if all(r["runs"] and all(x["tg_c"] is not None for x in r["runs"]) for r in rows):
            outcome["chance_of_passing"] = {str(s): chance_of_passing(settings, rows, s) for s in (20, 40, 60, 80)}
        return outcome
    if any(x["tg_c"] is None for r in rows for x in r["runs"]):
        outcome["verdict"] = {"passed": False, "reason": "a run showed no glass transition"}
    else:
        average = [float(np.mean([x["tg_c"] for x in r["runs"]])) for r in rows]
        outcome["verdict"] = verdict([r["measured_tg_c"] for r in rows], average, settings["largest_error_c"])
    return outcome


if __name__ == "__main__":
    asked = argparse.ArgumentParser()
    asked.add_argument("what", choices=["known", "report"])
    asked.add_argument("--hours", type=float, default=8)
    asked, settings = asked.parse_args(), config.load()["simulation"]
    if asked.what == "known":
        print("all runs finished" if run_known(settings, asked.hours) else "more to do: run the same command again")
    else:
        outcome = report(settings)
        (config.ROOT / "results" / "simulation_known.json").write_text(json.dumps(outcome, indent=1) + "\n")
        for row in outcome["polymers"]:
            print(row["name"], "measured", row["measured_tg_c"], "simulated", [x["tg_c"] for x in row["runs"]])
        print(outcome.get("verdict", "not every run is finished"), outcome.get("chance_of_passing", ""))
