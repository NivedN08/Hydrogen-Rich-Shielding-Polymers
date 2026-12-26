"""Cooling runs must stop and resume without losing or repeating a step, and the Tg fit must find a known answer."""

import json

import numpy as np
import pytest

from polyshield import config, cooling, polymer

SETTINGS = config.load()["simulation"]
CELSIUS = np.array(cooling.temperatures(SETTINGS))


def volume(tg, rng, noise=0.001):
    """Made-up volumes: a straight glass line, a liquid that curves upward, a rounded bend and random error."""
    bend = 20 * np.logaddexp(0, (CELSIUS - tg) / 20)
    real = 0.95 * (1 + 2e-4 * (CELSIUS - 25) + 4e-4 * bend + 4e-7 * np.maximum(CELSIUS - tg, 0) ** 2)
    return real * (1 + rng.normal(0, noise, len(CELSIUS)))


@pytest.mark.parametrize("tg", [120, 250, 400, 480])
def test_fit_finds_a_known_tg(tg):
    rng = np.random.default_rng(0)
    found = [cooling.glass_transition(CELSIUS, 1 / volume(tg, rng)) for _ in range(20)]
    assert abs(np.mean(found) - tg) < 20 and np.std(found) < 8


def test_no_bend_gives_no_tg():
    assert cooling.glass_transition(CELSIUS, 1 / (1 + 2e-4 * CELSIUS - 1e-7 * CELSIUS**2)) is None


class FakeBlock:
    """Stands in for the simulation, and notes what it was asked to do."""
    asked = []

    @classmethod
    def build(cls, smiles, settings, seed):
        cls.asked.append("build")
        return cls()

    @classmethod
    def load(cls, folder, platform, seed):
        cls.asked.append("load")
        return cls()

    def rings_are_clear(self, smiles, atoms):
        return True

    def save(self, folder):
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "state.xml").write_text("")

    def go(self, picoseconds, celsius, femtoseconds):
        assert femtoseconds == SETTINGS["femtoseconds"]
        self.asked.append(celsius)
        return [9.0] * (int(picoseconds) // 2) + [1.0] * (int(picoseconds) // 2)


def test_a_stopped_run_picks_up_where_it_left_off(tmp_path, monkeypatch):
    pytest.importorskip("openmm")
    monkeypatch.setattr(config, "local_dir", lambda: tmp_path)
    monkeypatch.setattr(cooling, "Block", FakeBlock)
    monkeypatch.setattr(cooling, "settle", lambda block, hot: block.asked.append("settle"))
    monkeypatch.setattr(FakeBlock, "asked", [])
    checks = iter([False] * 6 + [True])
    assert cooling.cool("x", "*CC*", 1, SETTINGS, lambda: next(checks)) is False
    assert cooling.cool("x", "*CC*", 1, SETTINGS, lambda: False) is True
    assert FakeBlock.asked == ["build", "settle", *CELSIUS[:5], "load", *CELSIUS[5:]]
    assert cooling.cool("x", "*CC*", 1, SETTINGS, lambda: False) is True and len(FakeBlock.asked) == len(CELSIUS) + 3
    done = json.loads((tmp_path / "simulations" / "x_run1" / "densities.json").read_text())
    assert [d["celsius"] for d in done] == list(CELSIUS)
    assert all(d["density"] == 1.0 for d in done)                       # only the second half of each step counts


@pytest.mark.parametrize("crashes", [2, 4])
def test_a_crashed_step_is_tried_again_and_counted(tmp_path, monkeypatch, crashes):
    openmm = pytest.importorskip("openmm")
    left = [crashes]

    class Crashing(FakeBlock):
        def go(self, picoseconds, celsius, femtoseconds):
            if celsius == CELSIUS[1] and left[0]:
                left[0] -= 1
                raise openmm.OpenMMException("Particle coordinate is NaN")
            return super().go(picoseconds, celsius, femtoseconds)
    monkeypatch.setattr(config, "local_dir", lambda: tmp_path)
    monkeypatch.setattr(cooling, "Block", Crashing)
    monkeypatch.setattr(cooling, "settle", lambda block, hot: None)
    monkeypatch.setattr(FakeBlock, "asked", [])
    if crashes == 4:                                                    # gives up after three more tries
        with pytest.raises(openmm.OpenMMException):
            cooling.cool("x", "*CC*", 1, SETTINGS, lambda: False)
        return
    assert cooling.cool("x", "*CC*", 1, SETTINGS, lambda: False) is True
    done = json.loads((tmp_path / "simulations" / "x_run1" / "densities.json").read_text())
    assert [d["crashes"] for d in done] == [0, 2] + [0] * (len(CELSIUS) - 2) and FakeBlock.asked.count("load") == 2


def test_one_failed_run_does_not_end_the_night(monkeypatch):
    pytest.importorskip("openmm")
    tried = []

    def cool(name, smiles, number, settings, stop):
        tried.append((name, number))
        if len(tried) == 2:
            raise ValueError("a chain passes through a ring")
        return True
    monkeypatch.setattr(cooling, "cool", cool)
    assert cooling.run_known(SETTINGS, 1) is False                      # says there is more to do
    names = [k["name"] for k in SETTINGS["known"]]
    assert tried == [(name, run) for run in (1, 2, 3) for name in names]


@pytest.mark.parametrize("battery, heat, stop", [
    ("AC Power", "No thermal warning level has been recorded", False),
    ("AC Power", "CPU_Speed_Limit \t= 100", False),
    ("AC Power", "CPU_Speed_Limit \t= 70", True),
    ("Battery Power", "No thermal warning level has been recorded", True),
])
def test_stops_on_battery_or_when_hot(monkeypatch, battery, heat, stop):
    from types import SimpleNamespace
    monkeypatch.setattr(cooling.platform, "system", lambda: "Darwin")
    monkeypatch.setattr(cooling.subprocess, "run", lambda what, **_: SimpleNamespace(stdout=battery if what[-1] == "batt" else heat))
    assert cooling.on_battery_or_hot() is stop


def test_saved_block_carries_on_exactly(tmp_path):
    pytest.importorskip("openff.toolkit")
    from polyshield.simulate import Block
    small = {**SETTINGS, "chains": 6, "atoms_per_chain": 200, "platform": "CPU"}
    block = Block.build("*CC(*)c1ccccc1", small, seed=1)
    block.go(1, 25, femtoseconds=1.0)
    block.save(tmp_path)
    again = Block.load(tmp_path, "CPU", seed=2)
    unit = block.unit.nanometer
    places = [b.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit) for b in (block, again)]
    assert np.allclose(*places, atol=1e-5) and again.density() == pytest.approx(block.density())
    assert again.mass == pytest.approx(block.mass)


@pytest.mark.parametrize("simulated, passed", [
    ([150, 220, 300, 370, 450], True),              # all too high by about the same amount: calibration removes that
    ([150, 300, 220, 370, 450], False),             # two in the wrong order
    ([300, 301, 302, 303, 700], False),             # right order, but useless for telling them apart
])
def test_pass_mark(simulated, passed):
    measured = [k["tg_c"] for k in SETTINGS["known"]]
    assert cooling.verdict(measured, simulated, SETTINGS["largest_error_c"])["passed"] is passed


def test_chance_of_passing_follows_the_readings():
    def rows(readings):
        return [{"measured_tg_c": k["tg_c"], "runs": [{"tg_c": r}]} for k, r in zip(SETTINGS["known"], readings)]
    good, bad = rows([150, 220, 300, 370, 450]), rows([150, 370, 300, 220, 450])
    assert cooling.chance_of_passing(SETTINGS, good, 5, 300) == 1 and cooling.chance_of_passing(SETTINGS, bad, 5, 300) == 0
    assert 0 < cooling.chance_of_passing(SETTINGS, good, 60, 300) < 1
    for row in bad:                                                     # nothing left to run: only the verdict counts
        row["runs"] *= SETTINGS["runs"]
    assert cooling.chance_of_passing(SETTINGS, bad, 1e-9, 10) == 0


def test_report_needs_every_run_and_a_bend_in_each(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "local_dir", lambda: tmp_path)
    rng = np.random.default_rng(0)

    def finish(name, run, volumes):
        folder = tmp_path / "simulations" / f"{name}_run{run}"
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "densities.json").write_text(json.dumps([{"celsius": int(c), "density": 1 / v} for c, v in zip(CELSIUS, volumes)]))
    jobs = [(k, run) for run in (1, 2, 3) for k in SETTINGS["known"]]
    for known, run in jobs[:-1]:
        finish(known["name"], run, volume(known["tg_c"] + 40, rng))
    assert "verdict" not in cooling.report(SETTINGS)                    # one run still missing
    finish(jobs[-1][0]["name"], 3, volume(jobs[-1][0]["tg_c"] + 40, rng))
    assert cooling.report(SETTINGS)["verdict"]["passed"] is True
    finish(jobs[-1][0]["name"], 3, 1 + 2e-4 * CELSIUS - 1e-7 * CELSIUS**2)
    assert cooling.report(SETTINGS)["verdict"]["passed"] is False       # no bend in one run


def test_known_polymers_match_the_public_table():
    import pandas as pd
    path = config.data_path("bicerano")
    if not path.exists():
        pytest.skip("needs the local data")
    table = pd.read_csv(path, encoding="mac_roman")
    table = dict(zip(table.SMILES.map(polymer.key, na_action="ignore"), table["Tg (K) exp"] - 273.15))
    for known in SETTINGS["known"]:
        assert round(table[polymer.key(known["smiles"])]) == known["tg_c"], known["name"]


def test_page_states_the_rule_in_use():
    page = (config.ROOT / "SIMULATION.md").read_text()
    for known in SETTINGS["known"]:
        assert f"| {known['tg_c']} |" in page
    assert f"{SETTINGS['largest_error_c']} °C or less" in page


def test_page_shows_every_finished_run_so_far():
    page = (config.ROOT / "SIMULATION.md").read_text()
    saved = json.loads((config.ROOT / "results" / "simulation_known.json").read_text())
    assert [p["name"] for p in saved["polymers"]] == [k["name"] for k in SETTINGS["known"]]
    if "verdict" in saved:
        return
    finished = [p for p in saved["polymers"] if p["runs"]]
    assert f"{sum(len(p['runs']) for p in finished)} of 15 runs are finished" in page
    for p in finished:
        for run in p["runs"]:
            assert cooling.glass_transition([d["celsius"] for d in run["cooling"]], [d["density"] for d in run["cooling"]]) == run["tg_c"]
        readings = [run["tg_c"] for run in p["runs"]]
        assert f"| {p['measured_tg_c']} | {', '.join(f'{r:.0f}' for r in readings)} | {np.mean(readings) - p['measured_tg_c']:+.0f} |" in page
    for spread in ("40", "80"):
        assert f"{100 * saved['chance_of_passing'][spread]:.1f}% if they differ by {spread} °C" in page
    now = cooling.verdict([p["measured_tg_c"] for p in finished], [np.mean([r["tg_c"] for r in p["runs"]]) for p in finished],
                          SETTINGS["largest_error_c"])
    assert not now["right_order"] and f"the average error after calibration is {now['average_error_c']:.0f} °C" in page
