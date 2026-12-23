"""The lead rule must do what LEADS.md says, and the page must agree with the results."""

import json

import pandas as pd
import pytest
from rdkit import DataStructs

from polyshield import config, leads, routes, scoring


def read(name):
    return json.loads((config.ROOT / "results" / name).read_text())


def test_chance_uses_the_goal_and_the_widened_error_bars():
    assert leads.chance([200.0], [30.0])[0] == pytest.approx(0.5)
    one_step = 200 + scoring.widening() * 30
    assert leads.chance([one_step], [30.0])[0] == pytest.approx(0.8413, abs=1e-4)
    assert leads.chance([260.0, 260.0], [30.0, 60.0]).tolist() == sorted(leads.chance([260.0, 260.0], [30.0, 60.0]))[::-1]


def test_both_models_must_agree():
    table = pd.DataFrame({"tg_steering_c": [210, 190, 210, 210], "tg_c": [210, 210, 190, 210], "nearest_measured": [0.4, 0.4, 0.4, 0.2]})
    assert leads.both_models_agree(table).index.tolist() == [0]


def test_best_of_each_group_is_kept():
    table = pd.DataFrame({"smiles": ["*Oc1ccc(*)c(CC)c1", "*Oc1ccc(*)c(CCC)c1", "*CC*"], "identity": ["a", "b", "c"],
                          "chance": [0.81, 0.95, 0.85]})
    like = scoring.fingerprints(table.smiles)
    close = DataStructs.TanimotoSimilarity(like[0], like[1]) >= 0.6
    kept = leads.one_per_group(table).identity.tolist()
    assert kept == (["b", "c"] if close else ["b", "c", "a"])


def test_page_agrees_with_the_settings_and_the_bar():
    page, c, r = (config.ROOT / "LEADS.md").read_text(), config.load(), read("lead_bar.json")
    limit, alike = c["leads"]["min_chance"], 1 - c["diversity"]["butina_distance_cutoff"]
    assert r["min_chance"] == limit
    names = {"random": "Random polymers", "rings": "New ring systems", "family": "New polymer families"}
    expected = [f"| {names[k]} | {r[k]['like_candidates']['called']:,} | {r[k]['like_candidates']['correct']:,} "
                f"({r[k]['like_candidates']['correct'] / r[k]['like_candidates']['called']:.0%}) |" for k in names]
    rich = [r[k]["hydrogen_rich"] for k in names]
    assert all(g["called"] == g["correct"] for g in rich)                       # "All of them passed"
    expected += [f"gave {rich[0]['called']}, {rich[1]['called']} and {rich[2]['called']} polymers", f"At least an {limit:.0%} chance",
                 f"Tg of at least {c['goal']['tg_min_c']:.0f} °C", f"similarity of {alike:.1f} or more", f"at least {c['tg_model']['unfamiliar_similarity']}.",
                 f"similarity of {leads.LIKE_CANDIDATES[0]} to {leads.LIKE_CANDIDATES[1]}", f"At most {c['leads']['checked_by_hand']} are checked"]
    assert not [text for text in expected if text not in page]


def test_crowding_counts_the_places_beside_each_bond():
    count = leads.crowding
    assert count("*c1ccc(*)cc1") == {"rings": 0, "hinge": 0}
    assert count("*c1ccc(*)c(C)c1") == {"rings": 1, "hinge": 0}
    assert count("*c1cc(C)c(*)cc1C")["rings"] == 2                          # one on each side
    assert count("*c1ccc(-c2c(C)cccc2*)c(C(C)(C)C)c1")["rings"] >= 3        # tert-butyl takes two places
    assert count("*Oc1c(C)cc(*)cc1C")["rings"] == 2                         # PPO, a commercial polymer
    assert count("*Oc1c(C)cc(-c2cc(C)c(*)c(C)c2)cc1C")["rings"] == 4        # blocked on both sides of the oxygen
    assert count("*Oc1ccc(C(C)(C)c2ccc(OC(*)=O)cc2)cc1") == {"rings": 0, "hinge": 0}
    assert count("*Oc1ccc(C(C)(C)c2ccc(OC(*)=O)cc2C(C)(C)C)cc1")["hinge"] == 2


def checks():
    return pd.read_csv(config.ROOT / "results" / "lead_checks.csv", keep_default_na=False)


def test_verdicts_follow_from_the_answers():
    table = checks()
    assert table["rank"].tolist() == list(range(1, len(table) + 1)) and (table.reason != "").all()
    answers = table[["room", "link", "monomers", "clean"]]
    assert ((answers == "yes").all(axis=1) == (table.lead == "yes")).all() and ((table.name != "") == (table.lead == "yes")).all()
    one_way = {entry["rank"] for entry in routes.load()["room_only_one_way"]}
    drawn = {r.rank for r in table.itertuples() if leads.has_room(r.smiles)}
    assert set(table["rank"][table.room == "yes"]) == drawn - one_way and one_way <= drawn


def test_each_lead_has_one_route():
    table = checks()
    assert {(r["name"], r["rank"], r["repeat_unit"]) for r in routes.load()["leads"]} == \
        set(table[table.lead == "yes"][["name", "rank", "smiles"]].itertuples(index=False, name=None))


def page():
    return (config.ROOT / "LEADS.md").read_text().replace("**", "")


def test_page_lists_the_leads():
    text, found = page(), read("leads.json")
    makers = {"loop": "Generator, `loop`", "conditioning_loop": "Generator, `conditioning_loop`", "genetic": "`genetic`"}
    rows = {}
    for r in found["leads"]:
        low, high = r["tg_c"] - r["tg_90_percent_range_c"], r["tg_c"] + r["tg_90_percent_range_c"]
        methods = "; ".join(makers[m] for m in sorted({f.rsplit("_", 1)[0] for f in r["found_by"]}))
        rows[r["name"]] = (f"| {r['name']} | {r['hydrogen_mass_fraction']:.1%} | {r['tg_c']:.0f} °C ({low:.0f}–{high:.0f}) | {r['chance']:.0%} | "
                           f"{r['tg_judge_c']:.0f} °C | {r['aromatic_atom_fraction']:.0%} | {r['steps_to_monomers']} | {methods} |")
    assert set(rows) == set(checks().query("lead == 'yes'").name)
    assert [name for name, row in rows.items() if text.count(row) != (2 if name in found["easiest"] else 1)] == []


def test_page_compares_with_known_materials():
    found = read("leads.json")
    whole, count = found["known"]["Polyethylene"]["mac_662_kev"], len(found["leads"])
    line = {l.split("|")[1].strip(): l for l in page().splitlines() if l.startswith("|")}
    for name, k in found["known"].items():
        assert line[name].startswith(f"| {name} | {k['hydrogen_mass_fraction']:.1%} |")
        assert line[name].endswith(f"| {k['aromatic_atom_fraction']:.0%} | {k['mac_662_kev'] / whole:.0%} |")

    def span(key, scale=1, digits=0):
        low, high = (f"{f(scale * r[key] for r in found['leads']):.{digits}f}" for f in (min, max))
        return low if low == high else f"{low}–{high}"
    assert line[f"The {count} leads"] == (
        f"| The {count} leads | {span('hydrogen_mass_fraction', 100, 1)}% | {span('tg_c')} °C, predicted | "
        f"{span('aromatic_atom_fraction', 100)}% | {span('mac_662_kev', 100 / whole)}% |")


def test_page_counts_each_step():
    text, steps, table, found = page(), read("lead_steps.json")["steps"], checks(), read("leads.json")["leads"]
    counts, roomy, passed = list(steps.values()), int((table.room == "yes").sum()), len(found)
    names = ["Dependable hits from all searches", "Both models agree, familiar to both", "At least an 80% chance", "Not in PI1M", "One per group"]
    methods = [{f.rsplit("_", 1)[0] for f in r["found_by"]} for r in found]
    generator, genetic = (sum(m in each for each in methods) for m in ("conditioning_loop", "genetic"))
    expected = [*(f"| {n} | {c:,} |" for n, c in zip(names, counts, strict=True)), f"| Room for the bonds to form | {roomy} |",
                f"| Can plausibly be made | {passed} |", f"Crowding removed {counts[-1] - roomy} of the {counts[-1]} groups",
                f"the other three questions removed {roomy - passed}", f"{generator} of {passed}, against {genetic} by the genetic method",
                f"about {passed - sum(r['chance'] for r in found):.0f} of the {passed} would turn out below 200"]
    assert len(table) == counts[-1] and not [e for e in expected if e not in text]
