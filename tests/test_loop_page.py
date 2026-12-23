"""LOOP.md must agree with the settings."""

from polyshield import config


def test_page_agrees_with_the_settings():
    page, c = (config.ROOT / "LOOP.md").read_text(), config.load()
    s, goal, ask = c["loop"], c["goal"], c["generator"]["request"]
    expected = [
        f"{s['rounds'] * s['samples_per_round']:,} strings per seed, in {s['rounds']} rounds of {s['samples_per_round']:,}",
        f"Choose the {s['chosen']} best", f"mixed with {s['chosen'] * s['reminders']} ordinary PI1M",
        f"low end of the {s['error_bar']:.0%} range",
        f"similarity of {1 - c['diversity']['butina_distance_cutoff']:.1f} or more",
        f"at least {goal['hydrogen_mass_fraction_min']:.0%} hydrogen and a Tg of at least {goal['tg_min_c']:.0f} °C",
        f"asked for {ask['hydrogen_mass_fraction']:.0%} hydrogen and {ask['tg_c']:.0f} °C",
        *(f"| `{arm}` |" for arm in s["arms"]),
    ]
    assert len(c["seeds"]) == 3 and "with three seeds" in page
    assert not [text for text in expected if text not in page]
