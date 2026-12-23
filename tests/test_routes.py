import pytest

from polyshield import config, leads, polymer, routes


def keys(monomers, link):
    return {polymer.key(s) for s in routes.polymers(monomers, link)}


def test_known_monomers_give_known_polymers():
    assert keys(["NCCCCCCN", "O=C(O)CCCCC(=O)O"], "amide") == {polymer.key("*NCCCCCCNC(=O)CCCCC(*)=O")}      # nylon 6,6
    assert keys(["Nc1ccc(C(=O)O)cc1"], "amide") == {polymer.key("*Nc1ccc(C(*)=O)cc1")}
    assert keys(["Brc1ccc(Br)cc1", "OB(O)c1ccc(B(O)O)cc1"], "ring") == {polymer.key("*c1ccc(*)cc1")}


def test_lopsided_units_can_join_more_than_one_way():
    assert len(keys(["Cc1cc(Br)ccc1Br"], "ring")) == 2                                      # head to tail, head to head
    assert len(keys(["Cc1cc(Br)ccc1Br", "OB(O)c1ccc(B(O)O)cc1"], "ring")) == 1              # the partner is symmetrical


def test_acid_chlorides_join_like_acids():
    acid, chloride = "O=C(O)CCCCC(=O)O", "O=C(Cl)CCCCC(=O)Cl"
    assert keys(["NCCCCCCN", acid], "amide") == keys(["NCCCCCCN", chloride], "amide")


def test_one_sequence_only_when_the_ends_are_alike():
    acids = "OB(O)c1ccc(B(O)O)cc1"
    assert routes.one_sequence(["Brc1ccc(Br)cc1", acids], "ring")
    assert not routes.one_sequence(["Cc1cc(Br)ccc1Br", acids], "ring")
    assert routes.one_sequence(["Nc1ccc(C(=O)O)c(C)c1"], "amide")


def test_a_monomer_needs_two_places_to_join():
    with pytest.raises(ValueError):
        routes.opened("Brc1ccccc1", "ring")


def test_every_route_gives_its_lead_with_room_either_way():
    for lead in routes.load()["leads"]:
        link = routes.REACTIONS[lead["joined_by"]][0]
        made = routes.polymers([m["smiles"] for m in lead["monomers"]], link)
        assert polymer.key(lead["repeat_unit"]) in {polymer.key(s) for s in made}, lead["name"]
        assert all(leads.has_room(s) for s in made), lead["name"]


def test_the_ones_turned_down_for_direction_really_have_room_only_one_way():
    for entry in routes.load()["room_only_one_way"]:
        made = routes.polymers([m for m in entry["monomers"]], "ring")
        assert polymer.key(entry["repeat_unit"]) in {polymer.key(s) for s in made}
        assert leads.has_room(entry["repeat_unit"]) and not all(leads.has_room(s) for s in made)


def test_steps_and_starting_compounds_are_complete():
    data = routes.load()
    used = {name for lead in data["leads"] for m in lead["monomers"] for name in m["from"]}
    assert used == set(data["starting_compounds"]) and all(c["pubchem"] > 0 for c in data["starting_compounds"].values())
    assert all(len(m["steps"]) <= 5 for lead in data["leads"] for m in lead["monomers"])


def test_page_is_up_to_date():
    assert (config.ROOT / "ROUTES.md").read_text() == routes.page()
