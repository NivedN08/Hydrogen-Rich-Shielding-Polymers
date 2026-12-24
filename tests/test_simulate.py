"""The simulated block must be the polymer it is meant to be, with nothing overlapping at the start."""

import json

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from scipy.spatial.distance import cdist

from polyshield import config, simulate

STYRENE = "*CC(*)c1ccccc1"


def test_strand_is_the_right_molecule():
    mol, units = simulate.strand("*CC*", 20)
    assert units == 3 and CalcMolFormula(mol) == "C6H14"                    # hexane: three CH2CH2 units and two end hydrogens
    mol, units = simulate.strand(STYRENE, 600)
    assert CalcMolFormula(mol) == f"C{8 * units}H{8 * units + 2}" and 600 <= mol.GetNumAtoms() < 616
    assert len(Chem.GetMolFrags(mol)) == 1


def test_strand_keeps_nitrogen_hydrogens():
    mol, _ = simulate.strand("*NCCCCCC(*)=O", 30)
    assert CalcMolFormula(mol) == "C12H24N2O2"


def test_every_lead_can_be_built():
    from polyshield import routes
    for lead in routes.load()["leads"]:
        unit = Chem.AddHs(Chem.MolFromSmiles(lead["repeat_unit"]))
        mol, units = simulate.strand(lead["repeat_unit"], 300)
        assert mol.GetNumAtoms() == units * (unit.GetNumAtoms() - 2) + 2, lead["name"]


@pytest.mark.parametrize("smiles, units", [(STYRENE, 12), ("*CC(C)(C)c1ccc(*)cc1", 1), ("*Nc1ccc(C(*)=O)cc1", 6)])
def test_grown_chain_is_the_same_molecule(smiles, units):
    mol = simulate.strand(smiles, units * (Chem.AddHs(Chem.MolFromSmiles(smiles)).GetNumAtoms() - 2) + 2)[0]
    at = simulate.grow(smiles, units, np.random.default_rng(1))
    assert len(at) == mol.GetNumAtoms()
    apart = cdist(at, at)
    bonded = np.zeros_like(apart, bool)
    for b in mol.GetBonds():
        bonded[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] = bonded[b.GetEndAtomIdx(), b.GetBeginAtomIdx()] = True
        assert 0.9 < apart[b.GetBeginAtomIdx(), b.GetEndAtomIdx()] < 1.7        # every bond joins the right two atoms
    assert apart[~bonded & ~np.eye(len(at), dtype=bool)].min() > 1.4            # and nothing else touches


def test_chains_differ_and_start_apart():
    rng, box = np.random.default_rng(1), 70
    chains = [simulate.grow(STYRENE, 8, rng) for _ in range(4)]
    assert not np.allclose(cdist(chains[0], chains[0]), cdist(chains[1], chains[1]), atol=0.5)
    at, n = simulate.pack(chains, box, rng), len(chains[0])
    for i in range(4):
        part, others = at[i * n:(i + 1) * n], np.delete(at, np.s_[i * n:(i + 1) * n], axis=0)
        assert np.allclose(cdist(part, part), cdist(chains[i], chains[i]))      # turned, not stretched
        gap = part[:, None] - others[None]
        assert np.linalg.norm(gap - box * np.round(gap / box), axis=2).min() >= 2.0     # also across the box edge


def test_a_bond_through_a_ring_is_found():
    ring = Chem.MolFromSmiles("c1ccccc1.CC")
    turn = np.arange(6) * np.pi / 3
    flat = np.stack([1.39 * np.cos(turn), 1.39 * np.sin(turn), 0 * turn], 1)
    bond = np.array([[0.2, 0, -0.75], [0.2, 0, 0.75]])
    assert simulate.pierced(ring, np.concatenate([flat, bond]))
    assert not simulate.pierced(ring, np.concatenate([flat, bond + [3, 0, 0]]))         # passes beside the ring
    assert not simulate.pierced(ring, np.concatenate([flat, bond + [0, 0, 2]]))         # sits above the ring
    assert simulate.pierced(ring, np.concatenate([flat, bond + [20, 0, 0]]), box=20)    # through it from the next box


def test_density_units():
    assert simulate.density(1000 * 18.015, 29.915) == pytest.approx(1.0, abs=0.001)       # 1,000 waters fill 29.9 nm3


def test_forces_are_neutral_and_mass_is_kept():
    pytest.importorskip("openff.toolkit")
    from openmm import NonbondedForce, unit
    settings = {**config.load()["simulation"], "chains": 2, "atoms_per_chain": 60}
    built = simulate.prepare(STYRENE, settings, seed=1)
    system = built["system"]
    masses = lambda: [system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(system.getNumParticles())]
    before = masses()
    simulate.heavier_hydrogens(system, built["topology"])
    assert system.getNumParticles() == built["atoms"] and sum(masses()) == pytest.approx(sum(before))
    assert min(masses()) == pytest.approx(3.0)
    force = next(f for f in system.getForces() if isinstance(f, NonbondedForce))
    charge = sum(force.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(built["atoms"]))
    assert charge == pytest.approx(0, abs=1e-3)


def charges(mol, model=None):
    from openff.toolkit import Molecule
    chain = Molecule.from_rdkit(mol, allow_undefined_stereo=True, hydrogens_are_explicit=True)
    name = config.load()["simulation"]["charges"]
    chain.assign_partial_charges(name) if model == "library" else simulate.assign_charges(chain, name)
    return chain.partial_charges.m


def test_shortcut_gives_the_library_charges():
    pytest.importorskip("openff.toolkit")
    from polyshield import routes
    kapton = next(k["smiles"] for k in config.load()["simulation"]["known"] if k["name"] == "kapton")
    leads = [lead["repeat_unit"] for lead in routes.load()["leads"] if lead["name"] in ("L3", "L15", "L34")]
    assert len(leads) == 3
    for smiles in (kapton, STYRENE, "*NCCCCCC(*)=O", *leads):
        mol = simulate.strand(smiles, 10)[0]                                                # one repeat unit
        assert np.array_equal(charges(mol), charges(mol, "library")), smiles
    charged = Chem.AddHs(Chem.MolFromSmiles("CC(=O)[O-]"))                                  # here the search matters
    oxygens = charges(charged)[2:4]
    assert np.array_equal(charges(charged), charges(charged, "library")) and oxygens[0] == pytest.approx(oxygens[1], abs=1e-3)


def test_library_scores_uncharged_forms_lowest():
    """The reason the search can be skipped for chains drawn without charges."""
    types = pytest.importorskip("openff.nagl.utils._types").ResonanceType._registry
    assert {v.energy for k, v in types.items() if k.formal_charge == 0} == {0.0}
    assert min(v.energy for k, v in types.items() if k.formal_charge != 0) > 0


def test_every_known_polymer_gets_charges_at_full_length():
    pytest.importorskip("openff.toolkit")
    settings = config.load()["simulation"]
    for known in settings["known"]:
        found = charges(simulate.strand(known["smiles"], settings["atoms_per_chain"])[0])
        assert len(found) >= settings["atoms_per_chain"] and abs(found.sum()) < 1e-3, known["name"]


def test_building_gives_up_instead_of_looping(monkeypatch):
    monkeypatch.setattr(simulate, "pierced", lambda *args: True)
    with pytest.raises(ValueError, match="clean chains"):
        simulate.prepare(STYRENE, {"atoms_per_chain": 60, "chains": 2}, seed=1)


class SlowLiquid:
    """Stands in for a simulation: a gas that takes `needed` picoseconds of squeezing to become a liquid."""

    def __init__(self, needed, drift=0.0):
        self.needed, self.drift, self.squeezed, self.time = needed, drift, 0, 0

    def density(self):
        return 0.05 * 17 ** min(1, self.squeezed / self.needed) + self.drift * self.time

    def go(self, picoseconds, celsius, bar=1.0, femtoseconds=4.0):
        found = []
        for _ in range(int(picoseconds)):
            self.squeezed += bar > 1
            self.time += bar == 1
            found.append(self.density())
        return found


def test_liquid_is_only_measured_once_settled(monkeypatch):
    make = lambda **kind: monkeypatch.setattr(simulate.Block, "build", classmethod(lambda cls, *a, **k: SlowLiquid(**kind)))
    make(needed=420)
    assert simulate.liquid_density(STYRENE, 25, {}) == pytest.approx(0.85)
    make(needed=100, drift=0.001)
    with pytest.raises(ValueError, match="still changing"):
        simulate.liquid_density(STYRENE, 25, {})


def test_grid_is_matched_again_when_the_block_expands():
    block = simulate.Block.__new__(simulate.Block)
    from types import SimpleNamespace as Fake
    sizes, fits = iter([1.05, 1.0, 0.85, 0.80, 0.75, 0.95]), []
    now = [1.0]
    block.context, block.motion = Fake(setParameter=lambda *a: None), Fake(
        setTemperature=lambda k: None, setStepSize=lambda f: None, step=lambda n: now.__setitem__(0, next(sizes)))
    block.barostat = Fake(Temperature=lambda: "t", Pressure=lambda: "p")
    block.fitted, block.density = 1.0, lambda: now[0]
    block.refit = lambda: (fits.append(now[0]), setattr(block, "fitted", now[0]))
    block.go(6, 25)
    assert fits == [0.85, 0.75, 0.95]


def test_page_matches_the_results():
    page = (config.ROOT / "SIMULATION.md").read_text()
    speed, liquids = (json.loads((config.ROOT / "results" / f"simulation_{k}.json").read_text()) for k in ("speed", "liquids"))
    rate = speed["nanoseconds_per_day"][f"{config.load()['simulation']['femtoseconds']:g} fs"]
    hours = 27 / rate * 24
    expected = [f"about {rate:.0f} nanoseconds a day", f"{speed['atoms']:,} atoms", f"came out at {speed['density_25_c']:.2f}",
                f"about {hours:.1f} hours", *(f"| about {runs * hours:.0f} hours |" for runs in (15, 21, 70))]
    two, four = (speed["hot_steps"][k]["density"] for k in ("2 fs", "4 fs"))
    assert four == pytest.approx(two, rel=0.005)                                            # "the same density"
    steps = json.loads((config.ROOT / "results" / "simulation_steps.json").read_text())
    tries = {fs: [n for r in steps if r["femtoseconds"] == fs for n in r["picoseconds_before_crash"]] for fs in (4.0, 2.0)}
    crashed = {fs: sum(n < steps[0]["stopped_at"] for n in found) for fs, found in tries.items()}
    expected += [f"about {speed['nanoseconds_per_day']['4 fs']:.0f} nanoseconds a day)",
                 f"4 femtoseconds crashed in {crashed[4.0]} of {len(tries[4.0])} tries and 2 femtoseconds in {crashed[2.0]} of {len(tries[2.0])}"]
    for row in liquids:
        expected += [f"| {row['liquid']}, {row['celsius']} °C | {row['measured']:.3f} |", *(f"{v:.3f} (" for v in row["simulated"].values())]
        assert (row["celsius"], row["measured"]) == simulate.LIQUIDS[row["liquid"]][1:]
        assert list(row["simulated"]) == [simulate.OLDER_FORCE_FIELD, config.load()["simulation"]["force_field"]]
    assert [e for e in expected if e not in page] == []
