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


def test_chains_start_apart_and_folded_differently():
    mol, _ = simulate.strand(STYRENE, 60)
    folded = simulate.coils(mol, 3, seed=1)
    assert not np.allclose(cdist(folded[0], folded[0]), cdist(folded[1], folded[1]), atol=0.5)
    positions, box = simulate.spread_out(folded, seed=1)
    n = mol.GetNumAtoms()
    assert positions.min() > 0 and positions.max() < box
    for i in range(3):
        part = positions[i * n:(i + 1) * n]
        assert np.allclose(cdist(part, part), cdist(folded[i], folded[i]))     # turned, not stretched
        others = np.delete(positions, np.s_[i * n:(i + 1) * n], axis=0)
        assert cdist(part, others).min() >= 3.0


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


def test_page_matches_the_results():
    page = (config.ROOT / "SIMULATION.md").read_text()
    speed, liquids = (json.loads((config.ROOT / "results" / f"simulation_{k}.json").read_text()) for k in ("speed", "liquids"))
    rate = speed["nanoseconds_per_day"]["4 fs"]
    hours = 27 / rate * 24
    expected = [f"about {rate:.0f} nanoseconds a day", f"{speed['atoms']:,} atoms", f"came out at {speed['density_25_c']:.2f}",
                f"about {hours:.1f} hours", *(f"| about {runs * hours:.0f} hours |" for runs in (15, 21, 70))]
    for row in liquids:
        expected += [f"| {row['liquid']}, {row['celsius']} °C | {row['measured']:.3f} |", *(f"{v:.3f} (" for v in row["simulated"].values())]
        assert (row["celsius"], row["measured"]) == simulate.LIQUIDS[row["liquid"]][1:]
        assert list(row["simulated"]) == [simulate.OLDER_FORCE_FIELD, config.load()["simulation"]["force_field"]]
    assert [e for e in expected if e not in page] == []
