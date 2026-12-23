"""Simulate a block of polymer atom by atom (molecular dynamics).

    python -m polyshield.simulate liquids    compare two liquids with their measured densities (about 5 minutes)
    python -m polyshield.simulate speed      time a block of polystyrene and compare its density (about 10 minutes)

The forces come from the OpenFF force field, with charges from its AM1-BCC neural network. Needs the
extra packages: uv sync --extra md
"""

import json
import sys
import time

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from . import config, polymer

GRAMS_PER_CM3 = 1.66053907          # one dalton per cubic angstrom

# Liquids built like parts of the leads: repeat unit (hydrogen goes on both ends), temperature, measured density (PubChem)
LIQUIDS = {"Ethylbenzene": ("*CC(*)c1ccccc1", 25, 0.8626), "tert-Butylbenzene": ("*CC(C)(C)c1ccc(*)cc1", 20, 0.8665)}
OLDER_FORCE_FIELD = "openff-2.2.1.offxml"


def strand(smiles, atoms):
    """A chain of at least `atoms` atoms with hydrogen at both ends. Returns (molecule, number of units)."""
    unit = Chem.MolFromSmiles(smiles)
    size = Chem.AddHs(unit).GetNumAtoms() - 2
    units = max(1, -(-(atoms - 2) // size))
    n, tips = unit.GetNumAtoms(), polymer.ends(unit)
    edit = Chem.RWMol()
    for _ in range(units):
        edit.InsertMol(unit)
    (first, head, bond), (last, tail, _) = tips
    for i in range(units - 1):
        edit.AddBond(i * n + tail, (i + 1) * n + head, bond)
    for i in reversed(range(units)):
        for index in sorted((first, last), reverse=True):
            edit.RemoveAtom(i * n + index)
    mol = edit.GetMol()
    for atom in mol.GetAtoms():
        atom.SetNoImplicit(False)
        atom.SetNumExplicitHs(0)
    Chem.SanitizeMol(mol)
    mol = Chem.AddHs(mol)
    # Number each hydrogen right after its own atom. The graphics chip handles atoms in blocks of neighbors.
    order = [i for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1
             for i in (atom.GetIdx(), *(n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() == 1))]
    return Chem.RenumberAtoms(mol, order), units


def coils(mol, count, seed):
    """Copies of the chain, each folded at random, with random handedness where none is set."""
    mol, settings = Chem.Mol(mol), AllChem.ETKDGv3()
    settings.randomSeed, settings.useRandomCoords, settings.maxIterations, settings.numThreads = seed, True, 5, 3
    if len(AllChem.EmbedMultipleConfs(mol, count, settings)) != count:
        raise ValueError("could not fold every chain")
    return [c.GetPositions() for c in mol.GetConformers()]


def density(system_mass, volume_nm3):
    """Grams per cubic centimetre, from daltons and cubic nanometres."""
    return system_mass / (volume_nm3 * 1000) * GRAMS_PER_CM3


def spread_out(folded, seed, gap=3.0):
    """Turn each coil at random and put it in its own cell of a cubic box, in angstroms. Nothing overlaps."""
    rng = np.random.default_rng(seed)
    turned = []
    for c in folded:
        turn, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        turned.append((c - c.mean(0)) @ (turn * np.sign(np.linalg.det(turn))))
    cell = 2 * max(np.abs(c).max() for c in turned) + gap
    side = int(np.ceil(len(folded) ** (1 / 3)))
    corners = [np.array(p) for p in np.ndindex(side, side, side)][:len(folded)]
    return np.concatenate([c + (p + 0.5) * cell for c, p in zip(turned, corners)]), side * cell


def prepare(smiles, settings, seed):
    """The force field, starting positions and box for a block of chains."""
    from openff.toolkit import ForceField, Molecule, Topology
    from openff.units import unit as u

    mol, units = strand(smiles, settings["atoms_per_chain"])
    positions, box = spread_out(coils(mol, settings["chains"], seed), seed)
    chain = Molecule.from_rdkit(mol, allow_undefined_stereo=True, hydrogens_are_explicit=True)
    chain.assign_partial_charges(settings["charges"])
    topology = Topology.from_molecules([chain] * settings["chains"])
    topology.box_vectors = np.eye(3) * box * u.angstrom
    field = ForceField(settings["force_field"])
    system = field.create_openmm_system(topology, charge_from_molecules=[chain])
    return {"system": system, "topology": topology.to_openmm(), "positions": positions / 10, "box": box / 10,
            "atoms": len(positions), "units": units}


def heavier_hydrogens(system, topology, dalton=3.0):
    """Move mass from each heavy atom to its hydrogens. This allows longer time steps and changes no average property."""
    from openmm import unit
    for bond in topology.bonds():
        h, other = sorted(bond, key=lambda a: a.element.mass)
        if h.element.symbol == "H":
            moved = dalton * unit.dalton - system.getParticleMass(h.index)
            system.setParticleMass(h.index, dalton * unit.dalton)
            system.setParticleMass(other.index, system.getParticleMass(other.index) - moved)


class Block:
    """A running simulation of one block of polymer."""

    def __init__(self, smiles, settings, seed):
        import openmm as mm
        from openmm import app, unit
        self.unit, built = unit, prepare(smiles, settings, seed)
        system, self.atoms, self.units = built["system"], built["atoms"], built["units"]
        self.mass = sum(system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(self.atoms))
        heavier_hydrogens(system, built["topology"])
        self.barostat = mm.MonteCarloBarostat(1.0, 300.0, 10)
        self.barostat.setRandomNumberSeed(seed)
        system.addForce(self.barostat)
        self.motion = mm.LangevinMiddleIntegrator(300.0, 1.0, 0.001)
        self.motion.setRandomNumberSeed(seed)
        self.run = app.Simulation(built["topology"], system, self.motion, mm.Platform.getPlatformByName(settings["platform"]))
        self.run.context.setPositions(built["positions"])
        self.run.minimizeEnergy(maxIterations=2000)

    def density(self):
        volume = self.run.context.getState().getPeriodicBoxVolume().value_in_unit(self.unit.nanometer**3)
        return density(self.mass, volume)

    def refit(self):
        """Match the grid for long-range charges to the present box.

        The grid is otherwise fixed at the start, when the chains are far apart, and is then much finer and
        slower than needed.
        """
        box = self.run.context.getState().getPeriodicBoxVectors()
        self.run.system.setDefaultPeriodicBoxVectors(*box)
        self.run.context.reinitialize(preserveState=True)

    def grid(self):
        force = next(f for f in self.run.system.getForces() if f.getName() == "Nonbonded force")
        return force.getPMEParametersInContext(self.run.context)[1:]

    def go(self, picoseconds, celsius, bar=1.0, femtoseconds=4.0):
        """Run at one temperature and pressure. Returns the density every picosecond."""
        kelvin, context = celsius + 273.15, self.run.context
        self.motion.setTemperature(kelvin)
        self.motion.setStepSize(femtoseconds / 1000)
        context.setParameter(self.barostat.Temperature(), kelvin)
        context.setParameter(self.barostat.Pressure(), bar)
        found = []
        for _ in range(int(picoseconds)):
            self.run.step(round(1000 / femtoseconds))
            found.append(self.density())
        return found

    def speed(self, seconds, celsius, femtoseconds):
        """Nanoseconds simulated per day."""
        self.go(1, celsius, femtoseconds=femtoseconds)
        start, done = time.time(), 0
        while time.time() - start < seconds:
            self.go(1, celsius, femtoseconds=femtoseconds)
            done += 1
        return done / 1000 / (time.time() - start) * 86400


def settle(block, scale=1.0, say=lambda text: None):
    """Squeeze the block hard and let it relax, hot and cold in turn, until it is packed like a real polymer.

    A simplified form of the 21-step method of Larsen et al. (Macromolecules 2011, 44, 6944), which rises to
    50,000 bar and comes back to 1 bar. `scale` shortens every step.
    """
    block.go(3, 330, femtoseconds=1.0)
    block.go(10, 330, 1000, 2.0)
    block.refit()
    for bar, picoseconds in ((1000, 50), (30000, 50), (50000, 50), (25000, 10), (5000, 10), (500, 10)):
        block.go(picoseconds * scale, 330, bar, 2.0)
        found = block.go(picoseconds * scale, 25, bar, 2.0)
        say(f"{bar} bar: density {found[-1]:.2f}")
    block.go(20 * scale, 330, 1, 2.0)
    block.refit()


def liquid_density(smiles, celsius, settings):
    size = simple_size(smiles)
    block = Block(smiles, {**settings, "chains": 2700 // size, "atoms_per_chain": size}, seed=1)
    block.go(2, celsius, femtoseconds=1.0)
    block.go(20, 100, 1000, 2.0)
    block.refit()
    block.go(20, 60)
    block.refit()
    block.go(60, celsius)
    return float(np.mean(block.go(200, celsius)))


def simple_size(smiles):
    """Atoms in one repeat unit with a hydrogen on each end."""
    return Chem.AddHs(Chem.MolFromSmiles(smiles)).GetNumAtoms()


def liquid_test(settings):
    rows = []
    for name, (smiles, celsius, measured) in LIQUIDS.items():
        found = {field: liquid_density(smiles, celsius, {**settings, "force_field": field})
                 for field in (OLDER_FORCE_FIELD, settings["force_field"])}
        rows.append({"liquid": name, "celsius": celsius, "measured": measured, "simulated": found})
        print(rows[-1], flush=True)
    return rows


def speed_test(settings):
    """Time a block of polystyrene, and see how close it gets to its measured density after a short settling."""
    say = lambda text: print(f"{time.time() - start:6.0f} s  {text}", flush=True)
    start = time.time()
    block = Block("*CC(*)c1ccccc1", settings, seed=1)
    say(f"built {block.atoms} atoms, {block.units} units per chain")
    settle(block, 1.0, say)
    say(f"charge grid {block.grid()}")
    rate = {f"{step:g} fs": block.speed(15, 330, step) for step in (2.0, 4.0)}
    say(f"nanoseconds per day: {rate}")
    for _ in range(5):
        say(f"330 C: density {np.mean(block.go(100, 330)):.3f}")
    for celsius in range(280, 25, -50):
        say(f"{celsius} C: density {np.mean(block.go(50, celsius)[-25:]):.3f}")
    found = block.go(50, 25)
    say(f"25 C: density {np.mean(found[-20:]):.3f}")
    return {"atoms": block.atoms, "units_per_chain": block.units, "nanoseconds_per_day": rate,
            "density_25_c": float(np.mean(found[-20:])), "minutes": (time.time() - start) / 60}


if __name__ == "__main__":
    kind = sys.argv[1]
    outcome = {"speed": speed_test, "liquids": liquid_test}[kind](config.load()["simulation"])
    (config.ROOT / "results" / f"simulation_{kind}.json").write_text(json.dumps(outcome, indent=2) + "\n")
    print(json.dumps(outcome, indent=2))
