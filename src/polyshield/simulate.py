"""Simulate a block of polymer atom by atom (molecular dynamics).

    python -m polyshield.simulate liquids    compare two liquids with their measured densities (about 5 minutes)
    python -m polyshield.simulate speed      time a block of polystyrene and compare its density (about 10 minutes)

The forces come from the OpenFF force field, with charges from its AM1-BCC neural network. Needs the
extra packages: uv sync --extra md
"""

import json
import sys
import tempfile
import time
from contextlib import nullcontext
from pathlib import Path
from unittest.mock import patch

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

from . import config, polymer

GRAMS_PER_CM3 = 1.66053907          # one dalton per cubic angstrom
START_DENSITY = 0.05                # chains start far apart, then get squeezed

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
    return Chem.RenumberAtoms(mol, hydrogens_next(mol)), units


def hydrogens_next(mol):
    """An atom order with each hydrogen right after the atom that carries it."""
    return [i for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1
            for i in (atom.GetIdx(), *(n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() == 1))]


def pierced(mol, positions, box=1e9):
    """Whether any bond passes through a ring. Real chains can't do this, and simulation can't undo it.

    `positions` holds one or more copies of the molecule, in a periodic cubic box of side `box`. All in angstroms.
    """
    atoms = mol.GetNumAtoms()
    copies = [k * atoms for k in range(len(positions) // atoms)]
    bonds = np.array([(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()])
    bonds = np.concatenate([bonds + k for k in copies])
    along = positions[bonds[:, 1]] - positions[bonds[:, 0]]
    for ring in [[i + k for i in ring] for k in copies for ring in Chem.GetSymmSSSR(mol) if len(ring) <= 8]:
        corners = positions[ring]
        middle = corners.mean(0)
        normal = np.linalg.svd(corners - middle)[2][2]
        start = positions[bonds[:, 0]] - middle
        start -= box * np.round(start / box)
        a, b = start @ normal, (start + along) @ normal
        crosses = (a * b < 0) & ~np.isin(bonds, ring).any(1)
        if not crosses.any():
            continue
        share = (a[crosses] / (a[crosses] - b[crosses]))[:, None]
        point = start[crosses] + share * along[crosses]
        if (np.linalg.norm(point, axis=1) < np.linalg.norm(corners - middle, axis=1).min()).any():
            return True
    return False


def pieces(smiles, count, seed):
    """Shapes of one repeat unit: its atom positions, where it joins at each end, and the direction of each join."""
    mol = Chem.MolFromSmiles(smiles)
    (first, head, _), (last, tail, _) = polymer.ends(mol)
    for index in (first, last):                     # stand-ins for the rest of the chain
        mol.GetAtomWithIdx(index).SetAtomicNum(9)
    full = Chem.AddHs(mol)
    if not len(AllChem.EmbedMultipleConfs(full, count, randomSeed=seed)):
        raise ValueError(f"could not shape {smiles}")
    order = [i for i in hydrogens_next(full) if i not in (first, last)]
    beside = lambda atom: [k for k, i in enumerate(order) if i == atom or full.GetBondBetweenAtoms(i, atom)]
    found = []
    for shape in full.GetConformers():
        at = shape.GetPositions()
        found.append({"at": at[order], "head": at[head], "tail": at[tail], "near_head": beside(head), "near_tail": beside(tail),
                      "back": at[first] - at[head], "on": at[last] - at[tail]})
    return found, order.index(head), order.index(tail)


def turn(start, end, rng):
    """A rotation that takes one direction to another, with a random twist about it."""
    def frame(direction, helper):
        x = direction / np.linalg.norm(direction)
        y = np.cross(x, helper)
        y /= np.linalg.norm(y)
        return np.stack([x, y, np.cross(x, y)])
    return frame(start, rng.normal(size=3)).T @ frame(end, rng.normal(size=3))


def grow(smiles, units, rng, closest=1.5, bond=1.45):
    """One chain built unit by unit with random twists. A unit that comes too close to an earlier one is tried again.

    Returns positions in the same order as `strand`, in angstroms.
    """
    shapes, head, tail = pieces(smiles, 20, int(rng.integers(1, 2**31 - 1)))
    chain = []
    for _ in range(1000 * units):
        if len(chain) == units:
            break
        shape = shapes[rng.integers(len(shapes))]
        if not chain:
            chain.append(shape)
            tries = 0
            continue
        last = chain[-1]
        spin = turn(shape["back"], -last["on"], rng)
        move = lambda points: (points - shape["head"]) @ spin + last["tail"] + bond * last["on"] / np.linalg.norm(last["on"])
        new = {**shape, "at": move(shape["at"]), "head": move(shape["head"]), "tail": move(shape["tail"]), "on": shape["on"] @ spin}
        gaps = cdist(np.concatenate([c["at"] for c in chain]), new["at"])
        before = sum(len(c["at"]) for c in chain[:-1])
        gaps[np.ix_([before + k for k in last["near_tail"]], shape["near_head"])] = np.inf
        if gaps.min() >= closest:
            chain.append(new)
            tries = 0
        else:
            tries += 1
            if tries > 40:                          # boxed in: step back and try another way
                chain.pop()
                tries = 20                          # step back further if this does not help soon
    if len(chain) < units:
        raise ValueError(f"could not grow a chain of {smiles}")
    # A hydrogen on each end, right after the atom that carries it
    starts = np.cumsum([0] + [len(c["at"]) for c in chain])
    caps = [(starts[-2] + tail, chain[-1]["tail"], chain[-1]["on"]), (head, chain[0]["head"], chain[0]["back"])]
    chain = np.concatenate([c["at"] for c in chain])
    for index, at, way in sorted(caps, key=lambda c: -c[0]):
        chain = np.insert(chain, index + 1, at + 1.09 * way / np.linalg.norm(way), axis=0)
    return chain


def pack(chains, box, rng, closest=2.0):
    """Put chains at random places in a periodic cubic box, none closer than `closest`. All in angstroms."""
    placed = []
    for chain in chains:
        for _ in range(2000):
            spin = turn(rng.normal(size=3), rng.normal(size=3), rng)
            at = (chain - chain.mean(0)) @ spin + rng.uniform(0, box, 3)
            if not placed or cKDTree(np.concatenate(placed) % box, boxsize=box).query(at % box)[0].min() >= closest:
                placed.append(at)
                break
        else:
            raise ValueError("could not fit the chains in the box")
    return np.concatenate(placed)


def density(system_mass, volume_nm3):
    """Grams per cubic centimetre, from daltons and cubic nanometres."""
    return system_mass / (volume_nm3 * 1000) * GRAMS_PER_CM3


def assign_charges(chain, model):
    """Give each atom of an OpenFF molecule its partial charge.

    The charge model needs each atom's formal charge, averaged over the lowest-energy ways to arrange the electrons.
    The library lists every arrangement to find them, which never finishes for a long polyimide chain. It scores every
    arrangement with charged atoms above every one without, so for a chain drawn without charges the average is zero
    and the search can be skipped. The charges come out identical.
    """
    uncharged = all(atom.formal_charge.m == 0 for atom in chain.atoms)
    search = "openff.nagl.utils.resonance.enumerate_resonance_forms"      # finding none means "use the charges as drawn"
    with patch(search, lambda *args, **kwargs: []) if uncharged else nullcontext():
        chain.assign_partial_charges(model)


def prepare(smiles, settings, seed):
    """The force field, starting positions and box for a block of chains."""
    from openff.toolkit import ForceField, Molecule, Topology
    from openff.units import unit as u

    mol, units = strand(smiles, settings["atoms_per_chain"])
    rng = np.random.default_rng(seed)
    chains = []
    for _ in range(20 * settings["chains"]):
        chain = grow(smiles, units, rng)
        if not pierced(mol, chain):
            chains.append(chain)
        if len(chains) == settings["chains"]:
            break
    else:
        raise ValueError(f"could not grow enough clean chains of {smiles}")
    mass = settings["chains"] * sum(a.GetMass() for a in mol.GetAtoms())
    box = (mass * GRAMS_PER_CM3 / START_DENSITY) ** (1 / 3)
    positions = pack(chains, box, rng)
    chain = Molecule.from_rdkit(mol, allow_undefined_stereo=True, hydrogens_are_explicit=True)
    assign_charges(chain, settings["charges"])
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

    def __init__(self, system, positions, platform, seed):
        import openmm as mm
        from openmm import unit
        self.unit, self.system, self.seed, self.platform = unit, system, seed, platform
        self.atoms = system.getNumParticles()
        self.mass = sum(system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(self.atoms))
        self.barostat = next(f for f in system.getForces() if isinstance(f, mm.MonteCarloBarostat))
        self.motion = mm.LangevinMiddleIntegrator(300.0, 1.0, 0.001)
        self.motion.setRandomNumberSeed(seed)
        self.context = mm.Context(system, self.motion, mm.Platform.getPlatformByName(platform))
        if positions is not None:
            self.context.setPositions(positions)
        self.fitted = self.density()

    @classmethod
    def build(cls, smiles, settings, seed):
        """Fold the chains, spread them out and remove any strain."""
        import openmm as mm
        built = prepare(smiles, settings, seed)
        heavier_hydrogens(built["system"], built["topology"])
        barostat = mm.MonteCarloBarostat(1.0, 300.0, 25)
        barostat.setRandomNumberSeed(seed)
        built["system"].addForce(barostat)
        block = cls(built["system"], built["positions"], settings["platform"], seed)
        mm.LocalEnergyMinimizer.minimize(block.context, maxIterations=2000)
        return block

    def save(self, folder):
        """Keep what is needed to carry on later. The system file is written once."""
        import openmm as mm
        folder.mkdir(parents=True, exist_ok=True)
        state = self.context.getState(getPositions=True, getVelocities=True)
        for name, thing in (("system.xml", self.system), ("state.xml", state)):
            if name == "state.xml" or not (folder / name).exists():
                (folder / "part").write_text(mm.XmlSerializer.serialize(thing))
                (folder / "part").replace(folder / name)

    @classmethod
    def load(cls, folder, platform, seed):
        import openmm as mm
        system, state = (mm.XmlSerializer.deserialize((folder / f"{n}.xml").read_text()) for n in ("system", "state"))
        system.setDefaultPeriodicBoxVectors(*state.getPeriodicBoxVectors())
        block = cls(system, None, platform, seed)
        block.context.setPeriodicBoxVectors(*state.getPeriodicBoxVectors())
        block.context.setPositions(state.getPositions())
        block.context.setVelocities(state.getVelocities())
        return block

    def rings_are_clear(self, smiles, atoms_per_chain):
        """Whether no bond passes through a ring anywhere in the block."""
        state, angstrom = self.context.getState(getPositions=True), self.unit.angstrom
        at = state.getPositions(asNumpy=True).value_in_unit(angstrom)
        return not pierced(strand(smiles, atoms_per_chain)[0], at, state.getPeriodicBoxVectors()[0][0].value_in_unit(angstrom))

    def density(self):
        volume = self.context.getState().getPeriodicBoxVolume().value_in_unit(self.unit.nanometer**3)
        return density(self.mass, volume)

    def refit(self):
        """Set the simulation up afresh for the present box size.

        The grid for long-range charges is otherwise fixed at the start, when the chains are far apart. As the
        block shrinks, that makes it several times slower, and it crashed in tests under high pressure. When the
        block expands again, the old grid is too coarse.
        """
        self.system.setDefaultPeriodicBoxVectors(*self.context.getState().getPeriodicBoxVectors())
        self.seed += 100_000                        # new random numbers, not the same ones again
        self.motion.setRandomNumberSeed(self.seed)
        self.context.reinitialize(preserveState=True)
        self.fitted = self.density()

    def celsius(self):
        """The temperature the atoms are actually moving at."""
        energy = self.context.getState(getEnergy=True).getKineticEnergy().value_in_unit(self.unit.kilojoule_per_mole)
        return 2 * energy / ((3 * self.atoms - self.system.getNumConstraints()) * 0.0083144626) - 273.15

    def grid(self):
        force = next(f for f in self.system.getForces() if f.getName() == "Nonbonded force")
        return force.getPMEParametersInContext(self.context)[1:]

    def go(self, picoseconds, celsius, bar=1.0, femtoseconds=4.0):
        """Run at one temperature and pressure. Returns the density every picosecond."""
        kelvin, context = celsius + 273.15, self.context
        self.motion.setTemperature(kelvin)
        self.motion.setStepSize(femtoseconds / 1000)
        context.setParameter(self.barostat.Temperature(), kelvin)
        context.setParameter(self.barostat.Pressure(), bar)
        found = []
        for _ in range(int(picoseconds)):
            self.motion.step(round(1000 / femtoseconds))
            found.append(self.density())
            if abs(found[-1] / self.fitted - 1) > 0.1:
                self.refit()
        return found

    def speed(self, seconds, celsius, femtoseconds):
        """Nanoseconds simulated per day."""
        self.go(1, celsius, femtoseconds=femtoseconds)
        start, done = time.time(), 0
        while time.time() - start < seconds:
            self.go(1, celsius, femtoseconds=femtoseconds)
            done += 1
        return done / 1000 / (time.time() - start) * 86400


def settle(block, hot, scale=1.0, say=lambda text: None):
    """Squeeze the block hard and let it relax, hot and cold in turn, until it is packed like a real polymer.

    A simplified form of the 21-step method of Larsen et al. (Macromolecules 2011, 44, 6944), which rises to
    50,000 bar and comes back to 1 bar. `scale` shortens every step.
    """
    block.go(3, hot, femtoseconds=1.0)
    block.go(10, hot, 1000, 2.0)
    for bar, picoseconds in ((1000, 50), (30000, 50), (50000, 50), (25000, 10), (5000, 10), (500, 10)):
        block.go(picoseconds * scale, hot, bar, 2.0)
        found = block.go(picoseconds * scale, 25, bar, 2.0)
        say(f"{bar} bar: density {found[-1]:.2f}")
    block.go(20 * scale, hot, 1, 2.0)


def liquid_density(smiles, celsius, settings):
    size = simple_size(smiles)
    block = Block.build(smiles, {**settings, "chains": 2700 // size, "atoms_per_chain": size}, seed=1)
    block.go(2, celsius, femtoseconds=1.0)
    before = 0
    while block.density() > 1.02 * before:          # squeeze the gas until it is a liquid
        before = block.density()
        block.go(50, 100, 1000, 2.0)
    block.go(20, 60)
    block.go(60, celsius)
    early, late = np.array_split(block.go(200, celsius), 2)
    if abs(np.mean(early) / np.mean(late) - 1) > 0.01:
        raise ValueError(f"the density of {smiles} is still changing")
    return float(np.mean([*early, *late]))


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


def hot_step_test(block, celsius):
    """Whether 4 fs steps are as steady as 2 fs steps at the highest temperature. Takes turns, so drift affects both."""
    block.go(100, celsius)
    seen = {"2 fs": [], "4 fs": []}
    for step in (2.0, 4.0) * 3:
        for _ in range(20):
            seen[f"{step:g} fs"].append((block.go(1, celsius, femtoseconds=step)[0], block.celsius()))
    return {step: {"density": float(np.mean([d for d, _ in rows])), "celsius": float(np.mean([t for _, t in rows]))}
            for step, rows in seen.items()}


def step_test(settings):
    """Which time steps survive in a polystyrene block that is far too hot? A crash that is rare at `hot_c` shows up fast."""
    from openmm import OpenMMException
    smiles, folder, rows = "*CC(*)c1ccccc1", Path(tempfile.mkdtemp()), []
    block = Block.build(smiles, settings, seed=1)
    settle(block, settings["hot_c"], scale=0.3)
    block.save(folder)
    for celsius in (1000, 1400):
        for femtoseconds in (4.0, 3.0, 2.0):
            lasted = []
            for seed in (1, 2):
                block, done = Block.load(folder, settings["platform"], seed), 0
                try:
                    while done < 20:
                        block.go(1, celsius, 2000, femtoseconds)        # the pressure keeps it liquid
                        done += 1
                except OpenMMException:
                    pass
                lasted.append(done)
            rows.append({"celsius": celsius, "femtoseconds": femtoseconds, "picoseconds_before_crash": lasted, "stopped_at": 20})
            print(rows[-1], flush=True)
    return rows


def speed_test(settings):
    """Time a block of polystyrene, and see how close it gets to its measured density after a short settling."""
    say = lambda text: print(f"{time.time() - start:6.0f} s  {text}", flush=True)
    start = time.time()
    units = strand("*CC(*)c1ccccc1", settings["atoms_per_chain"])[1]
    block = Block.build("*CC(*)c1ccccc1", settings, seed=1)
    say(f"built {block.atoms} atoms, {units} units per chain")
    settle(block, 330, say=say)
    say(f"charge grid {block.grid()}")
    rate = {f"{step:g} fs": block.speed(15, 330, step) for step in (2.0, 4.0)}
    say(f"nanoseconds per day: {rate}")
    for _ in range(5):
        say(f"330 C: density {np.mean(block.go(100, 330)):.3f}")
    for celsius in range(280, 25, -50):
        say(f"{celsius} C: density {np.mean(block.go(50, celsius)[-25:]):.3f}")
    found = block.go(50, 25)
    say(f"25 C: density {np.mean(found[-20:]):.3f}")
    hot = hot_step_test(block, settings["hot_c"])
    say(f"at {settings['hot_c']} C: {hot}")
    return {"atoms": block.atoms, "units_per_chain": units, "nanoseconds_per_day": rate,
            "density_25_c": float(np.mean(found[-20:])), "hot_steps": hot, "minutes": (time.time() - start) / 60}


if __name__ == "__main__":
    kind = sys.argv[1]
    outcome = {"speed": speed_test, "liquids": liquid_test, "steps": step_test}[kind](config.load()["simulation"])
    (config.ROOT / "results" / f"simulation_{kind}.json").write_text(json.dumps(outcome, indent=2) + "\n")
    print(json.dumps(outcome, indent=2))
