"""The one test of whether a generated string counts as a usable polymer."""

from hashlib import blake2b

from rdkit import Chem

from . import features, polymer, shielding


def inspect(smiles):
    """Return (standard form, "") for a usable polymer, or (None, reason).

    Usable means: readable, a linear repeat unit with two matching ends, no net charge,
    no unpaired electrons, no isotope labels, and only elements in the NIST table.
    """
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return None, "unreadable"
    if polymer.ends(mol) is None:
        return None, "not a linear repeat unit"
    if Chem.GetFormalCharge(mol) != 0:
        return None, "net charge"
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        return None, "unpaired electrons"
    if any(a.GetIsotope() for a in mol.GetAtoms()):
        return None, "isotope label"
    if shielding.properties(smiles) is None:
        return None, "element not covered"
    standard = Chem.MolToSmiles(mol, isomericSmiles=False)
    if polymer.chain(standard, 2) is None:
        return None, "units can't be joined"
    return standard, ""


def identity(smiles):
    """Short code that is the same for every way of writing one polymer."""
    key = polymer.key(smiles)
    return None if key is None else blake2b(key.encode(), digest_size=12).hexdigest()


def describe(smiles):
    """(standard form, identity, feature row, "") for a usable polymer, else (None, None, None, reason)."""
    standard, reason = inspect(smiles)
    if standard is None:
        return None, None, None, reason
    code, row = identity(standard), features._row(standard)
    if code is None or row is None:
        return None, None, None, "no features"
    return standard, code, row, ""
