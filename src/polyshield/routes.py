"""Join proposed monomers on the computer, to check that they give the polymer they are meant to.

A monomer is written as a real molecule. Its reactive groups are the places where it can join:

    ring     bromide or triflate on one side, boronic acid on the other (Suzuki coupling),
             or two bromides or triflates (nickel coupling)
    amide    amine on one side, acid or acid chloride on the other
"""

import json
from itertools import product

from rdkit import Chem

from . import config, polymer

GROUPS = {"ring": ["[c:1]-[Br]", "[c:1]-[OX2]S(=O)(=O)C(F)(F)F", "[c:1]-B(O)O"],
          "amide": ["[NH2:1]", "[CX3:1](=O)[OH]", "[CX3:1](=O)Cl"]}


def opened(monomer, link):
    """The monomer with each reactive group replaced by an open end, as a repeat unit."""
    mol = Chem.MolFromSmiles(monomer)
    edit, gone = Chem.RWMol(mol), set()
    for pattern in GROUPS[link]:
        query = Chem.MolFromSmarts(pattern)
        keep = next(a.GetIdx() for a in query.GetAtoms() if a.GetAtomMapNum() == 1)
        for match in mol.GetSubstructMatches(query):
            leaving = [i for q, i in enumerate(match) if q != keep]
            if link == "amide":            # the acid keeps its C=O, the amine loses nothing but hydrogen
                leaving = [i for i in leaving if mol.GetBondBetweenAtoms(match[keep], i).GetBondTypeAsDouble() == 1]
            edit.AddBond(match[keep], edit.AddAtom(Chem.Atom(0)), Chem.BondType.SINGLE)
            gone.update(leaving)
    for index in sorted(gone, reverse=True):
        edit.RemoveAtom(index)
    for atom in edit.GetAtoms():
        if atom.GetSymbol() == "N" and any(n.GetAtomicNum() == 0 for n in atom.GetNeighbors()):
            atom.SetNumExplicitHs(1)
            atom.SetNoImplicit(True)
    unit = edit.GetMol()
    Chem.SanitizeMol(unit)
    if polymer.ends(unit) is None:
        raise ValueError(f"{monomer} does not have exactly two places to join")
    return unit


def _joined(first, second, turn_first, turn_second):
    """One repeat unit made of two pieces, each either way round."""
    n = first.GetNumAtoms()
    edit = Chem.RWMol(Chem.CombineMols(first, second))
    a, b = polymer.ends(first), polymer.ends(second)
    left, right = a[0 if turn_first else 1], b[1 if turn_second else 0]
    edit.AddBond(left[1], right[1] + n, Chem.BondType.SINGLE)
    for index in sorted((left[0], right[0] + n), reverse=True):
        edit.RemoveAtom(index)
    return Chem.MolToSmiles(edit)


def polymers(monomers, link):
    """Every regular chain these monomers can form, as repeat units.

    Two monomers alternate, and each can be either way round. One monomer that carries both kinds of
    amide group can only join head to tail. One monomer that joins to itself can also meet head to head.
    """
    units = [opened(m, link) for m in monomers]
    if len(units) == 2:
        return sorted({_joined(*units, *turns) for turns in product((False, True), repeat=2)})
    same = Chem.MolToSmiles(units[0])
    return [same] if link == "amide" else sorted({same, _joined(units[0], units[0], False, True)})


def one_sequence(monomers, link):
    """Whether the units can only join in one order, because their two ends are alike or only fit head to tail."""
    if link == "amide" and len(monomers) == 1:
        return True
    for unit in (opened(m, link) for m in monomers):
        rank = Chem.CanonicalRankAtoms(unit, breakTies=False)
        if len({rank[a.GetIdx()] for a in unit.GetAtoms() if a.GetAtomicNum() == 0}) > 1:
            return False
    return True


REACTIONS = {"suzuki": ("ring", "Suzuki coupling"), "nickel": ("ring", "Nickel coupling"), "amide": ("amide", "Amide formation")}


def load():
    return json.loads((config.ROOT / "results" / "lead_routes.json").read_text())


def page():
    """ROUTES.md, written from results/lead_routes.json."""
    data = load()
    link = lambda name: f"[{name}](https://pubchem.ncbi.nlm.nih.gov/compound/{data['starting_compounds'][name]['pubchem']})"
    text = ["# How each lead could be made", "",
            "These are proposed routes based on known types of reaction. Nobody has tried them, and a synthetic chemist should "
            "review them before any lab work. The drawn repeat unit is one way the monomers can join. In many leads they can "
            "join either way round, so a real chain would be a mix. This page is written by `polyshield.leads compare` from "
            "[`results/lead_routes.json`](results/lead_routes.json).", "",
            "A program joins each set of monomers and confirms that they give the intended polymer, with room for its bonds "
            "whichever way round the units join. It does not check the steps that make the monomers. Every starting compound "
            "links to its PubChem entry, which shows that it is known, not that a shop sells it.", "",
            "- **Suzuki coupling** joins rings through a bromide or triflate on one side and a boronic acid on the other ([example](https://doi.org/10.1002/marc.200900063)). The boronic acid can also be its ester.",
            "- **Nickel coupling** joins rings that both carry a bromide or triflate ([example](https://doi.org/10.1021/ma00032a031)).",
            "- **Amide formation** joins an amine to an acid ([example](https://doi.org/10.1002/pol.1975.170130609)) or an acid chloride."]
    for lead in data["leads"]:
        text += ["", f"## {lead['name']}", "", f"`{lead['repeat_unit']}`", "", f"**Joined by:** {REACTIONS[lead['joined_by']][1]}", ""]
        for number, monomer in enumerate(lead["monomers"], 1):
            title = f"**Monomer {number}**" if len(lead["monomers"]) > 1 else "**Monomer**"
            text += [f"{title} `{monomer['smiles']}`", "", "From " + ", ".join(link(n) for n in monomer["from"]) + ".", ""]
            text += [f"{i}. {step}" for i, step in enumerate(monomer["steps"], 1)] or ["No steps: this is the starting compound."]
            text.append("")
        text += [f"**Watch out:** {lead['caution']}"] if "caution" in lead else []
        text = text if text[-1] else text[:-1]
    return "\n".join(text) + "\n"
