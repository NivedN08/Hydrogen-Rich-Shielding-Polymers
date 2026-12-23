"""Split a SMILES string into chemical symbols and turn them into numbers and back.

Each atom is one symbol, including bracketed atoms such as [Si] and two-letter atoms
such as Cl, so the generator never has to spell an atom letter by letter.
"""

import re

PATTERN = re.compile(r"\[[^\]]+\]|Br|Cl|%\d{2}|.")
PAD, START, END = "<pad>", "<start>", "<end>"


def split(smiles):
    return PATTERN.findall(smiles)


class Vocabulary:
    def __init__(self, symbols):
        self.symbols = [PAD, START, END, *symbols]
        self.index = {s: i for i, s in enumerate(self.symbols)}
        self.pad, self.start, self.end = 0, 1, 2

    @classmethod
    def from_smiles(cls, smiles_list):
        return cls(sorted({s for smiles in smiles_list for s in split(smiles)}))

    def __len__(self):
        return len(self.symbols)

    def knows(self, smiles):
        return all(s in self.index for s in split(smiles))

    def encode(self, smiles):
        return [self.start, *(self.index[s] for s in split(smiles)), self.end]

    def decode(self, numbers):
        """Text up to the end mark. None if there is no end mark, because the string was cut off."""
        numbers = list(numbers)
        if self.end not in numbers:
            return None
        body = numbers[:numbers.index(self.end)]
        return "".join(self.symbols[i] for i in body if i > self.end)
