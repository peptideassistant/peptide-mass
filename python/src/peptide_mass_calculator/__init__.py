"""Formula, average mass, monoisotopic mass and m/z of a linear peptide.

>>> oxytocin = Peptide("CYIQNCPLG", amide=True, disulfides=1)
>>> oxytocin.formula
'C43H66N12O12S2'
>>> oxytocin.average_mass
1007.193
>>> oxytocin.monoisotopic_mass
1006.43646
>>> oxytocin.mz(2)
504.2255
"""

from __future__ import annotations

__all__ = ["Peptide"]

_ELEMENTS = "CHNOS"

# Atom counts (C, H, N, O, S) of each residue: the amino acid minus one water.
_RESIDUES = {
    "G": (2, 3, 1, 1, 0),   "A": (3, 5, 1, 1, 0),  "S": (3, 5, 1, 2, 0),
    "P": (5, 7, 1, 1, 0),   "V": (5, 9, 1, 1, 0),  "T": (4, 7, 1, 2, 0),
    "C": (3, 5, 1, 1, 1),   "L": (6, 11, 1, 1, 0), "I": (6, 11, 1, 1, 0),
    "N": (4, 6, 2, 2, 0),   "D": (4, 5, 1, 3, 0),  "Q": (5, 8, 2, 2, 0),
    "K": (6, 12, 2, 1, 0),  "E": (5, 7, 1, 3, 0),  "M": (5, 9, 1, 1, 1),
    "H": (6, 7, 3, 1, 0),   "F": (9, 9, 1, 1, 0),  "R": (6, 12, 4, 1, 0),
    "Y": (9, 9, 1, 2, 0),   "W": (11, 10, 2, 1, 0),
}  # fmt: skip

_WATER = (0, 2, 0, 1, 0)
_ACETYL = (2, 2, 0, 1, 0)  # N-terminal COCH3 replaces H
_AMIDE = (0, 1, 1, -1, 0)  # C-terminal NH2 replaces OH

_AVERAGE = (12.011, 1.008, 14.007, 15.999, 32.06)
_MONOISOTOPIC = (12.0, 1.00782503223, 14.00307400443, 15.99491461957, 31.9720711744)
_PROTON = 1.007276466621


class Peptide:
    """A linear peptide read from one-letter codes. Case and white space are ignored.

    acetyl: the N-terminus is acetylated.
    amide: the C-terminus is an amide.
    disulfides: number of disulfide bonds within the peptide.

    Raises ValueError for anything other than the 20 standard amino acids.
    """

    sequence: str
    composition: dict[str, int]  # atoms of each element, keyed C, H, N, O and S

    def __init__(
        self, sequence: str, *, acetyl: bool = False, amide: bool = False, disulfides: int = 0
    ) -> None:
        letters = "".join(sequence.split())
        if not letters:
            raise ValueError("sequence is empty")
        # Checked one letter at a time: "ß" upper-cases to "SS", two serines.
        unknown = [aa for aa in dict.fromkeys(letters) if aa.upper() not in _RESIDUES]
        if unknown:
            raise ValueError(f"unknown amino acid: {', '.join(unknown)}")
        self.sequence = letters.upper()
        if disulfides not in range(self.sequence.count("C") // 2 + 1):
            raise ValueError("disulfides needs two cysteines per bond")

        parts = [_RESIDUES[aa] for aa in self.sequence]
        parts += [_WATER, (0, -2 * disulfides, 0, 0, 0)]  # each bond removes two H
        if acetyl:
            parts.append(_ACETYL)
        if amide:
            parts.append(_AMIDE)
        self.composition = dict(zip(_ELEMENTS, map(sum, zip(*parts))))

    def __repr__(self) -> str:
        return f"<Peptide {self.sequence} {self.formula}>"

    @property
    def formula(self) -> str:
        """Molecular formula, in the order C, H, N, O, S."""
        return "".join(
            element + (str(count) if count > 1 else "")
            for element, count in self.composition.items()
            if count
        )

    @property
    def average_mass(self) -> float:
        """Average mass in g/mol, the value printed as molecular weight."""
        return round(self._weigh(_AVERAGE), 3)

    @property
    def monoisotopic_mass(self) -> float:
        """Mass in Da of the molecule made only of the most common isotopes."""
        return round(self._weigh(_MONOISOTOPIC), 5)

    def mz(self, charge: int = 1) -> float:
        """Monoisotopic m/z of the [M + nH]n+ ion."""
        if not isinstance(charge, int) or charge < 1:
            raise ValueError("charge must be a positive integer")
        return round((self._weigh(_MONOISOTOPIC) + charge * _PROTON) / charge, 4)

    def _weigh(self, masses: tuple[float, ...]) -> float:
        return sum(count * mass for count, mass in zip(self.composition.values(), masses))
