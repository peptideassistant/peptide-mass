# peptide-mass-calculator

Works out the formula, average mass, monoisotopic mass and m/z of a linear peptide from its one-letter sequence. Needs Python 3.9 or newer and nothing else.

```
pip install peptide-mass-calculator
```

```python
from peptide_mass_calculator import Peptide

oxytocin = Peptide("CYIQNCPLG", amide=True, disulfides=1)
oxytocin.formula            # 'C43H66N12O12S2'
oxytocin.average_mass       # 1007.193
oxytocin.monoisotopic_mass  # 1006.43646
oxytocin.mz(2)              # 504.2255
```

Or from the command line:

```
$ peptide-mass CYIQNCPLG --amide --disulfides 1
Formula            C43H66N12O12S2
Average mass       1007.193 g/mol
Monoisotopic mass  1006.43646 Da
[M+1H]1+           1007.4437
[M+2H]2+           504.2255
[M+3H]3+           336.4861
```

## Limits

- Only the 20 standard amino acids. Anything else raises a `ValueError`.
- The only changes to the chain are an acetylated N-terminus (`acetyl=True`), a C-terminal amide and disulfide bonds within the peptide.
- The mass is for the peptide itself. Salts such as acetate or trifluoroacetate, and any water, are not included.

The tests compare ten peptides with the formulas and masses listed by PubChem.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). The same library is available for [other languages](https://peptideassistant.com/go/peptidemass). MIT license.
