# peptide-mass

Works out the formula, average mass, monoisotopic mass and m/z of a linear peptide from its one-letter sequence.

```
$ docker run --rm peptideassistant/peptide-mass CYIQNCPLG --amide --disulfides 1
Formula            C43H66N12O12S2
Average mass       1007.193 g/mol
Monoisotopic mass  1006.43646 Da
[M+1H]1+           1007.4437
[M+2H]2+           504.2255
[M+3H]3+           336.4861
```

## Options

| Option | Meaning |
| --- | --- |
| `--acetyl` | the N-terminus is acetylated |
| `--amide` | the C-terminus is an amide |
| `--disulfides N` | number of disulfide bonds within the peptide |

## Limits

- Only the 20 standard amino acids. Anything else is an error.
- The mass is for the peptide itself. Salts such as acetate or trifluoroacetate, and any water, are not included.

The image is the [Python library](https://pypi.org/project/peptide-mass-calculator/) on Alpine Linux. It runs without root and needs no network. The tests compare ten peptides with the formulas and masses listed by PubChem.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). The same library is available for [other languages](https://peptideassistant.com/go/peptidemass). MIT license.
