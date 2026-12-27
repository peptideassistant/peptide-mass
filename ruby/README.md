# peptide_mass

Works out the formula, average mass, monoisotopic mass and m/z of a linear peptide from its one-letter sequence. No dependencies.

## Install

```
gem install peptide_mass
```

## Command line

```
$ peptide-mass CYIQNCPLG --amide --disulfides 1
```

Options: `--acetyl`, `--amide`, `--disulfides N` and `--charges N`.

## Ruby

```ruby
require "peptide_mass"

oxytocin = PeptideMass.new("CYIQNCPLG", amide: true, disulfides: 1)
oxytocin.formula            # => "C43H66N12O12S2"
oxytocin.average_mass       # => 1007.193
oxytocin.monoisotopic_mass  # => 1006.43646
oxytocin.mz(2)              # => 504.2255
```

## Limits

- Only the 20 standard amino acids. Anything else raises an `ArgumentError`.
- Only three changes to the chain: an acetylated N-terminus, an amidated C-terminus and disulfide bonds within the peptide.
- The mass is for the peptide itself. Salts such as acetate or trifluoroacetate, and any water, are not included.

The tests compare ten peptides with the formulas and masses listed by PubChem.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). MIT license.
