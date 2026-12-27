# Peptide::Mass

Works out the formula, average mass, monoisotopic mass and m/z of a linear peptide from its one-letter sequence. It has no dependencies.

```
zef install Peptide::Mass
```

```raku
use Peptide::Mass;

my $oxytocin = Peptide::Mass.new('CYIQNCPLG', :amide, :disulfides(1));
say $oxytocin.formula;                   # C43H66N12O12S2
say $oxytocin.average-mass;              # 1007.193
say $oxytocin.monoisotopic-mass.round(0.00001);  # 1006.43646
say $oxytocin.mz(2).round(0.0001);       # 504.2255
```

Options: `:acetyl` for an acetylated N-terminus, `:amide` for a C-terminal amide and `:disulfides` for the number of disulfide bonds within the peptide.

## Limits

- Only the 20 standard amino acids. Anything else throws an exception.
- Only the three changes to the chain listed above.
- The mass is for the peptide itself. Salts such as acetate or trifluoroacetate, and any water, are not included.

The tests compare ten peptides with the formulas and masses listed by PubChem.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). There are [Ruby](https://rubygems.org/gems/peptide_mass), [Dart](https://pub.dev/packages/peptide_mass), [Lua](https://luarocks.org/modules/peptideassistant/peptide_mass) and [Go](https://peptideassistant.com/go/peptidemass) versions too. MIT license.
