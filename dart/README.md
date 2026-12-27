Works out the formula, molecular weight, monoisotopic mass and m/z of a linear peptide from its one-letter sequence.

## Use it in Dart

```dart
import 'package:peptide_mass/peptide_mass.dart';

final oxytocin = Peptide('CYIQNCPLG', amide: true, disulfides: 1);
oxytocin.formula; // C43H66N12O12S2
oxytocin.averageMass; // 1007.193 g/mol
oxytocin.monoisotopicMass; // 1006.43646 Da
oxytocin.mz(2); // 504.2255
```

## Use it on the command line

```
dart pub global activate peptide_mass
peptide_mass CYIQNCPLG --amide --disulfides 1
```

Options: `--acetyl`, `--amide`, `--disulfides N` and `--charges N`.

## Limits

- Only the 20 standard amino acids. Anything else throws an `ArgumentError`.
- Only three changes to the chain: an acetylated N-terminus, an amidated C-terminus and disulfide bonds within the peptide.
- The mass is for the peptide itself. Salts such as acetate or trifluoroacetate, and any water, are not included.

The tests compare ten peptides with the formulas and masses listed by PubChem.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). There is a [Ruby version](https://rubygems.org/gems/peptide_mass) too.
