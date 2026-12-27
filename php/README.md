# peptide-mass

Works out the formula, average mass, monoisotopic mass and m/z of a linear peptide from its one-letter sequence. Needs PHP 8.1 or newer and nothing else.

```
composer require peptideassistant/peptide-mass
```

```php
use PeptideAssistant\PeptideMass;

$oxytocin = new PeptideMass('CYIQNCPLG', amide: true, disulfides: 1);
$oxytocin->formula();           // C43H66N12O12S2
$oxytocin->averageMass();       // 1007.193
$oxytocin->monoisotopicMass();  // 1006.43646
$oxytocin->mz(2);               // 504.2255
```

## Limits

- Only the 20 standard amino acids. Anything else throws an `InvalidArgumentException`.
- The only changes to the chain are an acetylated N-terminus (`acetyl: true`), a C-terminal amide and disulfide bonds within the peptide.
- The mass is for the peptide itself. Salts such as acetate or trifluoroacetate, and any water, are not included.

The tests compare ten peptides with the formulas and masses listed by PubChem.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). The same library is available for [Go, Ruby, Dart and Lua](https://peptideassistant.com/go/peptidemass). MIT license.
