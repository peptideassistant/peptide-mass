# peptide-mass.vim

Shows the formula, average mass, monoisotopic mass and m/z of the peptide sequence under the cursor. Needs Vim 8 or newer, or Neovim.

```
:PeptideMass
:PeptideMass -amide -disulfides=1 CYIQNCPLG
```

See `:help peptide-mass` for the options and the function you can call from your own scripts.

The tests compare ten peptides with the formulas and masses listed by PubChem. Run them with `vim -Nu NONE -es -S test/test.vim`.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). The same calculation is available for [other languages](https://peptideassistant.com/go/peptidemass). MIT license.
