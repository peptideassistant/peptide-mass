# peptide_mass

Works out the formula, average mass, monoisotopic mass and m/z of a linear peptide from its one-letter sequence. Runs on Lua 5.1 to 5.4 and LuaJIT, with no dependencies.

```
luarocks install peptide_mass
```

```lua
local peptide_mass = require "peptide_mass"

local oxytocin = peptide_mass.new("CYIQNCPLG", { amide = true, disulfides = 1 })
print(oxytocin:formula())            --> C43H66N12O12S2
print(oxytocin:average_mass())       --> 1007.193
print(oxytocin:monoisotopic_mass())  --> 1006.43646
print(oxytocin:mz(2))                --> 504.2255
```

The masses above are shortened. Lua prints more decimals.

Options: `acetyl` for an acetylated N-terminus, `amide` for a C-terminal amide and `disulfides` for the number of disulfide bonds within the peptide.

## Limits

- Only the 20 standard amino acids. Anything else raises an error.
- Only the three changes to the chain listed above.
- The mass is for the peptide itself. Salts such as acetate or trifluoroacetate, and any water, are not included.

The tests compare ten peptides with the formulas and masses listed by PubChem.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). There is a [Ruby version](https://rubygems.org/gems/peptide_mass) too. MIT license.
