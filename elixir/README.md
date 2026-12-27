# PeptideMass

Works out the formula, average mass, monoisotopic mass and m/z of a linear peptide from its one-letter sequence. Needs Elixir 1.14 or newer and nothing else.

```elixir
def deps do
  [{:peptide_mass, "~> 1.0"}]
end
```

```elixir
oxytocin = PeptideMass.new!("CYIQNCPLG", amide: true, disulfides: 1)

PeptideMass.formula(oxytocin)            # "C43H66N12O12S2"
PeptideMass.average_mass(oxytocin)       # 1007.193
PeptideMass.monoisotopic_mass(oxytocin)  # 1006.43646
PeptideMass.mz(oxytocin, 2)              # 504.2255
```

## Limits

- Only the 20 standard amino acids. Anything else raises an `ArgumentError`.
- The only changes to the chain are an acetylated N-terminus (`acetyl: true`), a C-terminal amide and disulfide bonds within the peptide.
- The mass is for the peptide itself. Salts such as acetate or trifluoroacetate, and any water, are not included.

The tests compare ten peptides with the formulas and masses listed by PubChem.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). The same library is available for [other languages](https://peptideassistant.com/go/peptidemass). MIT license.
