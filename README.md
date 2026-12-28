# Peptide mass

Works out the formula, average mass, monoisotopic mass and m/z of a linear peptide from its one-letter sequence. The same small library in twelve languages, with no dependencies.

| Language | Install | Folder |
|---|---|---|
| Python | `pip install peptide-mass-calculator` | [python](python) |
| JavaScript | `npm install peptide-mass` | [javascript](javascript) |
| Ruby | `gem install peptide_mass` | [ruby](ruby) |
| Rust | `cargo add peptide-mass` | [rust](rust) |
| PHP | `composer require peptideassistant/peptide-mass` | [php](php) |
| Go | `go get peptideassistant.com/go/peptidemass` | [go](go) |
| Elixir | `{:peptide_mass, "~> 1.0"}` | [elixir](elixir) |
| Dart | `dart pub add peptide_mass` | [dart](dart) |
| Elm | `elm install peptideassistant/elm-peptide-mass` | [own repository](https://github.com/peptideassistant/elm-peptide-mass) |
| Swift | see the repository | [own repository](https://github.com/peptideassistant/swift-peptide-mass) |
| Lua | `luarocks install peptide_mass` | [lua](lua) |
| Raku | `zef install Peptide::Mass` | [raku](raku) |

The same calculation without writing code:

| Tool | Install | Folder |
|---|---|---|
| Linux command line | `sudo snap install peptide-mass` | [snap](snap) |
| Windows command line | `choco install peptide-mass` | [windows](windows) |
| Docker | `docker run --rm peptideassistant/peptide-mass CYIQNCPLG --amide` | [docker](docker) |
| conda | `conda install peptideassistant::peptide-mass-calculator` | [conda](conda) |
| Vim and Neovim | see the folder | [vim](vim) |
| LibreOffice Calc | open the template | [spreadsheet](spreadsheet) |

```python
from peptide_mass_calculator import Peptide

oxytocin = Peptide("CYIQNCPLG", amide=True, disulfides=1)
oxytocin.formula            # 'C43H66N12O12S2'
oxytocin.average_mass       # 1007.193
oxytocin.monoisotopic_mass  # 1006.43646
oxytocin.mz(2)              # 504.2255
```

## Limits

- Only the 20 standard amino acids. Anything else is an error.
- The only changes to the chain are an acetylated N-terminus, a C-terminal amide and disulfide bonds within the peptide.
- The mass is for the peptide itself. Salts such as acetate or trifluoroacetate, and any water, are not included.

The tests compare ten peptides with the formulas and masses listed by PubChem.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). Full notes and links to every package: [peptideassistant.com/go/peptidemass](https://peptideassistant.com/go/peptidemass). MIT license.
