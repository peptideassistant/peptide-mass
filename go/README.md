# peptidemass

Works out the formula, average mass, monoisotopic mass and m/z of a linear peptide from its one-letter sequence. No dependencies.

```
go get peptideassistant.com/go/peptidemass
```

```go
oxytocin, err := peptidemass.New("CYIQNCPLG", peptidemass.Options{Amide: true, Disulfides: 1})
if err != nil {
	log.Fatal(err)
}
fmt.Println(oxytocin.Formula())                    // C43H66N12O12S2
fmt.Printf("%.3f\n", oxytocin.AverageMass())       // 1007.193
fmt.Printf("%.5f\n", oxytocin.MonoisotopicMass())  // 1006.43646
fmt.Printf("%.4f\n", oxytocin.MZ(2))               // 504.2255
```

## Limits

- Only the 20 standard amino acids. Anything else returns an error.
- The only changes to the chain are an acetylated N-terminus, a C-terminal amide and disulfide bonds within the peptide.
- The mass is for the peptide itself. Salts such as acetate or trifluoroacetate, and any water, are not included.

The tests compare ten peptides with the formulas and masses listed by PubChem.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). There are [Ruby](https://rubygems.org/gems/peptide_mass), [Dart](https://pub.dev/packages/peptide_mass) and [Lua](https://luarocks.org/modules/peptideassistant/peptide_mass) versions too. MIT license.
