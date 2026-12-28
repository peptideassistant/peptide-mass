# Peptide mass calculator for Windows

A small command-line program that works out a peptide's formula, average mass, monoisotopic mass and m/z from its one-letter sequence. Install it with [Chocolatey](https://community.chocolatey.org/packages/peptide-mass):

```
choco install peptide-mass
```

Then:

```
> peptide-mass CYIQNCPLG --amide --disulfides 1
Formula            C43H66N12O12S2
Average mass       1007.193 g/mol
Monoisotopic mass  1006.43646 Da
[M+1H]1+           1007.4437
[M+2H]2+           504.2255
[M+3H]3+           336.4861
```

Options: `--acetyl` for an acetylated N-terminus, `--amide` for a C-terminal amide and `--disulfides N` for disulfide bonds within the peptide. Only the 20 standard amino acids are accepted.

## Build it yourself

With Go 1.25.14, in this folder:

```
GOOS=windows GOARCH=amd64 CGO_ENABLED=0 go build -trimpath -buildvcs=false -o tools/peptide-mass.exe .
```

The result has the same checksum as the program in the Chocolatey package. `tools/VERIFICATION.txt` lists it.

Made with AI assistance by the team behind [Peptide Assistant](https://peptideassistant.com). The calculation comes from our [Go library](https://peptideassistant.com/go/peptidemass). MIT license.
