// Package peptidemass works out the formula, average mass, monoisotopic mass
// and m/z of a linear peptide from its one-letter sequence.
package peptidemass

import (
	"errors"
	"fmt"
	"strings"
	"unicode"
)

// atoms counts C, H, N, O and S, in that order.
type atoms [5]int

var elements = [5]string{"C", "H", "N", "O", "S"}

// Each residue is the amino acid minus one water.
var residues = map[rune]atoms{
	'G': {2, 3, 1, 1, 0}, 'A': {3, 5, 1, 1, 0}, 'S': {3, 5, 1, 2, 0}, 'P': {5, 7, 1, 1, 0},
	'V': {5, 9, 1, 1, 0}, 'T': {4, 7, 1, 2, 0}, 'C': {3, 5, 1, 1, 1}, 'L': {6, 11, 1, 1, 0},
	'I': {6, 11, 1, 1, 0}, 'N': {4, 6, 2, 2, 0}, 'D': {4, 5, 1, 3, 0}, 'Q': {5, 8, 2, 2, 0},
	'K': {6, 12, 2, 1, 0}, 'E': {5, 7, 1, 3, 0}, 'M': {5, 9, 1, 1, 1}, 'H': {6, 7, 3, 1, 0},
	'F': {9, 9, 1, 1, 0}, 'R': {6, 12, 4, 1, 0}, 'Y': {9, 9, 1, 2, 0}, 'W': {11, 10, 2, 1, 0},
}

var (
	water     = atoms{0, 2, 0, 1, 0}
	acetyl    = atoms{2, 2, 0, 1, 0}  // N-terminal COCH3 replaces H
	amide     = atoms{0, 1, 1, -1, 0} // C-terminal NH2 replaces OH
	disulfide = atoms{0, -2, 0, 0, 0} // each bond removes two H

	average      = [5]float64{12.011, 1.008, 14.007, 15.999, 32.06}
	monoisotopic = [5]float64{12, 1.00782503223, 14.00307400443, 15.99491461957, 31.9720711744}
)

const proton = 1.007276466621

// Options describes changes to the plain chain. The zero value means none.
type Options struct {
	Acetyl     bool // acetylated N-terminus
	Amide      bool // C-terminal amide
	Disulfides int  // disulfide bonds within the peptide
}

// Peptide is a parsed sequence. Create one with New.
type Peptide struct {
	sequence string
	atoms    atoms
}

// New reads a one-letter sequence. Case and spaces are ignored. It returns an
// error for anything but the 20 standard amino acids.
func New(sequence string, options Options) (Peptide, error) {
	sequence = strings.ToUpper(strings.Join(strings.FieldsFunc(sequence, unicode.IsSpace), ""))
	if sequence == "" {
		return Peptide{}, errors.New("peptidemass: sequence is empty")
	}
	p := Peptide{sequence: sequence}
	for _, letter := range sequence {
		residue, ok := residues[letter]
		if !ok {
			return Peptide{}, fmt.Errorf("peptidemass: unknown amino acid %q", letter)
		}
		p.add(residue, 1)
	}
	if n := options.Disulfides; n < 0 || n*2 > strings.Count(sequence, "C") {
		return Peptide{}, errors.New("peptidemass: disulfides needs two cysteines per bond")
	}
	p.add(water, 1)
	p.add(disulfide, options.Disulfides)
	if options.Acetyl {
		p.add(acetyl, 1)
	}
	if options.Amide {
		p.add(amide, 1)
	}
	return p, nil
}

func (p *Peptide) add(part atoms, times int) {
	for i, n := range part {
		p.atoms[i] += n * times
	}
}

func (p Peptide) weigh(masses [5]float64) float64 {
	total := 0.0
	for i, n := range p.atoms {
		total += float64(n) * masses[i]
	}
	return total
}

// Sequence returns the sequence in capitals, without spaces.
func (p Peptide) Sequence() string { return p.sequence }

// Formula returns the molecular formula, such as C43H66N12O12S2.
func (p Peptide) Formula() string {
	var b strings.Builder
	for i, n := range p.atoms {
		if n > 0 {
			b.WriteString(elements[i])
		}
		if n > 1 {
			fmt.Fprint(&b, n)
		}
	}
	return b.String()
}

// AverageMass returns the mass in g/mol, the value printed as molecular weight.
func (p Peptide) AverageMass() float64 { return p.weigh(average) }

// MonoisotopicMass returns the mass in Da of the molecule made only of the most
// common isotopes.
func (p Peptide) MonoisotopicMass() float64 { return p.weigh(monoisotopic) }

// MZ returns the monoisotopic m/z of the ion that carries charge extra protons.
// It panics if charge is below 1.
func (p Peptide) MZ(charge int) float64 {
	if charge < 1 {
		panic("peptidemass: charge must be 1 or more")
	}
	return (p.MonoisotopicMass() + float64(charge)*proton) / float64(charge)
}
