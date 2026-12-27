// Command peptide-mass prints a peptide's formula, masses and m/z.
package main

import (
	"flag"
	"fmt"
	"os"

	"peptideassistant.com/go/peptidemass"
)

func main() {
	acetyl := flag.Bool("acetyl", false, "acetylated N-terminus")
	amide := flag.Bool("amide", false, "C-terminal amide")
	disulfides := flag.Int("disulfides", 0, "disulfide bonds within the peptide")
	flag.Usage = func() {
		fmt.Fprintln(os.Stderr, "usage: peptide-mass [--acetyl] [--amide] [--disulfides N] SEQUENCE")
		flag.PrintDefaults()
	}
	flag.Parse()
	sequence := flag.Arg(0)
	if flag.NArg() > 0 { // options may also follow the sequence
		flag.CommandLine.Parse(flag.Args()[1:])
	}
	if sequence == "" || flag.NArg() > 0 {
		flag.Usage()
		os.Exit(2)
	}
	p, err := peptidemass.New(sequence, peptidemass.Options{Acetyl: *acetyl, Amide: *amide, Disulfides: *disulfides})
	if err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(2)
	}
	fmt.Printf("Formula            %s\n", p.Formula())
	fmt.Printf("Average mass       %.3f g/mol\n", p.AverageMass())
	fmt.Printf("Monoisotopic mass  %.5f Da\n", p.MonoisotopicMass())
	for charge := 1; charge <= 3; charge++ {
		fmt.Printf("%-19s%.4f\n", fmt.Sprintf("[M+%dH]%d+", charge, charge), p.MZ(charge))
	}
}
