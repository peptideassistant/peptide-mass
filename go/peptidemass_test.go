package peptidemass

import (
	"fmt"
	"math"
	"testing"
)

func ExampleNew() {
	oxytocin, err := New("CYIQNCPLG", Options{Amide: true, Disulfides: 1})
	if err != nil {
		panic(err)
	}
	fmt.Println(oxytocin.Formula())
	fmt.Printf("%.3f\n", oxytocin.AverageMass())
	fmt.Printf("%.5f\n", oxytocin.MonoisotopicMass())
	fmt.Printf("%.4f\n", oxytocin.MZ(2))
	// Output:
	// C43H66N12O12S2
	// 1007.193
	// 1006.43646
	// 504.2255
}

// Formula, molecular weight and monoisotopic mass as listed by PubChem.
func TestPubChem(t *testing.T) {
	amide, bridged := Options{Amide: true}, Options{Amide: true, Disulfides: 1}
	for _, c := range []struct {
		cid                   int
		sequence              string
		options               Options
		formula               string
		average, monoisotopic float64
	}{
		{439201, "RPPGFSPFR", Options{}, "C50H73N15O11", 1060.2, 1059.56139820},
		{172198, "DRVYIHPF", Options{}, "C50H71N13O12", 1046.2, 1045.53451475},
		{443363, "YGGFM", Options{}, "C27H35N5O7S", 573.7, 573.22571964},
		{9941957, "GEPPPGKPADDAGLV", Options{}, "C62H98N16O22", 1419.5, 1418.7041588},
		{9811102, "MEHFPGP", Options{}, "C37H51N9O10S", 813.9, 813.34796003},
		{36511, "RPKPQQFFGLM", amide, "C63H98N18O13S", 1347.6, 1346.72814642},
		{16133648, "GIGAVLKVLTTGLPALISWIKRKRQQ", amide, "C131H229N39O31", 2846.5, 2844.7541717},
		{439302, "CYIQNCPLG", bridged, "C43H66N12O12S2", 1007.2, 1006.43645793},
		{644077, "CYFQNCPRG", bridged, "C46H65N15O12S2", 1084.2, 1083.43785491},
		{16130571, "SDAAVDTSSEITTKDLKEKKEVVEEAEN", Options{Acetyl: true}, "C129H215N33O55", 3108.3, 3106.5041280},
	} {
		p, err := New(c.sequence, c.options)
		if err != nil {
			t.Fatalf("CID %d: %v", c.cid, err)
		}
		if got := p.Formula(); got != c.formula {
			t.Errorf("CID %d: formula %s, want %s", c.cid, got, c.formula)
		}
		if got := p.AverageMass(); math.Abs(got-c.average) >= 0.06 {
			t.Errorf("CID %d: average mass %f, want %f", c.cid, got, c.average)
		}
		if got := p.MonoisotopicMass(); math.Abs(got-c.monoisotopic) >= 0.0005 {
			t.Errorf("CID %d: monoisotopic mass %f, want %f", c.cid, got, c.monoisotopic)
		}
	}
}

func TestFreeAminoAcids(t *testing.T) {
	for letter, formula := range map[string]string{
		"G": "C2H5NO2", "A": "C3H7NO2", "S": "C3H7NO3", "P": "C5H9NO2", "V": "C5H11NO2",
		"T": "C4H9NO3", "C": "C3H7NO2S", "L": "C6H13NO2", "I": "C6H13NO2", "N": "C4H8N2O3",
		"D": "C4H7NO4", "Q": "C5H10N2O3", "K": "C6H14N2O2", "E": "C5H9NO4", "M": "C5H11NO2S",
		"H": "C6H9N3O2", "F": "C9H11NO2", "R": "C6H14N4O2", "Y": "C9H11NO3", "W": "C11H12N2O2",
	} {
		if p, err := New(letter, Options{}); err != nil || p.Formula() != formula {
			t.Errorf("%s: got %s, %v, want %s", letter, p.Formula(), err, formula)
		}
	}
}

func TestSequenceAndCharge(t *testing.T) {
	p, err := New(" drvy ihpf\n", Options{})
	if err != nil || p.Sequence() != "DRVYIHPF" {
		t.Fatalf("got %q, %v", p.Sequence(), err)
	}
	for charge, want := range map[int]float64{1: 1046.5418, 2: 523.7745} {
		if got := p.MZ(charge); math.Abs(got-want) >= 0.0005 {
			t.Errorf("m/z at charge %d: %f, want %f", charge, got, want)
		}
	}
	defer func() {
		if recover() == nil {
			t.Error("charge 0 did not panic")
		}
	}()
	p.MZ(0)
}

func TestRejects(t *testing.T) {
	for _, c := range []struct {
		sequence   string
		disulfides int
	}{{" ", 0}, {"GXG", 0}, {"GCG", 1}, {"CC", -1}} {
		if _, err := New(c.sequence, Options{Disulfides: c.disulfides}); err == nil {
			t.Errorf("New(%q) with %d disulfides: no error", c.sequence, c.disulfides)
		}
	}
}
