import doctest

import pytest

import peptide_mass_calculator
from peptide_mass_calculator import Peptide
from peptide_mass_calculator.__main__ import main

# Formula, molecular weight and monoisotopic mass as listed by PubChem, with the compound ID.
PUBCHEM = [
    (439201, "RPPGFSPFR", {}, "C50H73N15O11", 1060.2, 1059.56139820),
    (172198, "DRVYIHPF", {}, "C50H71N13O12", 1046.2, 1045.53451475),
    (443363, "YGGFM", {}, "C27H35N5O7S", 573.7, 573.22571964),
    (9941957, "GEPPPGKPADDAGLV", {}, "C62H98N16O22", 1419.5, 1418.7041588),
    (9811102, "MEHFPGP", {}, "C37H51N9O10S", 813.9, 813.34796003),
    (36511, "RPKPQQFFGLM", {"amide": True}, "C63H98N18O13S", 1347.6, 1346.72814642),
    (16133648, "GIGAVLKVLTTGLPALISWIKRKRQQ", {"amide": True}, "C131H229N39O31", 2846.5, 2844.7541717),
    (439302, "CYIQNCPLG", {"amide": True, "disulfides": 1}, "C43H66N12O12S2", 1007.2, 1006.43645793),
    (644077, "CYFQNCPRG", {"amide": True, "disulfides": 1}, "C46H65N15O12S2", 1084.2, 1083.43785491),
    (16130571, "SDAAVDTSSEITTKDLKEKKEVVEEAEN", {"acetyl": True}, "C129H215N33O55", 3108.3, 3106.5041280),
]

AMINO_ACIDS = {
    "G": "C2H5NO2", "A": "C3H7NO2", "S": "C3H7NO3", "P": "C5H9NO2", "V": "C5H11NO2",
    "T": "C4H9NO3", "C": "C3H7NO2S", "L": "C6H13NO2", "I": "C6H13NO2", "N": "C4H8N2O3",
    "D": "C4H7NO4", "Q": "C5H10N2O3", "K": "C6H14N2O2", "E": "C5H9NO4", "M": "C5H11NO2S",
    "H": "C6H9N3O2", "F": "C9H11NO2", "R": "C6H14N4O2", "Y": "C9H11NO3", "W": "C11H12N2O2",
}  # fmt: skip


@pytest.mark.parametrize("cid, sequence, options, formula, average, monoisotopic", PUBCHEM)
def test_matches_pubchem(cid, sequence, options, formula, average, monoisotopic):
    peptide = Peptide(sequence, **options)
    assert peptide.formula == formula
    assert peptide.average_mass == pytest.approx(average, abs=0.06)
    assert peptide.monoisotopic_mass == pytest.approx(monoisotopic, abs=0.0005)


def test_every_residue_against_the_free_amino_acid():
    assert {aa: Peptide(aa).formula for aa in AMINO_ACIDS} == AMINO_ACIDS


def test_mz():
    angiotensin = Peptide("DRVYIHPF")
    assert angiotensin.mz() == pytest.approx(1046.5418, abs=0.0005)
    assert angiotensin.mz(2) == pytest.approx(523.7745, abs=0.0005)


def test_docstring_example():
    result = doctest.testmod(peptide_mass_calculator)
    assert (result.attempted, result.failed) == (5, 0)


def test_ignores_case_and_white_space():
    assert Peptide(" ygg f\r\nm ").sequence == "YGGFM"


@pytest.mark.parametrize(
    "sequence, options, message",
    [
        (" ", {}, "sequence is empty"),
        ("GXBG", {}, "unknown amino acid: X, B"),
        ("GβG", {}, "unknown amino acid: β"),
        ("GßG", {}, "unknown amino acid: ß"),
        ("GCG", {"disulfides": 1}, "disulfides needs two cysteines per bond"),
        ("CC", {"disulfides": -1}, "disulfides needs two cysteines per bond"),
        ("CC", {"disulfides": 0.5}, "disulfides needs two cysteines per bond"),
    ],
)
def test_rejects(sequence, options, message):
    with pytest.raises(ValueError, match=message):
        Peptide(sequence, **options)


@pytest.mark.parametrize("charge", [0, -1, 1.5])
def test_rejects_charge(charge):
    with pytest.raises(ValueError, match="charge must be a positive integer"):
        Peptide("G").mz(charge)


def test_command(capsys):
    main(["CYIQNCPLG", "--amide", "--disulfides", "1"])
    assert "C43H66N12O12S2" in capsys.readouterr().out
    with pytest.raises(SystemExit):
        main(["GXG"])
    assert "unknown amino acid: X" in capsys.readouterr().err
