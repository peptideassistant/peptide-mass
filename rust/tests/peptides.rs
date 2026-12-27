use peptide_mass::{Error, Options, Peptide};

const PLAIN: Options = Options { acetyl: false, amide: false, disulfides: 0 };
const AMIDE: Options = Options { amide: true, ..PLAIN };
const BRIDGED: Options = Options { disulfides: 1, ..AMIDE };
const ACETYL: Options = Options { acetyl: true, ..PLAIN };

/// Formula, molecular weight and monoisotopic mass as listed by PubChem.
#[test]
fn matches_pubchem() {
    for (cid, sequence, options, formula, average, monoisotopic) in [
        (439201, "RPPGFSPFR", PLAIN, "C50H73N15O11", 1060.2, 1059.56139820),
        (172198, "DRVYIHPF", PLAIN, "C50H71N13O12", 1046.2, 1045.53451475),
        (443363, "YGGFM", PLAIN, "C27H35N5O7S", 573.7, 573.22571964),
        (9941957, "GEPPPGKPADDAGLV", PLAIN, "C62H98N16O22", 1419.5, 1418.7041588),
        (9811102, "MEHFPGP", PLAIN, "C37H51N9O10S", 813.9, 813.34796003),
        (36511, "RPKPQQFFGLM", AMIDE, "C63H98N18O13S", 1347.6, 1346.72814642),
        (16133648, "GIGAVLKVLTTGLPALISWIKRKRQQ", AMIDE, "C131H229N39O31", 2846.5, 2844.7541717),
        (439302, "CYIQNCPLG", BRIDGED, "C43H66N12O12S2", 1007.2, 1006.43645793),
        (644077, "CYFQNCPRG", BRIDGED, "C46H65N15O12S2", 1084.2, 1083.43785491),
        (16130571, "SDAAVDTSSEITTKDLKEKKEVVEEAEN", ACETYL, "C129H215N33O55", 3108.3, 3106.5041280),
    ] {
        let peptide = Peptide::new(sequence, options).unwrap();
        assert_eq!(peptide.formula(), formula, "CID {cid}");
        assert!((peptide.average_mass() - average).abs() < 0.06, "CID {cid}: {}", peptide.average_mass());
        assert!(
            (peptide.monoisotopic_mass() - monoisotopic).abs() < 0.0005,
            "CID {cid}: {}",
            peptide.monoisotopic_mass()
        );
    }
}

#[test]
fn free_amino_acids() {
    for (letter, formula) in [
        ("G", "C2H5NO2"),
        ("A", "C3H7NO2"),
        ("S", "C3H7NO3"),
        ("P", "C5H9NO2"),
        ("V", "C5H11NO2"),
        ("T", "C4H9NO3"),
        ("C", "C3H7NO2S"),
        ("L", "C6H13NO2"),
        ("I", "C6H13NO2"),
        ("N", "C4H8N2O3"),
        ("D", "C4H7NO4"),
        ("Q", "C5H10N2O3"),
        ("K", "C6H14N2O2"),
        ("E", "C5H9NO4"),
        ("M", "C5H11NO2S"),
        ("H", "C6H9N3O2"),
        ("F", "C9H11NO2"),
        ("R", "C6H14N4O2"),
        ("Y", "C9H11NO3"),
        ("W", "C11H12N2O2"),
    ] {
        assert_eq!(Peptide::new(letter, PLAIN).unwrap().formula(), formula, "{letter}");
    }
}

#[test]
fn ignores_case_and_spaces() {
    let peptide = Peptide::new(" drvy ihpf\n", PLAIN).unwrap();
    assert_eq!(peptide.sequence(), "DRVYIHPF");
    assert!((peptide.mz(1) - 1046.5418).abs() < 0.0005);
    assert!((peptide.mz(2) - 523.7745).abs() < 0.0005);
}

#[test]
fn rejects_what_it_cannot_read() {
    assert_eq!(Peptide::new(" ", PLAIN), Err(Error::Empty));
    assert_eq!(Peptide::new("GXG", PLAIN), Err(Error::UnknownAminoAcid('X')));
    assert_eq!(Peptide::new("Gß", PLAIN), Err(Error::UnknownAminoAcid('ß')));
    assert_eq!(Peptide::new("GCG", BRIDGED), Err(Error::TooFewCysteines));
    assert_eq!(Peptide::new("CC", Options { disulfides: usize::MAX, ..PLAIN }), Err(Error::TooFewCysteines));
}

#[test]
#[should_panic(expected = "charge must be 1 or more")]
fn charge_zero_panics() {
    Peptide::new("GG", PLAIN).unwrap().mz(0);
}
