#import "/lib.typ": mz, peptide

// Formula, molecular weight and monoisotopic mass as listed by PubChem.
#for (cid, sequence, options, formula, average, monoisotopic) in (
  (439201, "RPPGFSPFR", (:), "C50H73N15O11", 1060.2, 1059.56139820),
  (172198, "DRVYIHPF", (:), "C50H71N13O12", 1046.2, 1045.53451475),
  (443363, "YGGFM", (:), "C27H35N5O7S", 573.7, 573.22571964),
  (9941957, "GEPPPGKPADDAGLV", (:), "C62H98N16O22", 1419.5, 1418.7041588),
  (9811102, "MEHFPGP", (:), "C37H51N9O10S", 813.9, 813.34796003),
  (36511, "RPKPQQFFGLM", (amide: true), "C63H98N18O13S", 1347.6, 1346.72814642),
  (16133648, "GIGAVLKVLTTGLPALISWIKRKRQQ", (amide: true), "C131H229N39O31", 2846.5, 2844.7541717),
  (439302, "CYIQNCPLG", (amide: true, disulfides: 1), "C43H66N12O12S2", 1007.2, 1006.43645793),
  (644077, "CYFQNCPRG", (amide: true, disulfides: 1), "C46H65N15O12S2", 1084.2, 1083.43785491),
  (16130571, "SDAAVDTSSEITTKDLKEKKEVVEEAEN", (acetyl: true), "C129H215N33O55", 3108.3, 3106.5041280),
) {
  let p = peptide(sequence, ..options)
  assert.eq(p.formula-text, formula, message: "CID " + str(cid))
  assert(calc.abs(p.average-mass - average) < 0.06, message: "CID " + str(cid) + " average mass")
  assert(calc.abs(p.monoisotopic-mass - monoisotopic) < 0.0005, message: "CID " + str(cid) + " monoisotopic mass")
}

#for (letter, formula) in (
  G: "C2H5NO2",
  A: "C3H7NO2",
  S: "C3H7NO3",
  P: "C5H9NO2",
  V: "C5H11NO2",
  T: "C4H9NO3",
  C: "C3H7NO2S",
  L: "C6H13NO2",
  I: "C6H13NO2",
  N: "C4H8N2O3",
  D: "C4H7NO4",
  Q: "C5H10N2O3",
  K: "C6H14N2O2",
  E: "C5H9NO4",
  M: "C5H11NO2S",
  H: "C6H9N3O2",
  F: "C9H11NO2",
  R: "C6H14N4O2",
  Y: "C9H11NO3",
  W: "C11H12N2O2",
) {
  assert.eq(peptide(letter).formula-text, formula, message: letter)
}

#let angiotensin = peptide(" drvy ihpf\n")
#assert.eq(angiotensin.sequence, "DRVYIHPF")
#assert.eq(angiotensin.composition, (C: 50, H: 71, N: 13, O: 12, S: 0))
#assert.eq(mz(angiotensin), 1046.5418)
#assert.eq(mz(angiotensin, charge: 2), 523.7745)
#assert.eq(peptide("G").formula, "C" + sub("2") + "H" + sub("5") + "N" + "O" + sub("2"))
