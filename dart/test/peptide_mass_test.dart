import 'dart:io';

import 'package:peptide_mass/peptide_mass.dart';
import 'package:test/test.dart';

/// Formula, molecular weight and monoisotopic mass as listed by PubChem, by
/// compound ID.
final pubchem = {
  439201: (Peptide('RPPGFSPFR'), 'C50H73N15O11', 1060.2, 1059.56139820),
  172198: (Peptide('DRVYIHPF'), 'C50H71N13O12', 1046.2, 1045.53451475),
  443363: (Peptide('YGGFM'), 'C27H35N5O7S', 573.7, 573.22571964),
  9941957: (Peptide('GEPPPGKPADDAGLV'), 'C62H98N16O22', 1419.5, 1418.7041588),
  9811102: (Peptide('MEHFPGP'), 'C37H51N9O10S', 813.9, 813.34796003),
  36511: (
    Peptide('RPKPQQFFGLM', amide: true),
    'C63H98N18O13S',
    1347.6,
    1346.72814642
  ),
  16133648: (
    Peptide('GIGAVLKVLTTGLPALISWIKRKRQQ', amide: true),
    'C131H229N39O31',
    2846.5,
    2844.7541717
  ),
  439302: (
    Peptide('CYIQNCPLG', amide: true, disulfides: 1),
    'C43H66N12O12S2',
    1007.2,
    1006.43645793
  ),
  644077: (
    Peptide('CYFQNCPRG', amide: true, disulfides: 1),
    'C46H65N15O12S2',
    1084.2,
    1083.43785491
  ),
  16130571: (
    Peptide('SDAAVDTSSEITTKDLKEKKEVVEEAEN', acetyl: true),
    'C129H215N33O55',
    3108.3,
    3106.5041280
  ),
};

const aminoAcids = {
  'G': 'C2H5NO2',
  'A': 'C3H7NO2',
  'S': 'C3H7NO3',
  'P': 'C5H9NO2',
  'V': 'C5H11NO2',
  'T': 'C4H9NO3',
  'C': 'C3H7NO2S',
  'L': 'C6H13NO2',
  'I': 'C6H13NO2',
  'N': 'C4H8N2O3',
  'D': 'C4H7NO4',
  'Q': 'C5H10N2O3',
  'K': 'C6H14N2O2',
  'E': 'C5H9NO4',
  'M': 'C5H11NO2S',
  'H': 'C6H9N3O2',
  'F': 'C9H11NO2',
  'R': 'C6H14N4O2',
  'Y': 'C9H11NO3',
  'W': 'C11H12N2O2',
};

void main() {
  for (final MapEntry(key: id, value: (peptide, formula, average, mono))
      in pubchem.entries) {
    test('matches PubChem compound $id', () {
      expect(peptide.formula, formula);
      expect(peptide.averageMass, closeTo(average, 0.06));
      expect(peptide.monoisotopicMass, closeTo(mono, 0.0005));
    });
  }

  test('a single residue gives the free amino acid', () {
    expect(aminoAcids, hasLength(20));
    aminoAcids.forEach((letter, formula) {
      expect(Peptide(letter).formula, formula, reason: letter);
    });
  });

  test('m/z', () {
    final angiotensin = Peptide('DRVYIHPF');
    expect(angiotensin.mz(), closeTo(1046.5418, 0.0005));
    expect(angiotensin.mz(2), closeTo(523.7745, 0.0005));
    expect(() => angiotensin.mz(0), throwsArgumentError);
  });

  test('ignores case and spaces', () {
    expect(Peptide(' ygg f\nm ').sequence, 'YGGFM');
  });

  test('rejects bad input', () {
    expect(() => Peptide(' '), throwsArgumentError);
    expect(() => Peptide('GXBG'), throwsArgumentError);
    expect(() => Peptide('GßG'), throwsArgumentError);
    expect(() => Peptide('GCG', disulfides: 1), throwsArgumentError);
    expect(() => Peptide('GCG', disulfides: -1), throwsArgumentError);
  });

  test('command line', () async {
    Future<ProcessResult> run(List<String> args) => Process.run(
        Platform.resolvedExecutable, ['bin/peptide_mass.dart', ...args]);

    final good = await run(
        ['CYIQNCPLG', '--amide', '--disulfides', '1', '--charges', '2']);
    expect(good.exitCode, 0);
    expect(good.stdout, contains('C43H66N12O12S2'));
    expect(good.stdout, contains('[M+2H]2+'));
    expect(good.stdout, isNot(contains('3+')));

    for (final bad in [
      ['GXG'],
      <String>[],
      ['--nope', 'G'],
      ['G', '--charges', 'x'],
    ]) {
      expect((await run(bad)).exitCode, 64, reason: '$bad');
    }
  });
}
