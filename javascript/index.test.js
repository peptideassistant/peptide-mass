import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { fileURLToPath } from 'node:url';
import test from 'node:test';
import { Peptide } from 'peptide-mass';

// Formula, molecular weight and monoisotopic mass as listed by PubChem, with the compound ID.
const PUBCHEM = [
  [439201, 'RPPGFSPFR', {}, 'C50H73N15O11', 1060.2, 1059.5613982],
  [172198, 'DRVYIHPF', {}, 'C50H71N13O12', 1046.2, 1045.53451475],
  [443363, 'YGGFM', {}, 'C27H35N5O7S', 573.7, 573.22571964],
  [9941957, 'GEPPPGKPADDAGLV', {}, 'C62H98N16O22', 1419.5, 1418.7041588],
  [9811102, 'MEHFPGP', {}, 'C37H51N9O10S', 813.9, 813.34796003],
  [36511, 'RPKPQQFFGLM', { amide: true }, 'C63H98N18O13S', 1347.6, 1346.72814642],
  [16133648, 'GIGAVLKVLTTGLPALISWIKRKRQQ', { amide: true }, 'C131H229N39O31', 2846.5, 2844.7541717],
  [439302, 'CYIQNCPLG', { amide: true, disulfides: 1 }, 'C43H66N12O12S2', 1007.2, 1006.43645793],
  [644077, 'CYFQNCPRG', { amide: true, disulfides: 1 }, 'C46H65N15O12S2', 1084.2, 1083.43785491],
  [16130571, 'SDAAVDTSSEITTKDLKEKKEVVEEAEN', { acetyl: true }, 'C129H215N33O55', 3108.3, 3106.504128],
];

const AMINO_ACIDS = {
  G: 'C2H5NO2', A: 'C3H7NO2', S: 'C3H7NO3', P: 'C5H9NO2', V: 'C5H11NO2', T: 'C4H9NO3', C: 'C3H7NO2S',
  L: 'C6H13NO2', I: 'C6H13NO2', N: 'C4H8N2O3', D: 'C4H7NO4', Q: 'C5H10N2O3', K: 'C6H14N2O2', E: 'C5H9NO4',
  M: 'C5H11NO2S', H: 'C6H9N3O2', F: 'C9H11NO2', R: 'C6H14N4O2', Y: 'C9H11NO3', W: 'C11H12N2O2',
};

const near = (actual, expected, by) => assert.ok(Math.abs(actual - expected) < by, `${actual} is not ${expected}`);

for (const [cid, sequence, options, formula, average, monoisotopic] of PUBCHEM) {
  test(`matches PubChem ${cid}`, () => {
    const peptide = new Peptide(sequence, options);
    assert.equal(peptide.formula, formula);
    near(peptide.averageMass, average, 0.06);
    near(peptide.monoisotopicMass, monoisotopic, 0.0005);
  });
}

test('every residue against the free amino acid', () => {
  for (const [aa, formula] of Object.entries(AMINO_ACIDS)) assert.equal(new Peptide(aa).formula, formula);
});

test('m/z', () => {
  near(new Peptide('DRVYIHPF').mz(), 1046.5418, 0.0005);
  near(new Peptide('DRVYIHPF').mz(2), 523.7745, 0.0005);
});

test('README example', () => {
  const oxytocin = new Peptide('CYIQNCPLG', { amide: true, disulfides: 1 });
  assert.deepEqual(
    [oxytocin.formula, oxytocin.averageMass, oxytocin.monoisotopicMass, oxytocin.mz(2)],
    ['C43H66N12O12S2', 1007.193, 1006.43646, 504.2255],
  );
});

test('ignores case and white space', () => assert.equal(new Peptide(' ygg f\r\nm ').sequence, 'YGGFM'));

for (const [sequence, options, message] of [
  [' ', {}, 'sequence is empty'],
  ['GXBG', {}, 'unknown amino acid: X, B'],
  ['GßG', {}, 'unknown amino acid: ß'],
  ['GCG', { disulfides: 1 }, 'disulfides needs two cysteines per bond'],
  ['CC', { disulfides: -1 }, 'disulfides needs two cysteines per bond'],
  ['CC', { disulfides: 0.5 }, 'disulfides needs two cysteines per bond'],
]) {
  test(`rejects ${JSON.stringify([sequence, options])}`, () => {
    assert.throws(() => new Peptide(sequence, options), { name: 'RangeError', message });
  });
}

for (const charge of [0, -1, 1.5]) {
  test(`rejects charge ${charge}`, () => {
    assert.throws(() => new Peptide('G').mz(charge), { message: 'charge must be a positive integer' });
  });
}

test('command', () => {
  const run = (...args) => spawnSync(process.execPath, [fileURLToPath(new URL('cli.js', import.meta.url)), ...args], { encoding: 'utf8' });
  const good = run('CYIQNCPLG', '--amide', '--disulfides', '1');
  assert.equal(good.status, 0);
  assert.match(good.stdout, /^Formula {12}C43H66N12O12S2\nAverage mass {7}1007\.193 g\/mol\n/);
  for (const args of [['GXG'], [], ['G', 'G'], ['CC', '--disulfides', 'x'], ['G', '--nope']]) {
    const bad = run(...args);
    assert.equal(bad.status, 2, args.join(' '));
    assert.equal(bad.stdout, '');
  }
});
