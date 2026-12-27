const ELEMENTS = ['C', 'H', 'N', 'O', 'S'];

// Atom counts (C, H, N, O, S) of each residue: the amino acid minus one water.
const RESIDUES = new Map(Object.entries({
  G: [2, 3, 1, 1, 0], A: [3, 5, 1, 1, 0], S: [3, 5, 1, 2, 0], P: [5, 7, 1, 1, 0],
  V: [5, 9, 1, 1, 0], T: [4, 7, 1, 2, 0], C: [3, 5, 1, 1, 1], L: [6, 11, 1, 1, 0],
  I: [6, 11, 1, 1, 0], N: [4, 6, 2, 2, 0], D: [4, 5, 1, 3, 0], Q: [5, 8, 2, 2, 0],
  K: [6, 12, 2, 1, 0], E: [5, 7, 1, 3, 0], M: [5, 9, 1, 1, 1], H: [6, 7, 3, 1, 0],
  F: [9, 9, 1, 1, 0], R: [6, 12, 4, 1, 0], Y: [9, 9, 1, 2, 0], W: [11, 10, 2, 1, 0],
}));

const WATER = [0, 2, 0, 1, 0];
const ACETYL = [2, 2, 0, 1, 0]; // N-terminal COCH3 replaces H
const AMIDE = [0, 1, 1, -1, 0]; // C-terminal NH2 replaces OH

const AVERAGE = [12.011, 1.008, 14.007, 15.999, 32.06];
const MONOISOTOPIC = [12, 1.00782503223, 14.00307400443, 15.99491461957, 31.9720711744];
const PROTON = 1.007276466621;

const round = (value, digits) => Number(value.toFixed(digits));

export class Peptide {
  constructor(sequence, { acetyl = false, amide = false, disulfides = 0 } = {}) {
    const letters = [...sequence.replace(/\s/g, '')];
    if (!letters.length) throw new RangeError('sequence is empty');
    // Checked one letter at a time: "ß" upper-cases to "SS", two serines.
    const unknown = [...new Set(letters.filter((aa) => !RESIDUES.has(aa.toUpperCase())))];
    if (unknown.length) throw new RangeError(`unknown amino acid: ${unknown.join(', ')}`);
    this.sequence = letters.join('').toUpperCase();

    const cysteines = this.sequence.split('C').length - 1;
    if (!Number.isInteger(disulfides) || disulfides < 0 || 2 * disulfides > cysteines) {
      throw new RangeError('disulfides needs two cysteines per bond');
    }

    const parts = [...this.sequence].map((aa) => RESIDUES.get(aa));
    parts.push(WATER, [0, -2 * disulfides, 0, 0, 0]); // each bond removes two H
    if (acetyl) parts.push(ACETYL);
    if (amide) parts.push(AMIDE);
    this.composition = Object.fromEntries(
      ELEMENTS.map((element, i) => [element, parts.reduce((sum, part) => sum + part[i], 0)]),
    );
  }

  get formula() {
    return ELEMENTS.filter((e) => this.composition[e])
      .map((e) => e + (this.composition[e] > 1 ? this.composition[e] : ''))
      .join('');
  }

  get averageMass() {
    return round(this.#weigh(AVERAGE), 3);
  }

  get monoisotopicMass() {
    return round(this.#weigh(MONOISOTOPIC), 5);
  }

  mz(charge = 1) {
    if (!Number.isInteger(charge) || charge < 1) throw new RangeError('charge must be a positive integer');
    return round((this.#weigh(MONOISOTOPIC) + charge * PROTON) / charge, 4);
  }

  #weigh(masses) {
    return ELEMENTS.reduce((sum, element, i) => sum + this.composition[element] * masses[i], 0);
  }
}
