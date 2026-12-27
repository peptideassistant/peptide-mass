/// Formula, average mass, monoisotopic mass and m/z of a linear peptide,
/// worked out from its one-letter sequence.
library;

/// Atom counts of each residue in the order C, H, N, O, S: the amino acid minus
/// one water.
const _residues = {
  'G': [2, 3, 1, 1, 0],
  'A': [3, 5, 1, 1, 0],
  'S': [3, 5, 1, 2, 0],
  'P': [5, 7, 1, 1, 0],
  'V': [5, 9, 1, 1, 0],
  'T': [4, 7, 1, 2, 0],
  'C': [3, 5, 1, 1, 1],
  'L': [6, 11, 1, 1, 0],
  'I': [6, 11, 1, 1, 0],
  'N': [4, 6, 2, 2, 0],
  'D': [4, 5, 1, 3, 0],
  'Q': [5, 8, 2, 2, 0],
  'K': [6, 12, 2, 1, 0],
  'E': [5, 7, 1, 3, 0],
  'M': [5, 9, 1, 1, 1],
  'H': [6, 7, 3, 1, 0],
  'F': [9, 9, 1, 1, 0],
  'R': [6, 12, 4, 1, 0],
  'Y': [9, 9, 1, 2, 0],
  'W': [11, 10, 2, 1, 0],
};

const _elements = ['C', 'H', 'N', 'O', 'S'];
const _water = [0, 2, 0, 1, 0];
const _acetyl = [2, 2, 0, 1, 0]; // N-terminal COCH3 replaces H
const _amide = [0, 1, 1, -1, 0]; // C-terminal NH2 replaces OH
const _disulfide = [0, -2, 0, 0, 0]; // each bond removes two H

const _average = [12.011, 1.008, 14.007, 15.999, 32.06];
const _monoisotopic = [
  12.0,
  1.00782503223,
  14.00307400443,
  15.99491461957,
  31.9720711744,
];
const _proton = 1.007276466621;

/// A linear peptide made of the 20 standard amino acids.
class Peptide {
  /// The one-letter sequence in capitals, without spaces.
  final String sequence;

  final List<int> _atoms;

  Peptide._(this.sequence, this._atoms);

  /// Reads a one-letter [sequence]. Case and spaces are ignored.
  ///
  /// Set [acetyl] for an acetylated N-terminus, [amide] for a C-terminal amide,
  /// and [disulfides] to the number of disulfide bonds within the peptide.
  ///
  /// Throws an [ArgumentError] if the sequence is empty, contains anything other
  /// than the 20 standard amino acids, or has too few cysteines for the bonds.
  factory Peptide(
    String sequence, {
    bool acetyl = false,
    bool amide = false,
    int disulfides = 0,
  }) {
    final typed = sequence.replaceAll(RegExp(r'\s+'), '');
    if (typed.isEmpty) {
      throw ArgumentError.value(sequence, 'sequence', 'is empty');
    }
    // Checked one letter at a time: 'ß' upper-cases to 'SS', two serines.
    final unknown = typed
        .split('')
        .where((letter) => !_residues.containsKey(letter.toUpperCase()))
        .toSet();
    if (unknown.isNotEmpty) {
      throw ArgumentError.value(
          sequence, 'sequence', 'unknown amino acid ${unknown.join(', ')}');
    }
    final letters = typed.toUpperCase();
    final cysteines = 'C'.allMatches(letters).length;
    if (disulfides < 0 || disulfides * 2 > cysteines) {
      throw ArgumentError.value(
          disulfides, 'disulfides', 'needs two cysteines per bond');
    }

    final atoms = List.filled(_elements.length, 0);
    void add(List<int> part, [int times = 1]) {
      for (var i = 0; i < atoms.length; i++) {
        atoms[i] += part[i] * times;
      }
    }

    for (final letter in letters.split('')) {
      add(_residues[letter]!);
    }
    add(_water);
    add(_disulfide, disulfides);
    if (acetyl) add(_acetyl);
    if (amide) add(_amide);
    return Peptide._(letters, atoms);
  }

  /// The number of atoms of each element.
  Map<String, int> get composition => Map.fromIterables(_elements, _atoms);

  /// The molecular formula, such as `C43H66N12O12S2`.
  String get formula => [
        for (final MapEntry(key: element, value: count) in composition.entries)
          if (count > 0) count == 1 ? element : '$element$count',
      ].join();

  /// The average mass in g/mol: the value printed as molecular weight.
  double get averageMass => _weigh(_average);

  /// The mass in Da of the molecule made only of the most common isotopes.
  double get monoisotopicMass => _weigh(_monoisotopic);

  /// The monoisotopic m/z of the ion that carries [charge] extra protons.
  double mz([int charge = 1]) {
    if (charge < 1) {
      throw ArgumentError.value(charge, 'charge', 'must be 1 or more');
    }
    return (monoisotopicMass + charge * _proton) / charge;
  }

  double _weigh(List<double> masses) {
    var total = 0.0;
    for (var i = 0; i < masses.length; i++) {
      total += _atoms[i] * masses[i];
    }
    return total;
  }
}
