# frozen_string_literal: true

# Formula, average mass, monoisotopic mass and m/z of a linear peptide,
# worked out from its one-letter sequence.
#
#   oxytocin = PeptideMass.new("CYIQNCPLG", amide: true, disulfides: 1)
#   oxytocin.formula            # => "C43H66N12O12S2"
#   oxytocin.average_mass       # => 1007.193
#   oxytocin.mz(1)              # => 1007.4437
class PeptideMass
  VERSION = "1.0.1"

  ELEMENTS = %i[C H N O S].freeze

  # Atom counts (C, H, N, O, S) of each residue: the amino acid minus one water.
  RESIDUES = {
    "G" => [2, 3, 1, 1, 0],   "A" => [3, 5, 1, 1, 0],  "S" => [3, 5, 1, 2, 0],
    "P" => [5, 7, 1, 1, 0],   "V" => [5, 9, 1, 1, 0],  "T" => [4, 7, 1, 2, 0],
    "C" => [3, 5, 1, 1, 1],   "L" => [6, 11, 1, 1, 0], "I" => [6, 11, 1, 1, 0],
    "N" => [4, 6, 2, 2, 0],   "D" => [4, 5, 1, 3, 0],  "Q" => [5, 8, 2, 2, 0],
    "K" => [6, 12, 2, 1, 0],  "E" => [5, 7, 1, 3, 0],  "M" => [5, 9, 1, 1, 1],
    "H" => [6, 7, 3, 1, 0],   "F" => [9, 9, 1, 1, 0],  "R" => [6, 12, 4, 1, 0],
    "Y" => [9, 9, 1, 2, 0],   "W" => [11, 10, 2, 1, 0]
  }.freeze

  WATER = [0, 2, 0, 1, 0].freeze
  ACETYL = [2, 2, 0, 1, 0].freeze     # N-terminal COCH3 replaces H
  AMIDE = [0, 1, 1, -1, 0].freeze     # C-terminal NH2 replaces OH
  DISULFIDE = [0, -2, 0, 0, 0].freeze # each bond removes two H

  AVERAGE = [12.011, 1.008, 14.007, 15.999, 32.06].freeze
  MONOISOTOPIC = [12.0, 1.00782503223, 14.00307400443, 15.99491461957, 31.9720711744].freeze
  PROTON = 1.007276466621

  attr_reader :sequence, :composition

  # sequence   - one-letter codes for the 20 standard amino acids. Case and spaces are ignored.
  # acetyl     - true when the N-terminus is acetylated.
  # amide      - true when the C-terminus is an amide.
  # disulfides - number of disulfide bonds within the peptide.
  def initialize(sequence, acetyl: false, amide: false, disulfides: 0)
    @sequence = sequence.gsub(/\s+/, "").upcase(:ascii)
    raise ArgumentError, "sequence is empty" if @sequence.empty?

    unknown = @sequence.chars.uniq - RESIDUES.keys
    raise ArgumentError, "unknown amino acid: #{unknown.join(', ')}" unless unknown.empty?
    unless disulfides.is_a?(Integer) && disulfides.between?(0, @sequence.count("C") / 2)
      raise ArgumentError, "disulfides needs two cysteines per bond"
    end

    parts = @sequence.chars.map { |aa| RESIDUES[aa] } + [WATER] + [DISULFIDE] * disulfides
    parts << ACETYL if acetyl
    parts << AMIDE if amide
    @composition = ELEMENTS.zip(parts.transpose.map(&:sum)).to_h.freeze
  end

  def formula
    composition.reject { |_, n| n.zero? }.map { |element, n| n == 1 ? element.to_s : "#{element}#{n}" }.join
  end

  # Average mass in g/mol, the value printed as molecular weight.
  def average_mass
    weigh(AVERAGE).round(3)
  end

  # Mass in Da of the molecule made only of the most common isotopes.
  def monoisotopic_mass
    weigh(MONOISOTOPIC).round(5)
  end

  # Monoisotopic m/z of the [M + nH]n+ ion.
  def mz(charge = 1)
    raise ArgumentError, "charge must be a positive integer" unless charge.is_a?(Integer) && charge.positive?

    ((weigh(MONOISOTOPIC) + charge * PROTON) / charge).round(4)
  end

  private

  def weigh(masses)
    composition.values.zip(masses).sum { |n, mass| n * mass }
  end
end
