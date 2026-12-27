#| Formula, average mass, monoisotopic mass and m/z of a linear peptide,
#| worked out from its one-letter sequence.
unit class Peptide::Mass;

constant @ELEMENTS = <C H N O S>;

# Atom counts (C, H, N, O, S) of each residue: the amino acid minus one water.
constant %RESIDUES =
    G => (2, 3, 1, 1, 0),   A => (3, 5, 1, 1, 0),  S => (3, 5, 1, 2, 0),
    P => (5, 7, 1, 1, 0),   V => (5, 9, 1, 1, 0),  T => (4, 7, 1, 2, 0),
    C => (3, 5, 1, 1, 1),   L => (6, 11, 1, 1, 0), I => (6, 11, 1, 1, 0),
    N => (4, 6, 2, 2, 0),   D => (4, 5, 1, 3, 0),  Q => (5, 8, 2, 2, 0),
    K => (6, 12, 2, 1, 0),  E => (5, 7, 1, 3, 0),  M => (5, 9, 1, 1, 1),
    H => (6, 7, 3, 1, 0),   F => (9, 9, 1, 1, 0),  R => (6, 12, 4, 1, 0),
    Y => (9, 9, 1, 2, 0),   W => (11, 10, 2, 1, 0);

constant @WATER     = 0, 2, 0, 1, 0;
constant @ACETYL    = 2, 2, 0, 1, 0;    # N-terminal COCH3 replaces H
constant @AMIDE     = 0, 1, 1, -1, 0;   # C-terminal NH2 replaces OH
constant @DISULFIDE = 0, -2, 0, 0, 0;   # each bond removes two H

constant @AVERAGE      = 12.011, 1.008, 14.007, 15.999, 32.06;
constant @MONOISOTOPIC = 12, 1.00782503223, 14.00307400443, 15.99491461957, 31.9720711744;
constant PROTON = 1.007276466621;

has Str $.sequence is required;
has Int @!atoms is built;

#| Reads a one-letter sequence. Case and spaces are ignored.
#| Dies for anything but the 20 standard amino acids.
method new(Str $input, Bool :$acetyl = False, Bool :$amide = False, UInt :$disulfides = 0) {
    my @letters = $input.comb(/\S/);
    die 'sequence is empty' unless @letters;

    # Checked one letter at a time: "ß" upper-cases to "SS", two serines.
    with @letters.first({ %RESIDUES{.uc}:!exists }) { die "unknown amino acid: $_" }
    @letters .= map(*.uc);
    my $sequence = @letters.join;
    die 'disulfides needs two cysteines per bond' if $disulfides * 2 > @letters.grep('C');

    my Int @atoms = @WATER;
    @atoms = @atoms Z+ %RESIDUES{$_}.list for @letters;
    @atoms = @atoms Z+ @DISULFIDE for ^$disulfides;
    @atoms = @atoms Z+ @ACETYL if $acetyl;
    @atoms = @atoms Z+ @AMIDE if $amide;
    self.bless(:$sequence, :@atoms)
}

#| The molecular formula, such as C43H66N12O12S2.
method formula(--> Str) {
    (@ELEMENTS Z @!atoms).map(-> ($element, $n) { $n > 1 ?? "$element$n" !! $n ?? $element !! '' }).join
}

#| Average mass in g/mol, the value printed as molecular weight.
method average-mass(--> Real) { [+] @!atoms Z* @AVERAGE }

#| Mass in Da of the molecule made only of the most common isotopes.
method monoisotopic-mass(--> Real) { [+] @!atoms Z* @MONOISOTOPIC }

#| Monoisotopic m/z of the ion that carries $charge extra protons.
method mz(Int $charge where * > 0 = 1 --> Real) { (self.monoisotopic-mass + $charge * PROTON) / $charge }
