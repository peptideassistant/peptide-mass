//! Works out the formula, average mass, monoisotopic mass and m/z of a linear
//! peptide from its one-letter sequence.
//!
//! ```
//! use peptide_mass::{Options, Peptide};
//!
//! let oxytocin = Peptide::new("CYIQNCPLG", Options { amide: true, disulfides: 1, ..Default::default() })?;
//! assert_eq!(oxytocin.formula(), "C43H66N12O12S2");
//! assert_eq!(format!("{:.3}", oxytocin.average_mass()), "1007.193");
//! assert_eq!(format!("{:.5}", oxytocin.monoisotopic_mass()), "1006.43646");
//! assert_eq!(format!("{:.4}", oxytocin.mz(2)), "504.2255");
//! # Ok::<(), peptide_mass::Error>(())
//! ```
//!
//! Only the 20 standard amino acids are read. The mass is for the peptide itself:
//! salts such as acetate or trifluoroacetate, and any water, are not included.
#![forbid(unsafe_code)]
#![warn(missing_docs)]

use std::fmt;

/// Counts of C, H, N, O and S, in that order.
type Atoms = [i64; 5];

const ELEMENTS: [&str; 5] = ["C", "H", "N", "O", "S"];

const WATER: Atoms = [0, 2, 0, 1, 0];
const ACETYL: Atoms = [2, 2, 0, 1, 0]; // N-terminal COCH3 replaces H
const AMIDE: Atoms = [0, 1, 1, -1, 0]; // C-terminal NH2 replaces OH
const DISULFIDE: Atoms = [0, -2, 0, 0, 0]; // each bond removes two H

const AVERAGE: [f64; 5] = [12.011, 1.008, 14.007, 15.999, 32.06];
const MONOISOTOPIC: [f64; 5] = [12.0, 1.00782503223, 14.00307400443, 15.99491461957, 31.9720711744];
const PROTON: f64 = 1.007276466621;

/// The amino acid minus one water.
fn residue(letter: char) -> Option<Atoms> {
    Some(match letter {
        'G' => [2, 3, 1, 1, 0],
        'A' => [3, 5, 1, 1, 0],
        'S' => [3, 5, 1, 2, 0],
        'P' => [5, 7, 1, 1, 0],
        'V' => [5, 9, 1, 1, 0],
        'T' => [4, 7, 1, 2, 0],
        'C' => [3, 5, 1, 1, 1],
        'L' | 'I' => [6, 11, 1, 1, 0],
        'N' => [4, 6, 2, 2, 0],
        'D' => [4, 5, 1, 3, 0],
        'Q' => [5, 8, 2, 2, 0],
        'K' => [6, 12, 2, 1, 0],
        'E' => [5, 7, 1, 3, 0],
        'M' => [5, 9, 1, 1, 1],
        'H' => [6, 7, 3, 1, 0],
        'F' => [9, 9, 1, 1, 0],
        'R' => [6, 12, 4, 1, 0],
        'Y' => [9, 9, 1, 2, 0],
        'W' => [11, 10, 2, 1, 0],
        _ => return None,
    })
}

/// Changes to the plain chain. The default is none.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Options {
    /// The N-terminus is acetylated.
    pub acetyl: bool,
    /// The C-terminus is an amide.
    pub amide: bool,
    /// Number of disulfide bonds within the peptide.
    pub disulfides: usize,
}

/// Why a sequence could not be read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    /// The sequence has no letters.
    Empty,
    /// This is not one of the 20 standard amino acids.
    UnknownAminoAcid(char),
    /// There are fewer than two cysteines for each disulfide bond.
    TooFewCysteines,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Empty => write!(f, "sequence is empty"),
            Error::UnknownAminoAcid(c) => write!(f, "unknown amino acid {c:?}"),
            Error::TooFewCysteines => write!(f, "each disulfide bond needs two cysteines"),
        }
    }
}

impl std::error::Error for Error {}

/// A peptide read from its one-letter sequence.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Peptide {
    sequence: String,
    atoms: Atoms,
}

impl Peptide {
    /// Reads a one-letter sequence. Case and spaces are ignored.
    pub fn new(sequence: &str, options: Options) -> Result<Self, Error> {
        let sequence: String =
            sequence.chars().filter(|c| !c.is_whitespace()).map(|c| c.to_ascii_uppercase()).collect();
        if sequence.is_empty() {
            return Err(Error::Empty);
        }
        let mut atoms = WATER;
        let mut add = |part: Atoms, times: i64| {
            for (total, n) in atoms.iter_mut().zip(part) {
                *total += n * times;
            }
        };
        for letter in sequence.chars() {
            add(residue(letter).ok_or(Error::UnknownAminoAcid(letter))?, 1);
        }
        if options.disulfides > sequence.matches('C').count() / 2 {
            return Err(Error::TooFewCysteines);
        }
        add(DISULFIDE, options.disulfides as i64);
        add(ACETYL, options.acetyl.into());
        add(AMIDE, options.amide.into());
        Ok(Peptide { sequence, atoms })
    }

    fn weigh(&self, masses: [f64; 5]) -> f64 {
        self.atoms.iter().zip(masses).map(|(&n, mass)| n as f64 * mass).sum()
    }

    /// The sequence in capitals, without spaces.
    pub fn sequence(&self) -> &str {
        &self.sequence
    }

    /// The molecular formula, such as `C43H66N12O12S2`.
    pub fn formula(&self) -> String {
        ELEMENTS
            .iter()
            .zip(self.atoms)
            .filter(|&(_, n)| n > 0)
            .map(|(element, n)| if n > 1 { format!("{element}{n}") } else { element.to_string() })
            .collect()
    }

    /// The mass in g/mol, the value printed as molecular weight.
    pub fn average_mass(&self) -> f64 {
        self.weigh(AVERAGE)
    }

    /// The mass in Da of the molecule made only of the most common isotopes.
    pub fn monoisotopic_mass(&self) -> f64 {
        self.weigh(MONOISOTOPIC)
    }

    /// The monoisotopic m/z of the ion that carries `charge` extra protons.
    ///
    /// # Panics
    ///
    /// Panics if `charge` is 0.
    pub fn mz(&self, charge: u32) -> f64 {
        assert!(charge > 0, "charge must be 1 or more");
        let charge = f64::from(charge);
        (self.monoisotopic_mass() + charge * PROTON) / charge
    }
}
