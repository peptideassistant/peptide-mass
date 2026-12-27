export interface PeptideOptions {
  /** The N-terminus is acetylated. */
  acetyl?: boolean;
  /** The C-terminus is an amide. */
  amide?: boolean;
  /** Number of disulfide bonds within the peptide. */
  disulfides?: number;
}

/** A linear peptide read from one-letter codes. Case and white space are ignored. */
export class Peptide {
  /** Throws a RangeError for anything other than the 20 standard amino acids. */
  constructor(sequence: string, options?: PeptideOptions);
  readonly sequence: string;
  /** Atoms of each element. */
  readonly composition: Readonly<Record<'C' | 'H' | 'N' | 'O' | 'S', number>>;
  /** Molecular formula, in the order C, H, N, O, S. */
  get formula(): string;
  /** Average mass in g/mol, the value printed as molecular weight. */
  get averageMass(): number;
  /** Mass in Da of the molecule made only of the most common isotopes. */
  get monoisotopicMass(): number;
  /** Monoisotopic m/z of the [M + nH]n+ ion. The charge defaults to 1. */
  mz(charge?: number): number;
}
