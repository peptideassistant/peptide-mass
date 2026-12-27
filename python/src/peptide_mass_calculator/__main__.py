from __future__ import annotations

import argparse

from . import Peptide


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        prog="peptide-mass", description="Formula and mass of a peptide from its one-letter sequence."
    )
    parser.add_argument("sequence")
    parser.add_argument("--acetyl", action="store_true", help="the N-terminus is acetylated")
    parser.add_argument("--amide", action="store_true", help="the C-terminus is an amide")
    parser.add_argument("--disulfides", type=int, default=0, metavar="N", help="disulfide bonds within the peptide")
    options = vars(parser.parse_args(argv))
    try:
        peptide = Peptide(options.pop("sequence"), **options)
    except ValueError as error:
        parser.error(str(error))
    print(f"Formula            {peptide.formula}")
    print(f"Average mass       {peptide.average_mass:.3f} g/mol")
    print(f"Monoisotopic mass  {peptide.monoisotopic_mass:.5f} Da")
    for charge in (1, 2, 3):
        print(f"[M+{charge}H]{charge}+".ljust(19) + f"{peptide.mz(charge):.4f}")


if __name__ == "__main__":
    main()
