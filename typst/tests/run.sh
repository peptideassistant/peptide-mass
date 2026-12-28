#!/bin/sh
# Checks the results, then that each bad input stops with the right message.
cd "$(dirname "$0")/.." || exit 1
typst=${TYPST:-typst}
"$typst" compile --root . tests/test.typ /dev/null --format pdf || exit 1
rejects() {
  if printf '#import "/lib.typ": mz, peptide\n#%s\n' "$1" | "$typst" compile --root . - /dev/null --format pdf 2>&1 | grep -qF "$2"; then
    echo "ok: $1"
  else
    echo "FAILED: $1"
    exit 1
  fi
}
rejects 'peptide(" ")' 'sequence is empty'
rejects 'peptide("GXG")' 'unknown amino acid: X'
rejects 'peptide("Gß")' 'unknown amino acid: ß'
rejects 'peptide("GCG", disulfides: 1)' 'each disulfide bond needs two cysteines'
rejects 'peptide("CC", disulfides: -1)' 'each disulfide bond needs two cysteines'
rejects 'mz(peptide("GG"), charge: 0)' 'charge must be 1 or more'
