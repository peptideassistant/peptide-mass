#!/usr/bin/env node
import { parseArgs } from 'node:util';
import { Peptide } from './index.js';

const USAGE = `usage: peptide-mass SEQUENCE [--acetyl] [--amide] [--disulfides N]`;

try {
  const { values, positionals } = parseArgs({
    allowPositionals: true,
    options: {
      acetyl: { type: 'boolean' },
      amide: { type: 'boolean' },
      disulfides: { type: 'string', default: '0' },
      help: { type: 'boolean', short: 'h' },
    },
  });
  if (values.help) {
    console.log(USAGE);
  } else {
    if (positionals.length !== 1) throw new RangeError('give one sequence');
    const peptide = new Peptide(positionals[0], { ...values, disulfides: Number(values.disulfides) });
    console.log(`Formula            ${peptide.formula}`);
    console.log(`Average mass       ${peptide.averageMass.toFixed(3)} g/mol`);
    console.log(`Monoisotopic mass  ${peptide.monoisotopicMass.toFixed(5)} Da`);
    for (const charge of [1, 2, 3]) {
      console.log(`[M+${charge}H]${charge}+`.padEnd(19) + peptide.mz(charge).toFixed(4));
    }
  }
} catch (error) {
  console.error(`${USAGE}\npeptide-mass: ${error.message}`);
  process.exitCode = 2;
}
