<?php

declare(strict_types=1);

namespace PeptideAssistant;

use InvalidArgumentException;

/**
 * Formula, average mass, monoisotopic mass and m/z of a linear peptide,
 * worked out from its one-letter sequence.
 */
final class PeptideMass
{
    private const ELEMENTS = ['C', 'H', 'N', 'O', 'S'];

    /** Atom counts (C, H, N, O, S) of each residue: the amino acid minus one water. */
    private const RESIDUES = [
        'G' => [2, 3, 1, 1, 0],   'A' => [3, 5, 1, 1, 0],  'S' => [3, 5, 1, 2, 0],
        'P' => [5, 7, 1, 1, 0],   'V' => [5, 9, 1, 1, 0],  'T' => [4, 7, 1, 2, 0],
        'C' => [3, 5, 1, 1, 1],   'L' => [6, 11, 1, 1, 0], 'I' => [6, 11, 1, 1, 0],
        'N' => [4, 6, 2, 2, 0],   'D' => [4, 5, 1, 3, 0],  'Q' => [5, 8, 2, 2, 0],
        'K' => [6, 12, 2, 1, 0],  'E' => [5, 7, 1, 3, 0],  'M' => [5, 9, 1, 1, 1],
        'H' => [6, 7, 3, 1, 0],   'F' => [9, 9, 1, 1, 0],  'R' => [6, 12, 4, 1, 0],
        'Y' => [9, 9, 1, 2, 0],   'W' => [11, 10, 2, 1, 0],
    ];

    private const WATER = [0, 2, 0, 1, 0];
    private const ACETYL = [2, 2, 0, 1, 0]; // N-terminal COCH3 replaces H
    private const AMIDE = [0, 1, 1, -1, 0]; // C-terminal NH2 replaces OH

    private const AVERAGE = [12.011, 1.008, 14.007, 15.999, 32.06];
    private const MONOISOTOPIC = [12.0, 1.00782503223, 14.00307400443, 15.99491461957, 31.9720711744];
    private const PROTON = 1.007276466621;

    public readonly string $sequence;

    /** @var array<string, int> atoms of each element, keyed C, H, N, O and S */
    public readonly array $composition;

    /**
     * @param string $sequence   one-letter codes for the 20 standard amino acids; case and spaces are ignored
     * @param bool   $acetyl     true when the N-terminus is acetylated
     * @param bool   $amide      true when the C-terminus is an amide
     * @param int    $disulfides number of disulfide bonds within the peptide
     *
     * @throws InvalidArgumentException
     */
    public function __construct(string $sequence, bool $acetyl = false, bool $amide = false, int $disulfides = 0)
    {
        $this->sequence = strtoupper((string) preg_replace('/\s+/', '', $sequence));
        if ($this->sequence === '') {
            throw new InvalidArgumentException('sequence is empty');
        }

        $residues = preg_split('//u', $this->sequence, -1, PREG_SPLIT_NO_EMPTY) ?: str_split($this->sequence);
        $unknown = array_diff(array_unique($residues), array_keys(self::RESIDUES));
        if ($unknown !== []) {
            throw new InvalidArgumentException('unknown amino acid: ' . implode(', ', $unknown));
        }
        if ($disulfides < 0 || $disulfides > intdiv(substr_count($this->sequence, 'C'), 2)) {
            throw new InvalidArgumentException('disulfides needs two cysteines per bond');
        }

        $parts = array_map(static fn (string $aa): array => self::RESIDUES[$aa], $residues);
        $parts[] = self::WATER;
        $parts[] = [0, -2 * $disulfides, 0, 0, 0]; // each bond removes two H
        if ($acetyl) {
            $parts[] = self::ACETYL;
        }
        if ($amide) {
            $parts[] = self::AMIDE;
        }

        $composition = [];
        foreach (self::ELEMENTS as $i => $element) {
            $composition[$element] = array_sum(array_column($parts, $i));
        }
        $this->composition = $composition;
    }

    public function formula(): string
    {
        $formula = '';
        foreach ($this->composition as $element => $count) {
            if ($count > 0) {
                $formula .= $element . ($count === 1 ? '' : $count);
            }
        }

        return $formula;
    }

    /** Average mass in g/mol, the value printed as molecular weight. */
    public function averageMass(): float
    {
        return round($this->weigh(self::AVERAGE), 3);
    }

    /** Mass in Da of the molecule made only of the most common isotopes. */
    public function monoisotopicMass(): float
    {
        return round($this->weigh(self::MONOISOTOPIC), 5);
    }

    /**
     * Monoisotopic m/z of the [M + nH]n+ ion.
     *
     * @throws InvalidArgumentException
     */
    public function mz(int $charge = 1): float
    {
        if ($charge < 1) {
            throw new InvalidArgumentException('charge must be a positive integer');
        }

        return round(($this->weigh(self::MONOISOTOPIC) + $charge * self::PROTON) / $charge, 4);
    }

    /** @param list<float> $masses one mass per element, in the order of ELEMENTS */
    private function weigh(array $masses): float
    {
        return array_sum(array_map(
            static fn (int $count, float $mass): float => $count * $mass,
            array_values($this->composition),
            $masses,
        ));
    }
}
