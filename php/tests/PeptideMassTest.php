<?php

declare(strict_types=1);

namespace PeptideAssistant\Tests;

use InvalidArgumentException;
use PeptideAssistant\PeptideMass;
use PHPUnit\Framework\Attributes\DataProvider;
use PHPUnit\Framework\TestCase;

final class PeptideMassTest extends TestCase
{
    /** Formula, molecular weight and monoisotopic mass as listed by PubChem, keyed by compound ID. */
    public static function pubchem(): array
    {
        return [
            'CID 439201' => ['RPPGFSPFR', [], 'C50H73N15O11', 1060.2, 1059.56139820],
            'CID 172198' => ['DRVYIHPF', [], 'C50H71N13O12', 1046.2, 1045.53451475],
            'CID 443363' => ['YGGFM', [], 'C27H35N5O7S', 573.7, 573.22571964],
            'CID 9941957' => ['GEPPPGKPADDAGLV', [], 'C62H98N16O22', 1419.5, 1418.7041588],
            'CID 9811102' => ['MEHFPGP', [], 'C37H51N9O10S', 813.9, 813.34796003],
            'CID 36511' => ['RPKPQQFFGLM', ['amide' => true], 'C63H98N18O13S', 1347.6, 1346.72814642],
            'CID 16133648' => ['GIGAVLKVLTTGLPALISWIKRKRQQ', ['amide' => true], 'C131H229N39O31', 2846.5, 2844.7541717],
            'CID 439302' => ['CYIQNCPLG', ['amide' => true, 'disulfides' => 1], 'C43H66N12O12S2', 1007.2, 1006.43645793],
            'CID 644077' => ['CYFQNCPRG', ['amide' => true, 'disulfides' => 1], 'C46H65N15O12S2', 1084.2, 1083.43785491],
            'CID 16130571' => ['SDAAVDTSSEITTKDLKEKKEVVEEAEN', ['acetyl' => true], 'C129H215N33O55', 3108.3, 3106.5041280],
        ];
    }

    #[DataProvider('pubchem')]
    public function testMatchesPubChem(string $sequence, array $options, string $formula, float $average, float $monoisotopic): void
    {
        $peptide = new PeptideMass($sequence, ...$options);

        self::assertSame($formula, $peptide->formula());
        self::assertEqualsWithDelta($average, $peptide->averageMass(), 0.06);
        self::assertEqualsWithDelta($monoisotopic, $peptide->monoisotopicMass(), 0.0005);
    }

    public function testEveryResidueAgainstTheFreeAminoAcid(): void
    {
        $formulas = [
            'G' => 'C2H5NO2', 'A' => 'C3H7NO2', 'S' => 'C3H7NO3', 'P' => 'C5H9NO2', 'V' => 'C5H11NO2',
            'T' => 'C4H9NO3', 'C' => 'C3H7NO2S', 'L' => 'C6H13NO2', 'I' => 'C6H13NO2', 'N' => 'C4H8N2O3',
            'D' => 'C4H7NO4', 'Q' => 'C5H10N2O3', 'K' => 'C6H14N2O2', 'E' => 'C5H9NO4', 'M' => 'C5H11NO2S',
            'H' => 'C6H9N3O2', 'F' => 'C9H11NO2', 'R' => 'C6H14N4O2', 'Y' => 'C9H11NO3', 'W' => 'C11H12N2O2',
        ];
        foreach ($formulas as $aa => $formula) {
            self::assertSame($formula, (new PeptideMass($aa))->formula(), $aa);
        }
    }

    public function testMz(): void
    {
        $angiotensin = new PeptideMass('DRVYIHPF');

        self::assertEqualsWithDelta(1046.5418, $angiotensin->mz(), 0.0005);
        self::assertEqualsWithDelta(523.7745, $angiotensin->mz(2), 0.0005);
    }

    public function testReadmeExample(): void
    {
        $oxytocin = new PeptideMass('CYIQNCPLG', amide: true, disulfides: 1);

        self::assertSame('C43H66N12O12S2', $oxytocin->formula());
        self::assertSame(1007.193, $oxytocin->averageMass());
        self::assertSame(1006.43646, $oxytocin->monoisotopicMass());
        self::assertSame(504.2255, $oxytocin->mz(2));
    }

    public function testIgnoresCaseAndSpaces(): void
    {
        self::assertSame('YGGFM', (new PeptideMass(" ygg f\nm "))->sequence);
    }

    public static function badInput(): array
    {
        return [
            'empty' => [static fn () => new PeptideMass(' '), 'sequence is empty'],
            'unknown letters' => [static fn () => new PeptideMass('GXBG'), 'unknown amino acid: X, B'],
            'not a letter' => [static fn () => new PeptideMass('GβG'), 'unknown amino acid: β'],
            'broken text' => [static fn () => new PeptideMass("G\xFFG"), 'unknown amino acid: '],
            'one cysteine' => [static fn () => new PeptideMass('GCG', disulfides: 1), 'disulfides needs two cysteines per bond'],
            'negative bonds' => [static fn () => new PeptideMass('CC', disulfides: -1), 'disulfides needs two cysteines per bond'],
            'no charge' => [static fn () => (new PeptideMass('G'))->mz(0), 'charge must be a positive integer'],
        ];
    }

    #[DataProvider('badInput')]
    public function testRejects(callable $call, string $message): void
    {
        $this->expectException(InvalidArgumentException::class);
        $this->expectExceptionMessage($message);
        $call();
    }
}
