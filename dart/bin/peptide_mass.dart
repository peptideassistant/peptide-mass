import 'dart:io';

import 'package:args/args.dart';
import 'package:peptide_mass/peptide_mass.dart';

void main(List<String> arguments) {
  final parser = ArgParser()
    ..addFlag('acetyl', negatable: false, help: 'N-terminal acetyl group')
    ..addFlag('amide', negatable: false, help: 'C-terminal amide')
    ..addOption('disulfides',
        defaultsTo: '0', help: 'Disulfide bonds within the peptide')
    ..addOption('charges', defaultsTo: '3', help: 'Show m/z up to this charge');

  try {
    final options = parser.parse(arguments);
    if (options.rest.isEmpty) {
      throw FormatException('Give a sequence, such as DRVYIHPF.');
    }
    final charges = int.parse(options.option('charges')!);
    final peptide = Peptide(
      options.rest.join(),
      acetyl: options.flag('acetyl'),
      amide: options.flag('amide'),
      disulfides: int.parse(options.option('disulfides')!),
    );
    final length = peptide.sequence.length;
    print('Sequence           ${peptide.sequence} ($length residues)');
    print('Formula            ${peptide.formula}');
    print('Average mass       ${peptide.averageMass.toStringAsFixed(3)} g/mol');
    print(
        'Monoisotopic mass  ${peptide.monoisotopicMass.toStringAsFixed(5)} Da');
    for (var z = 1; z <= charges; z++) {
      final ion = z == 1 ? '[M+H]+' : '[M+${z}H]$z+';
      print('m/z ${ion.padRight(15)}${peptide.mz(z).toStringAsFixed(4)}');
    }
  } on FormatException catch (error) {
    _fail('${error.message}\n\nUsage: peptide_mass SEQUENCE [options]\n'
        '${parser.usage}');
  } on ArgumentError catch (error) {
    _fail('${error.name}: ${error.message}');
  }
}

void _fail(String message) {
  stderr.writeln(message);
  exitCode = 64;
}
