import 'package:peptide_mass/peptide_mass.dart';

void main() {
  final oxytocin = Peptide('CYIQNCPLG', amide: true, disulfides: 1);
  print(oxytocin.formula); // C43H66N12O12S2
  print(oxytocin.averageMass.toStringAsFixed(3)); // 1007.193
  print(oxytocin.monoisotopicMass.toStringAsFixed(5)); // 1006.43646
  print(oxytocin.mz(2).toStringAsFixed(4)); // 504.2255
}
