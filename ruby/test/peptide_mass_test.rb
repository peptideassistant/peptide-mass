# frozen_string_literal: true

require "minitest/autorun"
require "open3"
require "rbconfig"
require "peptide_mass"

class PeptideMassTest < Minitest::Test
  # Formula, molecular weight and monoisotopic mass as listed by PubChem (compound ID first).
  PUBCHEM = [
    [439_201, "RPPGFSPFR", {}, "C50H73N15O11", 1060.2, 1059.56139820],
    [172_198, "DRVYIHPF", {}, "C50H71N13O12", 1046.2, 1045.53451475],
    [443_363, "YGGFM", {}, "C27H35N5O7S", 573.7, 573.22571964],
    [9_941_957, "GEPPPGKPADDAGLV", {}, "C62H98N16O22", 1419.5, 1418.7041588],
    [9_811_102, "MEHFPGP", {}, "C37H51N9O10S", 813.9, 813.34796003],
    [36_511, "RPKPQQFFGLM", { amide: true }, "C63H98N18O13S", 1347.6, 1346.72814642],
    [16_133_648, "GIGAVLKVLTTGLPALISWIKRKRQQ", { amide: true }, "C131H229N39O31", 2846.5, 2844.7541717],
    [439_302, "CYIQNCPLG", { amide: true, disulfides: 1 }, "C43H66N12O12S2", 1007.2, 1006.43645793],
    [644_077, "CYFQNCPRG", { amide: true, disulfides: 1 }, "C46H65N15O12S2", 1084.2, 1083.43785491],
    [16_130_571, "SDAAVDTSSEITTKDLKEKKEVVEEAEN", { acetyl: true }, "C129H215N33O55", 3108.3, 3106.5041280]
  ].freeze

  def test_matches_pubchem
    PUBCHEM.each do |cid, sequence, options, formula, average, monoisotopic|
      peptide = PeptideMass.new(sequence, **options)
      assert_equal formula, peptide.formula, "CID #{cid}"
      assert_in_delta average, peptide.average_mass, 0.06, "CID #{cid}"
      assert_in_delta monoisotopic, peptide.monoisotopic_mass, 0.0005, "CID #{cid}"
    end
  end

  def test_every_residue_is_covered_by_a_free_amino_acid_formula
    formulas = {
      "G" => "C2H5NO2", "A" => "C3H7NO2", "S" => "C3H7NO3", "P" => "C5H9NO2", "V" => "C5H11NO2",
      "T" => "C4H9NO3", "C" => "C3H7NO2S", "L" => "C6H13NO2", "I" => "C6H13NO2", "N" => "C4H8N2O3",
      "D" => "C4H7NO4", "Q" => "C5H10N2O3", "K" => "C6H14N2O2", "E" => "C5H9NO4", "M" => "C5H11NO2S",
      "H" => "C6H9N3O2", "F" => "C9H11NO2", "R" => "C6H14N4O2", "Y" => "C9H11NO3", "W" => "C11H12N2O2"
    }
    assert_equal PeptideMass::RESIDUES.keys.sort, formulas.keys.sort
    formulas.each { |aa, formula| assert_equal formula, PeptideMass.new(aa).formula, aa }
  end

  def test_mz
    angiotensin = PeptideMass.new("DRVYIHPF")
    assert_in_delta 1046.5418, angiotensin.mz, 0.0005
    assert_in_delta 523.7745, angiotensin.mz(2), 0.0005
    [0, -1, 1.5, nil].each { |charge| assert_raises(ArgumentError) { angiotensin.mz(charge) } }
  end

  def test_ignores_case_and_spaces
    assert_equal PeptideMass.new("YGGFM").formula, PeptideMass.new(" ygg f\nm ").formula
  end

  def test_rejects_bad_input
    assert_raises(ArgumentError) { PeptideMass.new(" ") }
    error = assert_raises(ArgumentError) { PeptideMass.new("GXBG") }
    assert_equal "unknown amino acid: X, B", error.message
    assert_raises(ArgumentError) { PeptideMass.new("GßG") } # "ß" upper-cases to "SS"
    [1, -1, "1"].each { |n| assert_raises(ArgumentError) { PeptideMass.new("GCG", disulfides: n) } }
  end

  def test_command
    out, status = run_command("CYIQNCPLG", "--amide", "--disulfides", "1", "--charges", "2")
    assert status.success?
    assert_includes out, "C43H66N12O12S2"
    assert_includes out, "m/z [M+2H]2+"
    refute_includes out, "3+"

    [["GXG"], [], ["--nope", "G"]].each { |args| refute run_command(*args).last.success? }
  end

  private

  def run_command(*args)
    lib, exe = %w[../lib ../exe/peptide-mass].map { |path| File.expand_path(path, __dir__) }
    Open3.capture2e(RbConfig.ruby, "-I", lib, exe, *args)
  end
end
