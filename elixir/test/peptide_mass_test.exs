defmodule PeptideMassTest do
  use ExUnit.Case, async: true
  doctest PeptideMass

  # Formula, molecular weight and monoisotopic mass as listed by PubChem, with the compound ID.
  @pubchem [
    {439_201, "RPPGFSPFR", [], "C50H73N15O11", 1060.2, 1059.56139820},
    {172_198, "DRVYIHPF", [], "C50H71N13O12", 1046.2, 1045.53451475},
    {443_363, "YGGFM", [], "C27H35N5O7S", 573.7, 573.22571964},
    {9_941_957, "GEPPPGKPADDAGLV", [], "C62H98N16O22", 1419.5, 1418.7041588},
    {9_811_102, "MEHFPGP", [], "C37H51N9O10S", 813.9, 813.34796003},
    {36_511, "RPKPQQFFGLM", [amide: true], "C63H98N18O13S", 1347.6, 1346.72814642},
    {16_133_648, "GIGAVLKVLTTGLPALISWIKRKRQQ", [amide: true], "C131H229N39O31", 2846.5,
     2844.7541717},
    {439_302, "CYIQNCPLG", [amide: true, disulfides: 1], "C43H66N12O12S2", 1007.2, 1006.43645793},
    {644_077, "CYFQNCPRG", [amide: true, disulfides: 1], "C46H65N15O12S2", 1084.2, 1083.43785491},
    {16_130_571, "SDAAVDTSSEITTKDLKEKKEVVEEAEN", [acetyl: true], "C129H215N33O55", 3108.3,
     3106.5041280}
  ]

  for {cid, sequence, options, formula, average, monoisotopic} <- @pubchem do
    test "matches PubChem CID #{cid}" do
      peptide = PeptideMass.new!(unquote(sequence), unquote(options))

      assert PeptideMass.formula(peptide) == unquote(formula)
      assert_in_delta PeptideMass.average_mass(peptide), unquote(average), 0.06
      assert_in_delta PeptideMass.monoisotopic_mass(peptide), unquote(monoisotopic), 0.0005
    end
  end

  test "every residue against the free amino acid" do
    formulas = %{
      "G" => "C2H5NO2",
      "A" => "C3H7NO2",
      "S" => "C3H7NO3",
      "P" => "C5H9NO2",
      "V" => "C5H11NO2",
      "T" => "C4H9NO3",
      "C" => "C3H7NO2S",
      "L" => "C6H13NO2",
      "I" => "C6H13NO2",
      "N" => "C4H8N2O3",
      "D" => "C4H7NO4",
      "Q" => "C5H10N2O3",
      "K" => "C6H14N2O2",
      "E" => "C5H9NO4",
      "M" => "C5H11NO2S",
      "H" => "C6H9N3O2",
      "F" => "C9H11NO2",
      "R" => "C6H14N4O2",
      "Y" => "C9H11NO3",
      "W" => "C11H12N2O2"
    }

    for {residue, formula} <- formulas do
      assert {residue, PeptideMass.formula(PeptideMass.new!(residue))} == {residue, formula}
    end
  end

  test "m/z" do
    angiotensin = PeptideMass.new!("DRVYIHPF")

    assert_in_delta PeptideMass.mz(angiotensin), 1046.5418, 0.0005
    assert_in_delta PeptideMass.mz(angiotensin, 2), 523.7745, 0.0005
  end

  test "ignores case and white space" do
    assert PeptideMass.new!(" ygg f\r\nm ").sequence == "YGGFM"
  end

  for {name, sequence, options, message} <- [
        {"an empty sequence", " ", [], "sequence is empty"},
        {"unknown letters", "GXBG", [], "unknown amino acid: X, B"},
        {"other characters", "GβG", [], "unknown amino acid: Β"},
        {"one cysteine", "GCG", [disulfides: 1], "disulfides needs two cysteines per bond"},
        {"negative bonds", "CC", [disulfides: -1], "disulfides needs two cysteines per bond"},
        {"part of a bond", "CC", [disulfides: 0.5], "disulfides needs two cysteines per bond"}
      ] do
    test "rejects #{name}" do
      assert_raise ArgumentError, unquote(message), fn ->
        PeptideMass.new!(unquote(sequence), unquote(options))
      end
    end
  end

  test "rejects broken text, an unknown option and a charge below one" do
    assert_raise ArgumentError, fn -> PeptideMass.new!(<<"G", 0xFF, "G">>) end
    assert_raise ArgumentError, fn -> PeptideMass.new!("G", amid: true) end

    assert_raise ArgumentError, "charge must be a positive integer", fn ->
      PeptideMass.mz(PeptideMass.new!("G"), 0)
    end
  end
end
