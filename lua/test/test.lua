-- Run from the project folder: lua test/test.lua
package.path = "./?.lua;" .. package.path
local peptide_mass = require "peptide_mass"

local checks = 0
local function check(ok, label)
  checks = checks + 1
  if not ok then error("failed: " .. label, 2) end
end

-- Formula, molecular weight and monoisotopic mass as listed by PubChem (compound ID first).
local amide, bridged = { amide = true }, { amide = true, disulfides = 1 }
for _, row in ipairs {
  { 439201, "RPPGFSPFR", nil, "C50H73N15O11", 1060.2, 1059.56139820 },
  { 172198, "DRVYIHPF", nil, "C50H71N13O12", 1046.2, 1045.53451475 },
  { 443363, "YGGFM", nil, "C27H35N5O7S", 573.7, 573.22571964 },
  { 9941957, "GEPPPGKPADDAGLV", nil, "C62H98N16O22", 1419.5, 1418.7041588 },
  { 9811102, "MEHFPGP", nil, "C37H51N9O10S", 813.9, 813.34796003 },
  { 36511, "RPKPQQFFGLM", amide, "C63H98N18O13S", 1347.6, 1346.72814642 },
  { 16133648, "GIGAVLKVLTTGLPALISWIKRKRQQ", amide, "C131H229N39O31", 2846.5, 2844.7541717 },
  { 439302, "CYIQNCPLG", bridged, "C43H66N12O12S2", 1007.2, 1006.43645793 },
  { 644077, "CYFQNCPRG", bridged, "C46H65N15O12S2", 1084.2, 1083.43785491 },
  { 16130571, "SDAAVDTSSEITTKDLKEKKEVVEEAEN", { acetyl = true }, "C129H215N33O55", 3108.3, 3106.5041280 },
} do
  local cid, sequence, options, formula, average, monoisotopic = (table.unpack or unpack)(row, 1, 6)
  local peptide = peptide_mass.new(sequence, options)
  check(peptide:formula() == formula, "formula of CID " .. cid)
  check(math.abs(peptide:average_mass() - average) < 0.06, "average mass of CID " .. cid)
  check(math.abs(peptide:monoisotopic_mass() - monoisotopic) < 0.0005, "monoisotopic mass of CID " .. cid)
end

for letter, formula in pairs {
  G = "C2H5NO2", A = "C3H7NO2", S = "C3H7NO3", P = "C5H9NO2", V = "C5H11NO2",
  T = "C4H9NO3", C = "C3H7NO2S", L = "C6H13NO2", I = "C6H13NO2", N = "C4H8N2O3",
  D = "C4H7NO4", Q = "C5H10N2O3", K = "C6H14N2O2", E = "C5H9NO4", M = "C5H11NO2S",
  H = "C6H9N3O2", F = "C9H11NO2", R = "C6H14N4O2", Y = "C9H11NO3", W = "C11H12N2O2",
} do
  check(peptide_mass.new(letter):formula() == formula, "free amino acid " .. letter)
end

local angiotensin = peptide_mass.new(" drvy ihpf\n")
check(angiotensin.sequence == "DRVYIHPF", "case and spaces")
check(math.abs(angiotensin:mz() - 1046.5418) < 0.0005, "m/z at charge 1")
check(math.abs(angiotensin:mz(2) - 523.7745) < 0.0005, "m/z at charge 2")
for _, charge in ipairs { 0, -1, 1.5, "x" } do
  check(not pcall(angiotensin.mz, angiotensin, charge), "bad charge " .. charge)
end

check(not pcall(peptide_mass.new, " "), "empty sequence")
local ok, message = pcall(peptide_mass.new, "GXG")
check(not ok and message:find("unknown amino acid: X", 1, true), "unknown amino acid")
for _, n in ipairs { 1, -1, 0.5 } do
  check(not pcall(peptide_mass.new, "GCG", { disulfides = n }), "bad disulfides " .. n)
end

print(checks .. " checks passed on " .. (jit and jit.version or _VERSION))
