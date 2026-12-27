--- Formula, average mass, monoisotopic mass and m/z of a linear peptide,
-- worked out from its one-letter sequence.
--
--   local peptide_mass = require "peptide_mass"
--   local oxytocin = peptide_mass.new("CYIQNCPLG", { amide = true, disulfides = 1 })
--   oxytocin:formula()       --> C43H66N12O12S2
--   oxytocin:average_mass()  --> 1007.193

local ELEMENTS = { "C", "H", "N", "O", "S" }

-- Atom counts (C, H, N, O, S) of each residue: the amino acid minus one water.
local RESIDUES = {
  G = { 2, 3, 1, 1, 0 },   A = { 3, 5, 1, 1, 0 },  S = { 3, 5, 1, 2, 0 },
  P = { 5, 7, 1, 1, 0 },   V = { 5, 9, 1, 1, 0 },  T = { 4, 7, 1, 2, 0 },
  C = { 3, 5, 1, 1, 1 },   L = { 6, 11, 1, 1, 0 }, I = { 6, 11, 1, 1, 0 },
  N = { 4, 6, 2, 2, 0 },   D = { 4, 5, 1, 3, 0 },  Q = { 5, 8, 2, 2, 0 },
  K = { 6, 12, 2, 1, 0 },  E = { 5, 7, 1, 3, 0 },  M = { 5, 9, 1, 1, 1 },
  H = { 6, 7, 3, 1, 0 },   F = { 9, 9, 1, 1, 0 },  R = { 6, 12, 4, 1, 0 },
  Y = { 9, 9, 1, 2, 0 },   W = { 11, 10, 2, 1, 0 },
}
local WATER = { 0, 2, 0, 1, 0 }
local ACETYL = { 2, 2, 0, 1, 0 }     -- N-terminal COCH3 replaces H
local AMIDE = { 0, 1, 1, -1, 0 }     -- C-terminal NH2 replaces OH
local DISULFIDE = { 0, -2, 0, 0, 0 } -- each bond removes two H

local AVERAGE = { 12.011, 1.008, 14.007, 15.999, 32.06 }
local MONOISOTOPIC = { 12, 1.00782503223, 14.00307400443, 15.99491461957, 31.9720711744 }
local PROTON = 1.007276466621

local Peptide = {}
Peptide.__index = Peptide

local function weigh(atoms, masses)
  local total = 0
  for i = 1, #masses do total = total + atoms[i] * masses[i] end
  return total
end

--- The molecular formula, such as C43H66N12O12S2.
function Peptide:formula()
  local parts = {}
  for i, element in ipairs(ELEMENTS) do
    local n = self.atoms[i]
    if n > 0 then parts[#parts + 1] = n == 1 and element or ("%s%d"):format(element, n) end
  end
  return table.concat(parts)
end

--- Average mass in g/mol, the value printed as molecular weight.
function Peptide:average_mass()
  return weigh(self.atoms, AVERAGE)
end

--- Mass in Da of the molecule made only of the most common isotopes.
function Peptide:monoisotopic_mass()
  return weigh(self.atoms, MONOISOTOPIC)
end

--- Monoisotopic m/z of the ion that carries `charge` extra protons (default 1).
function Peptide:mz(charge)
  charge = charge or 1
  if type(charge) ~= "number" or charge < 1 or charge % 1 ~= 0 then
    error("charge must be a whole number, 1 or more", 2)
  end
  return (self:monoisotopic_mass() + charge * PROTON) / charge
end

local peptide_mass = { _VERSION = "1.0.0" }

--- Reads a one-letter sequence. Case and spaces are ignored.
-- Options: acetyl (acetylated N-terminus), amide (C-terminal amide) and
-- disulfides (number of disulfide bonds within the peptide).
-- Raises an error for anything but the 20 standard amino acids.
function peptide_mass.new(sequence, options)
  options = options or {}
  sequence = sequence:gsub("%s+", ""):upper()
  if sequence == "" then error("sequence is empty", 2) end

  local atoms = { 0, 0, 0, 0, 0 }
  local function add(part, times)
    for i = 1, #atoms do atoms[i] = atoms[i] + part[i] * (times or 1) end
  end

  for letter in sequence:gmatch(".") do
    if not RESIDUES[letter] then error("unknown amino acid: " .. letter, 2) end
    add(RESIDUES[letter])
  end

  local disulfides = options.disulfides or 0
  local _, cysteines = sequence:gsub("C", "")
  if disulfides < 0 or disulfides % 1 ~= 0 or disulfides * 2 > cysteines then
    error("disulfides needs two cysteines per bond", 2)
  end

  add(WATER)
  add(DISULFIDE, disulfides)
  if options.acetyl then add(ACETYL) end
  if options.amide then add(AMIDE) end
  return setmetatable({ sequence = sequence, atoms = atoms }, Peptide)
end

return peptide_mass
