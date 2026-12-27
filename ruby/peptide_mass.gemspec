# frozen_string_literal: true

require_relative "lib/peptide_mass"

Gem::Specification.new do |s|
  s.name = "peptide_mass"
  s.version = PeptideMass::VERSION
  s.summary = "Formula, molecular weight and m/z of a peptide from its sequence"
  s.description = "Works out the formula, average mass, monoisotopic mass and m/z of a linear peptide from its " \
                  "one-letter sequence. Handles an acetylated N-terminus, an amidated C-terminus and disulfide " \
                  "bonds. Includes a command line tool and has no dependencies."
  s.authors = ["Peptide Assistant"]
  s.homepage = "https://peptideassistant.com"
  s.license = "MIT"
  s.required_ruby_version = ">= 3.0"
  s.files = Dir["lib/**/*.rb", "exe/*", "README.md", "LICENSE"]
  s.bindir = "exe"
  s.executables = ["peptide-mass"]
end
