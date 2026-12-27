defmodule PeptideMass.MixProject do
  use Mix.Project

  def project do
    [
      app: :peptide_mass,
      version: "1.0.0",
      elixir: "~> 1.14",
      name: "PeptideMass",
      description:
        "Formula, average mass, monoisotopic mass and m/z of a linear peptide from its one-letter sequence.",
      homepage_url: "https://peptideassistant.com/go/peptidemass",
      deps: [{:ex_doc, "~> 0.34", only: :dev, runtime: false}],
      docs: [main: "readme", extras: ["README.md"]],
      package: [
        licenses: ["MIT"],
        links: %{
          "Homepage" => "https://peptideassistant.com/go/peptidemass",
          "Peptide Assistant" => "https://peptideassistant.com"
        },
        files: ~w(lib mix.exs README.md LICENSE .formatter.exs)
      ]
    ]
  end

  def application, do: []
end
