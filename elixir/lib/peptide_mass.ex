defmodule PeptideMass do
  @moduledoc """
  Formula, average mass, monoisotopic mass and m/z of a linear peptide, worked
  out from its one-letter sequence.

      iex> oxytocin = PeptideMass.new!("CYIQNCPLG", amide: true, disulfides: 1)
      iex> PeptideMass.formula(oxytocin)
      "C43H66N12O12S2"
      iex> PeptideMass.average_mass(oxytocin)
      1007.193
      iex> PeptideMass.monoisotopic_mass(oxytocin)
      1006.43646
      iex> PeptideMass.mz(oxytocin, 2)
      504.2255
  """

  @elements [:C, :H, :N, :O, :S]

  # Atom counts (C, H, N, O, S) of each residue: the amino acid minus one water.
  @residues %{
    "G" => [2, 3, 1, 1, 0],
    "A" => [3, 5, 1, 1, 0],
    "S" => [3, 5, 1, 2, 0],
    "P" => [5, 7, 1, 1, 0],
    "V" => [5, 9, 1, 1, 0],
    "T" => [4, 7, 1, 2, 0],
    "C" => [3, 5, 1, 1, 1],
    "L" => [6, 11, 1, 1, 0],
    "I" => [6, 11, 1, 1, 0],
    "N" => [4, 6, 2, 2, 0],
    "D" => [4, 5, 1, 3, 0],
    "Q" => [5, 8, 2, 2, 0],
    "K" => [6, 12, 2, 1, 0],
    "E" => [5, 7, 1, 3, 0],
    "M" => [5, 9, 1, 1, 1],
    "H" => [6, 7, 3, 1, 0],
    "F" => [9, 9, 1, 1, 0],
    "R" => [6, 12, 4, 1, 0],
    "Y" => [9, 9, 1, 2, 0],
    "W" => [11, 10, 2, 1, 0]
  }

  @water [0, 2, 0, 1, 0]
  # N-terminal COCH3 replaces H
  @acetyl [2, 2, 0, 1, 0]
  # C-terminal NH2 replaces OH
  @amide [0, 1, 1, -1, 0]

  @average [12.011, 1.008, 14.007, 15.999, 32.06]
  @monoisotopic [12.0, 1.00782503223, 14.00307400443, 15.99491461957, 31.9720711744]
  @proton 1.007276466621

  @enforce_keys [:sequence, :composition]
  defstruct [:sequence, :composition]

  @typedoc "`composition` holds the atoms of each element, keyed `:C`, `:H`, `:N`, `:O` and `:S`."
  @type t :: %__MODULE__{
          sequence: String.t(),
          composition: %{required(:C | :H | :N | :O | :S) => non_neg_integer()}
        }

  @doc """
  Reads a sequence of one-letter codes. Case and white space are ignored.

  Raises `ArgumentError` for anything other than the 20 standard amino acids.

  ## Options

    * `:acetyl` - `true` when the N-terminus is acetylated
    * `:amide` - `true` when the C-terminus is an amide
    * `:disulfides` - number of disulfide bonds within the peptide
  """
  @spec new!(String.t(), acetyl: boolean(), amide: boolean(), disulfides: non_neg_integer()) ::
          t()
  def new!(sequence, options \\ []) when is_binary(sequence) do
    options = Keyword.validate!(options, acetyl: false, amide: false, disulfides: 0)
    disulfides = options[:disulfides]

    residues =
      sequence
      |> String.graphemes()
      |> Enum.reject(&(&1 =~ ~r/^\s+$/))
      |> Enum.map(&String.upcase/1)

    if residues == [], do: raise(ArgumentError, "sequence is empty")

    case residues |> Enum.uniq() |> Enum.reject(&is_map_key(@residues, &1)) do
      [] -> :ok
      unknown -> raise ArgumentError, "unknown amino acid: " <> Enum.join(unknown, ", ")
    end

    unless is_integer(disulfides) and
             disulfides in 0..div(Enum.count(residues, &(&1 == "C")), 2) do
      raise ArgumentError, "disulfides needs two cysteines per bond"
    end

    # Each disulfide bond removes two H.
    parts =
      [@water, [0, -2 * disulfides, 0, 0, 0]] ++
        if(options[:acetyl], do: [@acetyl], else: []) ++
        if(options[:amide], do: [@amide], else: []) ++
        Enum.map(residues, &@residues[&1])

    %__MODULE__{
      sequence: Enum.join(residues),
      composition: Map.new(Enum.zip(@elements, Enum.zip_with(parts, &Enum.sum/1)))
    }
  end

  @doc "Molecular formula, in the order C, H, N, O, S."
  @spec formula(t()) :: String.t()
  def formula(%__MODULE__{composition: composition}) do
    for element <- @elements, (count = composition[element]) > 0, into: "" do
      if count == 1, do: "#{element}", else: "#{element}#{count}"
    end
  end

  @doc "Average mass in g/mol, the value printed as molecular weight."
  @spec average_mass(t()) :: float()
  def average_mass(%__MODULE__{} = peptide), do: Float.round(weigh(peptide, @average), 3)

  @doc "Mass in Da of the molecule made only of the most common isotopes."
  @spec monoisotopic_mass(t()) :: float()
  def monoisotopic_mass(%__MODULE__{} = peptide),
    do: Float.round(weigh(peptide, @monoisotopic), 5)

  @doc "Monoisotopic m/z of the [M + nH]n+ ion."
  @spec mz(t(), pos_integer()) :: float()
  def mz(peptide, charge \\ 1)

  def mz(%__MODULE__{} = peptide, charge) when is_integer(charge) and charge > 0,
    do: Float.round((weigh(peptide, @monoisotopic) + charge * @proton) / charge, 4)

  def mz(%__MODULE__{}, _charge),
    do: raise(ArgumentError, "charge must be a positive integer")

  defp weigh(%{composition: composition}, masses) do
    @elements |> Enum.zip_with(masses, &(composition[&1] * &2)) |> Enum.sum()
  end
end
