"""Builds the peptide mass calculator spreadsheet and tests it in LibreOffice.

python3 build.py <soffice> <empty work folder>    writes peptide-mass-calculator.ots next to this file
"""
import csv, pathlib, shutil, subprocess, sys
from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.worksheet.datavalidation import DataValidation

RESIDUES = [
    ("G", "Glycine", 2, 3, 1, 1, 0), ("A", "Alanine", 3, 5, 1, 1, 0), ("S", "Serine", 3, 5, 1, 2, 0),
    ("P", "Proline", 5, 7, 1, 1, 0), ("V", "Valine", 5, 9, 1, 1, 0), ("T", "Threonine", 4, 7, 1, 2, 0),
    ("C", "Cysteine", 3, 5, 1, 1, 1), ("L", "Leucine", 6, 11, 1, 1, 0), ("I", "Isoleucine", 6, 11, 1, 1, 0),
    ("N", "Asparagine", 4, 6, 2, 2, 0), ("D", "Aspartic acid", 4, 5, 1, 3, 0), ("Q", "Glutamine", 5, 8, 2, 2, 0),
    ("K", "Lysine", 6, 12, 2, 1, 0), ("E", "Glutamic acid", 5, 7, 1, 3, 0), ("M", "Methionine", 5, 9, 1, 1, 1),
    ("H", "Histidine", 6, 7, 3, 1, 0), ("F", "Phenylalanine", 9, 9, 1, 1, 0), ("R", "Arginine", 6, 12, 4, 1, 0),
    ("Y", "Tyrosine", 9, 9, 1, 2, 0), ("W", "Tryptophan", 11, 10, 2, 1, 0),
]
AVERAGE = (12.011, 1.008, 14.007, 15.999, 32.06)
MONOISOTOPIC = (12.0, 1.00782503223, 14.00307400443, 15.99491461957, 31.9720711744)
# Formula, molecular weight and monoisotopic mass as listed by PubChem.
PUBCHEM = [
    ("RPPGFSPFR", "No", "No", 0, "C50H73N15O11", 1060.2, 1059.56139820),
    ("DRVYIHPF", "No", "No", 0, "C50H71N13O12", 1046.2, 1045.53451475),
    ("YGGFM", "No", "No", 0, "C27H35N5O7S", 573.7, 573.22571964),
    ("GEPPPGKPADDAGLV", "No", "No", 0, "C62H98N16O22", 1419.5, 1418.7041588),
    ("mehf pgp", "No", "No", 0, "C37H51N9O10S", 813.9, 813.34796003),
    ("RPKPQQFFGLM", "No", "Yes", 0, "C63H98N18O13S", 1347.6, 1346.72814642),
    ("GIGAVLKVLTTGLPALISWIKRKRQQ", "No", "Yes", 0, "C131H229N39O31", 2846.5, 2844.7541717),
    ("CYIQNCPLG", "No", "Yes", 1, "C43H66N12O12S2", 1007.2, 1006.43645793),
    ("CYFQNCPRG", "No", "Yes", 1, "C46H65N15O12S2", 1084.2, 1083.43785491),
    ("SDAAVDTSSEITTKDLKEKKEVVEEAEN", "Yes", "No", 0, "C129H215N33O55", 3108.3, 3106.5041280),
]
REJECTED = [("", 0, "Enter a sequence"), ("GXG", 0, "Only the 20 standard amino acids"), ("GßG", 0, "Only the 20 standard amino acids"), ("GCG", 1, "Each disulfide bond needs two cysteines"), ("CC", 0.5, "Each disulfide bond needs two cysteines")]

INK, TEAL, TINT = "24302F", "3F6664", "EDF2F1"
line = Side(style="thin", color="B9CBC9")


def build(sequence, acetyl, amide, disulfides):
    book = Workbook()
    sheet, table = book.active, book.create_sheet("Amino acids")
    sheet.title = "Calculator"
    font = lambda **k: Font(name="Liberation Sans", **{"size": 11, "color": INK, **k})

    first, last = 5, 4 + len(RESIDUES)
    table["A1"] = "Atoms in each amino acid residue"
    table["A1"].font = font(size=14, bold=True)
    table["A2"] = "A residue is the amino acid minus one water. The Count column reads the sequence on the first sheet."
    for column, name in enumerate(("Code", "Amino acid", "C", "H", "N", "O", "S", "Count"), 1):
        cell = table.cell(4, column, name)
        cell.font, cell.fill = font(bold=True, color="FFFFFF"), PatternFill("solid", fgColor=TEAL)
        cell.alignment = Alignment(horizontal="left" if column < 3 else "right")
    for row, residue in enumerate(RESIDUES, first):
        for column, value in enumerate(residue, 1):
            table.cell(row, column, value).font = font()
        table.cell(row, 8, f'=LEN(Calculator.B21)-LEN(SUBSTITUTE(Calculator.B21,A{row},""))'.replace("Calculator.", "Calculator!")).font = font()
    for row, (name, masses) in enumerate((("Average mass", AVERAGE), ("Monoisotopic mass", MONOISOTOPIC)), last + 2):
        table.cell(row, 2, name).font = font()
        for column, mass in enumerate(masses, 3):
            table.cell(row, column, mass).font = font()
    for column, width in zip("ABCDEFGH", (8, 22, 15, 15, 15, 15, 15, 9)):
        table.column_dimensions[column].width = width
    table.freeze_panes = "A5"
    average_row, mono_row = last + 2, last + 3

    sheet["A1"] = "Peptide mass calculator"
    sheet["A1"].font = font(size=18, bold=True)
    sheet["A2"] = "Type a sequence in one-letter codes. The results update by themselves."
    labels = {4: "Sequence", 5: "Acetylated N-terminus", 6: "Amide C-terminus", 7: "Disulfide bonds",
              9: "Formula", 10: "Average mass (g/mol)", 11: "Monoisotopic mass (Da)", 12: "[M+H]+ (m/z)",
              13: "[M+2H]2+ (m/z)", 14: "[M+3H]3+ (m/z)", 15: "Amino acids"}
    for row, text in labels.items():
        sheet.cell(row, 1, text).font = font()
        sheet.cell(row, 1).alignment = Alignment(vertical="center")
        sheet.row_dimensions[row].height = 34 if row == 4 else 19
    for row, value in zip((4, 5, 6, 7), (sequence, acetyl, amide, disulfides)):
        cell = sheet.cell(row, 2, value or (0 if row == 7 else None))
        cell.font, cell.fill = font(bold=True), PatternFill("solid", fgColor=TINT)
        cell.border = Border(line, line, line, line)
        cell.alignment = Alignment(horizontal="left", wrap_text=row == 4, vertical="center")
    sheet["C4"] = f'=IF(B21="","Enter a sequence",IF(SUM(\'Amino acids\'!H{first}:H{last})<>LEN(B21),"Only the 20 standard amino acids",IF(OR(B7<0,B7<>INT(B7),2*B7>\'Amino acids\'!H{first + 6}),"Each disulfide bond needs two cysteines","")))'
    sheet["C4"].font = font(bold=True, color="A33A2C")
    sheet["C4"].alignment = Alignment(wrap_text=True, vertical="center")

    # Working rows, below the notes: cleaned sequence, then atoms of C, H, N, O and S.
    sheet["A20"], sheet["A21"] = "Working", "Cleaned sequence"
    sheet["B21"] = '=UPPER(SUBSTITUTE(SUBSTITUTE(SUBSTITUTE(SUBSTITUTE(B4," ",""),CHAR(10),""),CHAR(13),""),CHAR(9),""))'
    ends = {"C": ("", "2", "0"), "H": ("2-2*B7", "2", "1"), "N": ("", "0", "1"), "O": ("1", "1", "-1"), "S": ("", "0", "0")}
    for i, element in enumerate("CHNOS"):
        row, column = 22 + i, "CDEFG"[i]
        water, acetyl_atoms, amide_atoms = ends[element]
        sheet.cell(row, 1, f"{element} atoms")
        sheet.cell(row, 2, f"=SUMPRODUCT('Amino acids'!{column}{first}:{column}{last},'Amino acids'!H{first}:H{last})+{water or 0}"
                           f'+IF(B5="Yes",{acetyl_atoms},0)+IF(B6="Yes",{amide_atoms},0)')
    for row in range(20, 27):
        sheet.cell(row, 1).font, sheet.cell(row, 2).font = font(size=9, color="6B7A79"), font(size=9, color="6B7A79")
        sheet.cell(row, 2).alignment = Alignment(horizontal="left")

    weigh = lambda mass_row: "+".join(f"B{22 + i}*'Amino acids'!{c}{mass_row}" for i, c in enumerate("CDEFG"))
    formula = "&".join(f'IF(B{22 + i}=0,"","{e}"&IF(B{22 + i}=1,"",B{22 + i}))' for i, e in enumerate("CHNOS"))
    results = {9: (formula, "@"), 10: (weigh(average_row), "0.000"), 11: (weigh(mono_row), "0.00000"),
               12: (f"{weigh(mono_row)}+1.007276466621", "0.0000"), 13: (f"({weigh(mono_row)})/2+1.007276466621", "0.0000"),
               14: (f"({weigh(mono_row)})/3+1.007276466621", "0.0000"), 15: ("LEN(B21)", "0")}
    for row, (expression, number_format) in results.items():
        cell = sheet.cell(row, 2, f'=IF(C4<>"","",{expression})')
        cell.font, cell.number_format = font(bold=True), "General" if number_format == "@" else number_format
        cell.alignment = Alignment(horizontal="left", vertical="center")
        sheet.cell(row, 1).border = cell.border = Border(bottom=line)

    sheet["A17"] = "The mass is for the peptide itself. Salts such as acetate or trifluoroacetate, and any water, are not included."
    sheet["A18"] = "Made with AI assistance by Peptide Assistant"
    sheet["A18"].hyperlink = "https://peptideassistant.com"
    sheet["A2"].font = sheet["A17"].font = table["A2"].font = font(size=10, color="4E5F5E")
    sheet["A18"].font = font(size=10, color=TEAL, underline="single")
    choice = DataValidation(type="list", formula1='"No,Yes"', allow_blank=False)
    sheet.add_data_validation(choice)
    choice.add("B5:B6")
    for column, width in zip("ABC", (28, 44, 44)):
        sheet.column_dimensions[column].width = width
    for s in book:
        s.sheet_view.showGridLines = False
        s.page_setup.orientation, s.page_setup.fitToWidth, s.page_setup.fitToHeight = "landscape", 1, 0
        s.sheet_properties.pageSetUpPr.fitToPage = True
    book.properties.title, book.properties.creator = "Peptide mass calculator", "Peptide Assistant"
    return book


def convert(soffice, work, kind, names):
    path = lambda p: subprocess.check_output(["wslpath", "-m", p], text=True).strip() if soffice.startswith("/mnt/") else str(p)
    subprocess.run([soffice, f"-env:UserInstallation=file:///{path(work).lstrip('/')}/profile", "--headless", "--convert-to", kind,
                    "--outdir", path(work), *[path(work / n) for n in names]], check=True, capture_output=True, timeout=100)


if __name__ == "__main__":
    soffice, work = sys.argv[1], pathlib.Path(sys.argv[2])
    cases = [c[:4] for c in PUBCHEM] + [(s, "No", "No", d) for s, d, _ in REJECTED]
    for i, case in enumerate(cases):
        build(*case).save(work / f"case{i}.xlsx")
    convert(soffice, work, "csv", [f"case{i}.xlsx" for i in range(len(cases))])
    read = lambda name: list(csv.reader(open(work / name, encoding="utf-8")))
    for i, (sequence, *_, formula, average, mono) in enumerate(PUBCHEM):
        rows = read(f"case{i}.csv")
        assert rows[8][1] == formula, (sequence, rows[8])
        assert abs(float(rows[9][1]) - average) < 0.06 and abs(float(rows[10][1]) - mono) < 0.0005, (sequence, rows[9:11])
    for i, (sequence, _, message) in enumerate(REJECTED, len(PUBCHEM)):
        rows = read(f"case{i}.csv")
        assert rows[3][2] == message and not any(r[1] for r in rows[8:15]), (sequence, rows[3], rows[8:15])
    build("CYIQNCPLG", "No", "Yes", 1).save(work / "peptide-mass-calculator.xlsx")
    convert(soffice, work, "ots", ["peptide-mass-calculator.xlsx"])
    convert(soffice, work, "csv", ["peptide-mass-calculator.ots"])
    rows = read("peptide-mass-calculator.csv")
    values = [rows[8][1]] + [round(float(r[1]), 4) for r in rows[9:15]]
    assert values == ["C43H66N12O12S2", 1007.193, 1006.4365, 1007.4437, 504.2255, 336.4861, 9], values
    shutil.copy(work / "peptide-mass-calculator.ots", pathlib.Path(__file__).parent)
    print(f"{len(cases)} cases passed, template written")
