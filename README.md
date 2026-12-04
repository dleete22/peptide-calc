# peptide-calc

A small command-line tool that computes physicochemical properties for peptide sequences, a common first step in immunopeptidomics analysis.

For each peptide it reports:

- length
- monoisotopic mass (Da)
- net charge at pH 7
- GRAVY hydrophobicity (mean Kyte-Doolittle)
- isoelectric point (pI)

It also plots the length, mass and hydrophobicity distributions.

## Usage

```bash
pip install matplotlib   # only needed for plots
python3 peptide_calc.py sample_peptides.txt -o peptide_properties.csv --plot peptide_plots.png
```

Input is a text file with one sequence per line, or a CSV with a `sequence` column.

![plots](peptide_plots.png)

## Roadmap

- Read MaxQuant / PEAKS output directly
- Compare length distribution with the typical 8-11 residue MHC class I range
- Add retention-time and HLA binding predictions
