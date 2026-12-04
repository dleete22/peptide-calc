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

Input formats are auto-detected:

- **MaxQuant** `peptides.txt` (tab-separated, `Sequence` column). Rows flagged `Reverse` or `Potential contaminant` are dropped.
- **PEAKS** CSV exports (`Peptide` column). Flanking residues (`K.PEPTIDE.L`) and modifications (`M(+15.99)`) are stripped.
- A plain text file with one sequence per line, or a CSV with a `sequence` column.

Duplicates are collapsed. Examples are in [`examples/`](examples).

Note: masses are calculated from the unmodified sequence, so they will differ from the search engine's mass for modified peptides.

![plots](peptide_plots.png)

## Roadmap

- Include modifications in the mass calculation
- Compare length distribution with the typical 8-11 residue MHC class I range
- Add retention-time and HLA binding predictions
