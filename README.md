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

## Tests

```bash
python3 tests/test_peptide_calc.py
```

Covers the property calculations, input parsing (MaxQuant, PEAKS, plain lists, edge cases) and the command-line behavior.

## Validation on real data

Checked against public datasets from [PRIDE](https://www.ebi.ac.uk/pride/):

| Dataset | Format | Result |
|---|---|---|
| [PXD000171](https://www.ebi.ac.uk/pride/archive/projects/PXD000171) (HLA peptidome, proteasome inhibition) | MaxQuant `peptides.txt` | 1,771 unique peptides; calculated masses agree with MaxQuant to 0.0001 Da; 97% are 8-11 residues, peaking at 9 (typical of HLA class I) |
| [PXD068567](https://www.ebi.ac.uk/pride/archive/projects/PXD068567) (renal and bladder cancer immunopeptidome) | PEAKS `protein-peptides.csv` | 988 unique peptides; masses of unmodified peptides agree with PEAKS to 0.0001 Da |

Testing on real exports found a bug the synthetic examples missed: peptides at a protein terminus have only one flanking residue in PEAKS output, which had been left attached to the sequence. It is fixed and covered by a test.

## Roadmap

- Include modifications in the mass calculation
- Compare length distribution with the typical 8-11 residue MHC class I range
- Add retention-time and HLA binding predictions
