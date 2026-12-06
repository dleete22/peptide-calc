# peptide-calc

A small command-line tool that computes physicochemical properties for peptide sequences, a common first step in immunopeptidomics analysis.

For each peptide it reports:

- length
- monoisotopic mass (Da)
- net charge at pH 7
- GRAVY hydrophobicity (mean Kyte-Doolittle)
- isoelectric point (pI)

It also plots the length, mass and hydrophobicity distributions and prints a short summary (peptide count, length and mass ranges, share of 8-11mers).

Given PEAKS exports, it also compiles several files into one table with one row per unique peptide, keeping the charge states PEAKS observed, PSM counts, best score, proteins and modifications (see [below](#peaks-exports-and-compiling-several-files)).

## Desktop app

Prefer a window to the command line? Run:

```bash
python3 peptide_gui.py
```

Add one or more files, set filters (there is a one-click MHC class I 8-11 preset), optionally choose a known-antigen list, press **Calculate**, then browse the sortable table, the summary and the plots, and save the table as CSV or the plots as PNG. It uses the same code as the command line, so results are identical. It needs only Python's built-in `tkinter` (plus matplotlib for the plots tab).

#### Graph tab: Prism-style histograms and box plots

After **Calculate**, the **Graph** tab draws publication-style graphs and updates live as you change settings:

- **Histogram** of any numeric column (length, mass, charge, GRAVY, pI, PEAKS score, PSM count, mass difference), as counts or percent of each group, with automatic bins, a bin count, or a bin width.
- **Box plot** with Tukey, min-to-max or 10th-90th percentile whiskers, individual points over the boxes, and a mean marker.
- **Group by** any column with a few values (charge state, antigen match, specific, modifications, source file) to overlay histograms or draw one box per group (each labelled with its n).
- **Customise:** title and axis labels, axis ranges, log axes, grid, "Prism" style (open axes, outward ticks) or default style, three color palettes (including a colorblind-safe one), opacity, font, font size, line width and point size.
- **Export** to PNG, SVG, PDF or TIFF at the width, height and dpi you set. SVG and PDF keep the text editable, so you can restyle a graph in Illustrator or Inkscape. The saved file has exactly the size you entered; it does not depend on the window size.

The same graphs are available from Python: `graphs.make_graph(rows, graphs.GraphSettings(kind="box", value="pI", group="ct_antigen_match"))` returns a matplotlib figure.

On a Mac, build a double-clickable app once:

```bash
./make_mac_app.sh
```

This creates `Peptide Calculator.app` in the project folder (not committed to git), with the icon from `assets/AppIcon.icns`. `python3 tools/make_icon.py` redraws the icon (needs Pillow). Drag it to the Dock if you like. Re-run the script if you move the folder or change Python.

## Usage

```bash
pip install matplotlib   # only needed for plots
python3 peptide_calc.py sample_peptides.txt -o peptide_properties.csv --plot peptide_plots.png
```

Input formats are auto-detected:

- **MaxQuant** `peptides.txt` (tab-separated, `Sequence` column). Rows flagged `Reverse` or `Potential contaminant` are dropped.
- **PEAKS** CSV exports (`Peptide` column). Flanking residues (`K.PEPTIDE.L`) and modifications (`M(+15.99)`) are stripped.
- A plain text file with one sequence per line, or a CSV with a `sequence` column.

### Filtering

Keep only the peptides that meet your criteria with `--filter NAME=MIN:MAX` (inclusive; repeat it to combine filters):

```bash
# MHC class I length window
python3 peptide_calc.py export.csv --filter length=8:11

# combine: 8-11 residues, pI at most 7, PEAKS score at least 40
python3 peptide_calc.py export.csv --filter length=8:11 --filter pI=:7 --filter score=40:
```

- Leave one side empty for an open end (`mass=:1500`, `charge=0:`). `length=9` means exactly 9.
- Negative values work (`gravy=-1:0.5`).
- Names: `length`, `mass`, `charge`, `gravy`, `pI`, and for PEAKS input `psm_count`, `score`, `reported_mass`, `mass_diff`.
- The summary, CSV and plots then describe only the peptides that passed. The number kept is printed.
- Asking for a column the input doesn't have (for example `score` on MaxQuant data) stops with an error rather than silently ignoring the filter.

### Matching known antigens (e.g. cancer-testis antigens)

Flag, or keep only, the peptides that come from a list of known antigens:

```bash
python3 peptide_calc.py export.csv --antigens ct_antigens.txt
python3 peptide_calc.py export.csv --antigens ct_antigens.fasta --antigens-specific --filter length=8:11
```

The antigen list is a file you supply (no list is bundled, so you control which genes count). Two formats:

- **Text or CSV list**, one antigen per line. Every item on a line is an identifier and the first item is the label, so `MAGEA3,P43357` matches either. A header line and `#` comments are skipped. PEAKS exports contain UniProt accessions, not gene names, so a list of gene symbols alone will not match anything; include the accessions as well.
- **FASTA** (for example downloaded from UniProt for your antigen genes). It supplies accessions, gene names and sequences, so peptides are matched both by protein and by sequence. Sequence matching treats isoleucine and leucine as equal (mass cannot tell them apart) and also finds peptides PEAKS assigned to a different isoform. It works on any input, including MaxQuant.

Four columns are added: `ct_antigen_match` (`yes`/`no`), `ct_antigens` (which listed antigens), `ct_match_by` (`accession`, `sequence` or both) and `ct_specific`.

**Check `ct_specific` before believing a match.** Sequence matching also flags peptides that merely occur inside an antigen. For example, POTE-family proteins contain actin-like stretches, so ordinary actin peptides match `POTEE`. `ct_specific` is `yes` only when every protein the search engine assigned to the peptide is in your list, and `no` when it was also assigned to a protein outside the list (`unknown` if the input has no protein assignments). `--antigens-specific` keeps only the specific matches. A `no` can also appear when the engine used an unreviewed accession of the same antigen that your list does not contain. The run prints how many peptides matched and the counts per antigen. A list of accessions or names needs protein information, so on input without it (such as MaxQuant) use a FASTA instead.

#### Building the cancer-testis antigen list

A script builds a ready-to-use CT antigen FASTA from public sources (standard library only, no installs):

```bash
python3 tools/build_ct_antigen_list.py
```

It reads the gene list from [CTpedia](http://www.cta.lncc.br) (formerly CTdatabase; Almeida et al., *Nucleic Acids Res* 2009), looks each gene up in UniProt (about 280 requests, a few minutes), and writes to `data/ct_antigens/`:

- `ct_antigens_uniprot.fasta`: the proteins, labelled with the CTpedia gene symbols. Use this with `--antigens`.
- `ct_antigens_mapping.tsv`: each symbol with the UniProt accession and primary gene name it resolved to, so every match can be audited (UniProt sometimes files a gene under a synonym, for example NY-ESO-1's `CTAG1B` is `CTAG1A`).
- `SOURCES.txt`: the date, sources, counts and the genes with no UniProt entry.

A few CTpedia entries are printed with extra text stuck on. Four were fixed by hand and three too-ambiguous ones are skipped; both lists are at the top of the script and recorded in `SOURCES.txt`. CTpedia and UniProt change over time, so rebuild when you need a current list.

### PEAKS exports and compiling several files

Pass one or more files; they are compiled into a single table with one row per unique peptide:

```bash
python3 peptide_calc.py S01_protein-peptides.csv S02_protein-peptides.csv -o compiled.csv
```

For PEAKS tables the output also keeps what PEAKS reported, merged across all rows of the same peptide:

| Column | Meaning |
|---|---|
| `length`, `mono_mass`, `gravy`, `pI` | calculated from the sequence |
| `charge_pH7` | calculated net charge at pH 7 |
| `charge_states` | precursor charge states (`z`) PEAKS observed, e.g. `2;3` |
| `psm_count` | how many rows (PSMs) the peptide had |
| `reported_mass`, `mass_diff` | PEAKS's mass and its difference from the calculated one (about 15.995 for an oxidised methionine, 0 for unmodified) |
| `best_score` | highest -10lgP |
| `proteins`, `modifications` | all proteins and PTMs seen |
| `source_files` | which input files contained it (only when several are given) |

Duplicates are collapsed. Examples are in [`examples/`](examples).

Note: `mono_mass` is calculated from the unmodified sequence, so it differs from the search engine's mass for modified peptides. For PEAKS input, `mass_diff` shows that difference (about 15.995 for an oxidised methionine), so modified peptides are easy to spot. MaxQuant and plain-list input have no such column.

![plots](peptide_plots.png)

## Tests

```bash
python3 tests/test_peptide_calc.py
```

(This also runs `tests/test_graphs.py`.) Covers the property calculations, input parsing (MaxQuant, PEAKS, plain lists, edge cases), the command-line behavior, and small excerpts of the real datasets below (committed in `tests/data`). If [Biopython](https://biopython.org/) is installed, the tests also cross-check every property against it; without it, that test is skipped.

## Validation on real data

Checked against public datasets from [PRIDE](https://www.ebi.ac.uk/pride/):

| Dataset | Format | Result |
|---|---|---|
| [PXD000171](https://www.ebi.ac.uk/pride/archive/projects/PXD000171) (HLA peptidome, proteasome inhibition) | MaxQuant `peptides.txt` | 1,771 unique peptides; calculated masses agree with MaxQuant to 0.0001 Da; 97% are 8-11 residues, peaking at 9 (typical of HLA class I) |
| [PXD068567](https://www.ebi.ac.uk/pride/archive/projects/PXD068567) (renal and bladder cancer immunopeptidome) | PEAKS `protein-peptides.csv` | 988 unique peptides; masses of unmodified peptides agree with PEAKS to 0.0001 Da |

**Cross-check against Biopython 1.88** on all 2,759 real peptides above: monoisotopic mass and GRAVY agree to rounding; charge at pH 7 and pI agree to rounding when Biopython is given the same pKa table and pH range.

**About pI and charge:** these depend on the pKa table, and tools use different ones. This tool uses an EMBOSS-style set (listed in `peptide_calc.py`). Biopython's defaults use another set and also limit its pI search to pH 4.05-12, so its default pI values differ from this tool's (median difference about 0.4 pH units on these peptides). Compare values only between tools using the same table.

Testing on real exports found a bug the synthetic examples missed: peptides at a protein terminus have only one flanking residue in PEAKS output, which had been left attached to the sequence. It is fixed and covered by a test.

## Roadmap

- Include modifications in the mass calculation
- Add retention-time and HLA binding predictions
- Drag-and-drop files into the app window
- Statistics on the graphs (t-tests, ANOVA), saving a graph setup as a reusable template
- Optionally bundle a vetted cancer-testis antigen list

## License

MIT, see [LICENSE](LICENSE).
