#!/usr/bin/env python3
"""Peptide property calculator.

Usage:
    python peptide_calc.py peptides.txt   # plain list, CSV, MaxQuant peptides.txt or PEAKS export
    python peptide_calc.py peptides.txt -o out.csv --plot plots.png

Computes per peptide: length, monoisotopic mass, net charge at pH 7,
GRAVY hydrophobicity (Kyte-Doolittle) and isoelectric point (pI).
Pure Python for the calculations; matplotlib is only needed for plots.
"""
import argparse
import csv
import re
import sys

# Monoisotopic residue masses (Da)
RESIDUE_MASS = {
    "G": 57.02146, "A": 71.03711, "S": 87.03203, "P": 97.05276, "V": 99.06841,
    "T": 101.04768, "C": 103.00919, "L": 113.08406, "I": 113.08406, "N": 114.04293,
    "D": 115.02694, "Q": 128.05858, "K": 128.09496, "E": 129.04259, "M": 131.04049,
    "H": 137.05891, "F": 147.06841, "R": 156.10111, "Y": 163.06333, "W": 186.07931,
}
WATER = 18.010565

# Kyte-Doolittle hydropathy
KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}

# pKa values (EMBOSS-style set). The termini use fixed values, not residue-specific ones.
# pI and charge depend on the table: they agree with Biopython's calculator when both are given
# the same table and pH range (see tests), but differ from Biopython's *default* table.
PK_POS = {"Nterm": 8.6, "K": 10.8, "R": 12.5, "H": 6.5}
PK_NEG = {"Cterm": 3.6, "D": 3.9, "E": 4.1, "C": 8.5, "Y": 10.1}


def net_charge(seq: str, ph: float) -> float:
    charge = 1 / (1 + 10 ** (ph - PK_POS["Nterm"]))
    charge -= 1 / (1 + 10 ** (PK_NEG["Cterm"] - ph))
    for aa in seq:
        if aa in PK_POS and aa != "Nterm":
            charge += 1 / (1 + 10 ** (ph - PK_POS[aa]))
        if aa in PK_NEG and aa != "Cterm":
            charge -= 1 / (1 + 10 ** (PK_NEG[aa] - ph))
    return charge


def isoelectric_point(seq: str) -> float:
    lo, hi = 0.0, 14.0
    for _ in range(60):  # bisection
        mid = (lo + hi) / 2
        if net_charge(seq, mid) > 0:
            lo = mid
        else:
            hi = mid
    return round((lo + hi) / 2, 2)


def properties(seq: str) -> dict:
    mass = sum(RESIDUE_MASS[a] for a in seq) + WATER
    return {
        "sequence": seq,
        "length": len(seq),
        "mono_mass": round(mass, 4),
        "charge_pH7": round(net_charge(seq, 7.0), 2),
        "gravy": round(sum(KD[a] for a in seq) / len(seq), 3),
        "pI": isoelectric_point(seq),
    }


def clean_peptide(raw: str) -> str:
    """Strip PEAKS-style flanking residues (K.PEPTIDE.L), modifications
    ((+15.99), (ox), [..]) and anything that is not a letter."""
    raw = re.sub(r"\([^)]*\)|\[[^\]]*\]", "", raw.strip())  # mods first: they contain dots
    # Flanks are a single residue (or '-') plus a dot, on either side. A peptide at
    # a protein terminus has only one flank, e.g. 'L.VSESSDVLPK' or 'VSESSDVLPK.L'.
    m = re.fullmatch(r"(?:[A-Za-z-]\.)?([^.]+?)(?:\.[A-Za-z-])?", raw)
    if m:
        raw = m.group(1)
    return re.sub(r"[^A-Za-z]", "", raw).upper()


def read_sequences(path: str):
    """Return (sequences, note). Auto-detects plain lists, CSV with a
    'sequence' column, MaxQuant peptides.txt, and PEAKS exports."""
    with open(path, newline="", encoding="utf-8-sig") as fh:
        text = fh.read()
    lines = [l for l in text.splitlines() if l.strip()]
    if not lines:
        return [], "empty file"
    header = lines[0]
    delim = "\t" if "\t" in header else ("," if "," in header else None)
    if delim:
        rows = list(csv.DictReader(lines, delimiter=delim))
        if not rows:
            return [], "no data rows"
        cols = {k.strip().lower(): k for k in rows[0]}
        if "sequence" in cols:       # MaxQuant peptides.txt or simple CSV
            col, kind = cols["sequence"], "MaxQuant/CSV"
        elif "peptide" in cols:      # PEAKS (db search psm / peptides)
            col, kind = cols["peptide"], "PEAKS"
        else:
            col = None
        if col:
            skip = 0
            seqs, seen = [], set()
            for r in rows:
                # MaxQuant marks decoys and contaminants with '+'
                if any((r.get(cols[f]) or "").strip() == "+" for f in
                       ("reverse", "potential contaminant", "contaminant") if f in cols):
                    skip += 1
                    continue
                s = clean_peptide(r[col])
                if s and s not in seen:
                    seen.add(s)
                    seqs.append(s)
            note = f"{kind} format, dropped {skip} reverse/contaminant rows, deduplicated"
            return seqs, note
    seqs = [l.strip().upper() for l in lines if not l.startswith((">", "#"))]
    return seqs, "plain list"


def summarize(rows) -> str:
    """One-paragraph summary of a result set."""
    import statistics as st
    lens = [r["length"] for r in rows]
    mass = [r["mono_mass"] for r in rows]
    mhc1 = 100 * sum(8 <= n <= 11 for n in lens) / len(lens)
    return "\n".join([
        f"Peptides:        {len(rows)}",
        f"Length:          min {min(lens)}, median {st.median(lens):g}, max {max(lens)}",
        f"8-11 residues:   {mhc1:.0f}% (typical MHC class I range)",
        f"Mass (Da):       min {min(mass):.1f}, median {st.median(mass):.1f}, max {max(mass):.1f}",
        f"Median GRAVY:    {st.median(r['gravy'] for r in rows):.2f}",
        f"Median pI:       {st.median(r['pI'] for r in rows):.2f}",
    ])


def plot(rows, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
    lens = [r["length"] for r in rows]
    ax[0].hist(lens, bins=range(min(lens), max(lens) + 2), align="left", color="#4C78A8")
    ax[0].set_xticks(range(min(lens), max(lens) + 1, max(1, (max(lens) - min(lens)) // 10)))
    ax[0].set(title="Length", xlabel="residues", ylabel="peptides")
    ax[1].hist([r["mono_mass"] for r in rows], bins=15, color="#59A14F")
    ax[1].set(title="Monoisotopic mass", xlabel="Da")
    ax[2].hist([r["gravy"] for r in rows], bins=15, color="#E15759")
    ax[2].set(title="GRAVY hydrophobicity", xlabel="mean Kyte-Doolittle")
    fig.tight_layout()
    fig.savefig(out, dpi=150)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input")
    ap.add_argument("-o", "--output", default="peptide_properties.csv")
    ap.add_argument("--plot", default="peptide_plots.png")
    args = ap.parse_args()

    rows, skipped = [], []
    try:
        seqs, note = read_sequences(args.input)
    except OSError as e:
        sys.exit(f"Cannot read {args.input}: {e.strerror}")
    print(f"Input: {note}")
    for seq in seqs:
        if seq and all(a in RESIDUE_MASS for a in seq):
            rows.append(properties(seq))
        else:
            skipped.append(seq)
    if not rows:
        sys.exit("No valid peptide sequences found.")

    with open(args.output, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"{len(rows)} peptides -> {args.output}")
    print(summarize(rows))
    if skipped:
        print(f"Skipped {len(skipped)} invalid: {', '.join(skipped[:5])}")
    try:
        plot(rows, args.plot)
        print(f"Plots -> {args.plot}")
    except ImportError:
        print("matplotlib not installed; skipping plots (pip install matplotlib)")


if __name__ == "__main__":
    main()
