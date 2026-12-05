#!/usr/bin/env python3
"""Peptide property calculator.

Usage:
    python peptide_calc.py peptides.txt   # plain list, CSV, MaxQuant peptides.txt or PEAKS export
    python peptide_calc.py peptides.txt -o out.csv --plot plots.png
    python peptide_calc.py peptides.txt --filter length=8:11 --filter pI=:7

--antigens LIST [--antigens-only | --antigens-specific] flags (or keeps) peptides from known antigens,
e.g. cancer-testis antigens; 'specific' drops peptides also assigned to proteins outside the list.
--filter NAME=MIN:MAX keeps peptides whose value is within the range (inclusive).
Leave one side empty for an open end (mass=:1500, charge=0:). NAME=VALUE means exactly that value.
Names: length, mass, charge, gravy, pI, and for PEAKS input psm_count, score, reported_mass, mass_diff.

Computes per peptide: length, monoisotopic mass, net charge at pH 7,
GRAVY hydrophobicity (Kyte-Doolittle) and isoelectric point (pI).
Pure Python for the calculations; matplotlib is only needed for plots.
"""
import argparse
import csv
import os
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


def _num(text, cast=float):
    try:
        return cast(str(text).strip())
    except ValueError:
        return None


def read_records(path: str):
    """Return (records, note). Each record is a dict with a cleaned 'sequence' and,
    for PEAKS tables, extra fields: z, reported_mass, score, protein, modification.
    Auto-detects plain lists, CSV with a 'sequence' column, MaxQuant peptides.txt
    and PEAKS exports (Studio / Online: protein-peptides, DB search psm, de novo)."""
    try:
        with open(path, newline="", encoding="utf-8-sig") as fh:
            text = fh.read()
    except UnicodeDecodeError:
        raise PeptideError(f"{path} is not a text file (expected a MaxQuant, PEAKS, CSV or plain-list file).")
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
        elif "peptide" in cols:      # PEAKS
            col, kind = cols["peptide"], "PEAKS"
        else:
            col = None
        if col:
            def get(r, *names):
                for n in names:
                    if n in cols:
                        return (r.get(cols[n]) or "").strip()
                return ""
            skip, records = 0, []
            for r in rows:
                # MaxQuant marks decoys and contaminants with '+'
                if any((r.get(cols[f]) or "").strip() == "+" for f in
                       ("reverse", "potential contaminant", "contaminant") if f in cols):
                    skip += 1
                    continue
                s = clean_peptide(r[col])
                if not s:
                    continue
                rec = {"sequence": s}
                if kind == "PEAKS":
                    rec.update(
                        z=_num(get(r, "z"), int),
                        reported_mass=_num(get(r, "mass")),
                        score=_num(get(r, "-10lgp")),
                        protein=get(r, "protein accession", "accession"),
                        modification=get(r, "ptm"),
                    )
                records.append(rec)
            note = f"{kind} format, {len(records)} rows, dropped {skip} reverse/contaminant rows"
            return records, note
    seqs = [l.strip().upper() for l in lines if not l.startswith((">", "#"))]
    return [{"sequence": s} for s in seqs], "plain list"


def read_sequences(path: str):
    """Return (unique sequences in file order, note)."""
    records, note = read_records(path)
    seen, seqs = set(), []
    for r in records:
        if r["sequence"] not in seen:
            seen.add(r["sequence"])
            seqs.append(r["sequence"])
    return seqs, note


def compile_records(records):
    """Merge rows (possibly from several files) into one entry per peptide sequence.
    Extra PEAKS information is summarised: charge states seen, PSM count, best score,
    proteins, modifications, and the mass PEAKS reported."""
    groups = {}
    for r in records:
        groups.setdefault(r["sequence"], []).append(r)
    out = []
    for seq, rows in groups.items():
        entry = {"sequence": seq}
        peaks = [r for r in rows if "z" in r]
        if peaks:
            join = lambda vals: ";".join(sorted({str(v) for v in vals if v not in (None, "")}))
            unmod = [r for r in peaks if not r["modification"]]
            rep = (unmod or peaks)[0]
            scores = [r["score"] for r in peaks if r["score"] is not None]
            entry.update(
                psm_count=len(peaks),
                charge_states=";".join(str(z) for z in sorted({r["z"] for r in peaks if r["z"] is not None})),
                reported_mass=rep["reported_mass"],
                best_score=max(scores) if scores else "",
                proteins=join(r["protein"] for r in peaks),
                modifications=join(r["modification"] for r in peaks),
            )
        sources = sorted({r["source_file"] for r in rows if r.get("source_file")})
        if len(sources) > 0:
            entry["source_files"] = ";".join(sources)
        out.append(entry)
    return out


FILTER_FIELDS = {
    "length": "length", "mass": "mono_mass", "mono_mass": "mono_mass",
    "charge": "charge_pH7", "charge_ph7": "charge_pH7", "gravy": "gravy", "pi": "pI",
    "psm_count": "psm_count", "psms": "psm_count", "score": "best_score", "best_score": "best_score",
    "reported_mass": "reported_mass", "mass_diff": "mass_diff",
}


def parse_filter(text: str):
    """'length=8:11' -> ('length', 8.0, 11.0). Empty side = open end; 'length=9' = exactly 9."""
    name, sep, spec = text.partition("=")
    key = name.strip().lower()
    if not sep or key not in FILTER_FIELDS:
        raise ValueError(f"bad filter '{text}': use NAME=MIN:MAX with NAME one of length, mass, "
                         "charge, gravy, pI, psm_count, score, reported_mass, mass_diff")
    lo_s, colon, hi_s = spec.partition(":")
    try:
        lo = float(lo_s) if lo_s.strip() else None
        hi = float(hi_s) if hi_s.strip() else None
        if not colon:
            hi = lo
    except ValueError:
        raise ValueError(f"bad filter '{text}': '{spec}' is not a number or MIN:MAX range")
    if lo is None and hi is None:
        raise ValueError(f"bad filter '{text}': give at least one bound")
    if lo is not None and hi is not None and lo > hi:
        raise ValueError(f"bad filter '{text}': minimum {lo:g} is greater than maximum {hi:g}")
    return FILTER_FIELDS[key], lo, hi


def apply_filters(rows, filters):
    """Keep rows inside every (field, lo, hi) range. A missing or blank value fails the filter."""
    def ok(row):
        for field, lo, hi in filters:
            v = row.get(field)
            if v is None or v == "":
                return False
            if (lo is not None and v < lo) or (hi is not None and v > hi):
                return False
        return True
    return [r for r in rows if ok(r)]


def describe_filter(field, lo, hi) -> str:
    lo_s = "" if lo is None else f"{lo:g}"
    hi_s = "" if hi is None else f"{hi:g}"
    if lo is not None and lo == hi:
        return f"{field} = {lo_s}"
    if lo is None:
        return f"{field} <= {hi_s}"
    if hi is None:
        return f"{field} >= {lo_s}"
    return f"{field} {lo_s} to {hi_s}"


_HEADER_WORDS = {"gene", "genes", "accession", "accessions", "id", "ids", "uniprot", "symbol",
                 "name", "gene_name", "gene symbol", "protein", "antigen"}


def _norm_id(token: str) -> str:
    """Upper-case an identifier and drop a UniProt isoform suffix (P43357-2 -> P43357)."""
    return re.sub(r"-\d+$", "", token.strip().upper())


def _split_ids(field: str):
    return [_norm_id(t) for t in re.split(r"[;,\s|]+", field or "") if t and t.upper() not in ("SP", "TR")]


class AntigenList:
    """A set of known antigens: identifiers (accessions, gene symbols, entry names) and,
    when a FASTA file was given, their protein sequences."""

    def __init__(self, name):
        self.name = name
        self.ids = {}        # identifier -> label shown in the output
        self.seqs = []       # (label, sequence with I -> L)
        self.count = 0


def load_antigens(path: str) -> AntigenList:
    """Read a list of antigens. Accepts a UniProt FASTA (accessions, gene names and sequences)
    or a text/CSV list with one antigen per line (first item is the label; every item on the
    line is used as an identifier, so 'MAGEA3,P43357' matches either)."""
    try:
        with open(path, encoding="utf-8-sig") as fh:
            lines = [l.rstrip("\n") for l in fh]
    except OSError as e:
        raise PeptideError(f"Cannot read antigen list {path}: {e.strerror}")
    except UnicodeDecodeError:
        raise PeptideError(f"The antigen list {path} is not a text file (expected a FASTA or a list of names/accessions).")
    ag = AntigenList(os.path.basename(path))
    if any(l.startswith(">") for l in lines):
        header, seq = None, []
        records = []
        for l in lines + [">"]:
            if l.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq)))
                header, seq = l[1:].strip(), []
            else:
                seq.append(l.strip())
        for header, sequence in records:
            parts = header.split("|")
            acc = parts[1] if len(parts) >= 3 else header.split()[0]
            entry = parts[2].split()[0] if len(parts) >= 3 else ""
            gene = re.search(r"GN=(\S+)", header)
            label = gene.group(1) if gene else (entry or acc)
            for ident in (acc, entry, gene.group(1) if gene else ""):
                if ident:
                    ag.ids[_norm_id(ident)] = label
            ag.seqs.append((label, sequence.upper().replace("I", "L")))
            ag.count += 1
    else:
        first = True
        for l in lines:
            if not l.strip() or l.lstrip().startswith("#"):
                continue
            tokens = [t for t in re.split(r"[,\t;\s]+", l.strip()) if t]
            if first and tokens[0].lower() in _HEADER_WORDS:
                first = False
                continue
            first = False
            for t in tokens:
                ag.ids[_norm_id(t)] = tokens[0]
            ag.count += 1
    if ag.count == 0:
        raise PeptideError(f"The antigen list {path} is empty.")
    return ag


def annotate_antigens(rows, ag: AntigenList):
    """Add ct_antigen_match (yes/no), ct_antigens, ct_match_by and ct_specific to every row.
    A peptide matches by accession (its protein is in the list) and/or by sequence
    (it occurs inside a listed protein's sequence; isoleucine and leucine count as equal,
    as they cannot be told apart by mass)."""
    if not any("proteins" in r for r in rows) and not ag.seqs:
        raise PeptideError("This input has no protein column to match against a list of names or "
                           "accessions. Use PEAKS input, or give a FASTA file of the antigens to "
                           "match by peptide sequence.")
    for r in rows:
        by_acc = {ag.ids[i] for i in _split_ids(r.get("proteins", "")) if i in ag.ids}
        pep = r["sequence"].replace("I", "L")
        by_seq = {label for label, s in ag.seqs if pep in s}
        how = []
        if by_acc:
            how.append("accession")
        if by_seq:
            how.append("sequence")
        labels = by_acc | by_seq
        r["ct_antigen_match"] = "yes" if labels else "no"
        r["ct_antigens"] = ";".join(sorted(labels))
        r["ct_match_by"] = "+".join(how)
        # Is the peptide specific to the listed antigens? Not if the search engine also assigned it
        # to a protein outside the list (e.g. actin peptides that happen to occur in POTE proteins).
        assigned = _split_ids(r.get("proteins", ""))
        if not labels:
            r["ct_specific"] = ""
        elif not assigned:
            r["ct_specific"] = "unknown"                    # input has no protein assignment
        else:
            r["ct_specific"] = "yes" if all(a in ag.ids for a in assigned) else "no"


def antigen_text(info) -> str:
    """Human-readable result of the antigen matching (info comes from analyze())."""
    if not info:
        return ""
    lines = [f"Antigen list:    {info['file']} ({info['n_antigens']} entries)",
             f"Matches:         {info['matched']} of {info['total']} peptides"]
    if info["matched"]:
        shared = info["matched"] - info["specific"] - info["unknown"]
        parts = [f"{info['specific']} specific to the listed antigens"]
        if shared:
            parts.append(f"{shared} also assigned to other proteins")
        if info["unknown"]:
            parts.append(f"{info['unknown']} cannot be judged (no protein assignments in the input)")
        lines[-1] += " (" + ", ".join(parts) + ")"
    if info["top"]:
        lines.append("By antigen:      " + ", ".join(f"{a} ({n})" for a, n in info["top"]))
    return "\n".join(lines)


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


def make_figure(rows):
    """Three histograms (length, mass, GRAVY) as a matplotlib Figure."""
    from matplotlib.figure import Figure

    fig = Figure(figsize=(13, 3.8))
    ax = fig.subplots(1, 3)
    lens = [r["length"] for r in rows]
    ax[0].hist(lens, bins=range(min(lens), max(lens) + 2), align="left", color="#4C78A8")
    ax[0].set_xticks(range(min(lens), max(lens) + 1, max(1, (max(lens) - min(lens)) // 10)))
    ax[0].set(title="Length", xlabel="residues", ylabel="peptides")
    ax[1].hist([r["mono_mass"] for r in rows], bins=15, color="#59A14F")
    ax[1].set(title="Monoisotopic mass", xlabel="Da")
    ax[2].hist([r["gravy"] for r in rows], bins=15, color="#E15759")
    ax[2].set(title="GRAVY hydrophobicity", xlabel="mean Kyte-Doolittle")
    fig.tight_layout()
    return fig


def plot(rows, out):
    make_figure(rows).savefig(out, dpi=150)


class PeptideError(Exception):
    """A problem the user can fix (bad file, bad filter, nothing left to report)."""


def analyze(paths, filters=(), antigens=None, antigens_only=False, antigens_specific=False):
    """Read one or more files, compile them into one row per unique peptide, calculate the
    properties and apply the filters. Shared by the command line and the app.

    antigens: path to an antigen list (see load_antigens); matching columns are added, and
    antigens_only keeps just the matching peptides; antigens_specific keeps only matches
    that the search engine did not also assign to proteins outside the list.

    Returns a dict: rows, notes (one line per file), input_rows, skipped, total (before
    filtering), filter_text, antigens (matching summary or None). Raises PeptideError for
    problems the user can fix."""
    records, notes = [], []
    for path in paths:
        try:
            recs, note = read_records(path)
        except OSError as e:
            raise PeptideError(f"Cannot read {path}: {e.strerror}")
        notes.append(f"{os.path.basename(path)}: {note}")
        for r in recs:
            r["source_file"] = os.path.basename(path)
        records.extend(recs)

    entries = compile_records(records)
    if len(paths) == 1:                           # one file: the file name adds nothing
        for e in entries:
            e.pop("source_files", None)

    rows, skipped = [], []
    for e in entries:
        seq = e["sequence"]
        if all(a in RESIDUE_MASS for a in seq):
            props = properties(seq)
            extra = {k: v for k, v in e.items() if k != "sequence"}
            if "reported_mass" in extra and extra["reported_mass"] is not None:
                extra["mass_diff"] = round(extra["reported_mass"] - props["mono_mass"], 4)
            rows.append({**props, **extra})
        else:
            skipped.append(seq)
    if not rows:
        raise PeptideError("No valid peptide sequences found.")

    antigen_info = None
    if antigens:
        ag = load_antigens(antigens)
        annotate_antigens(rows, ag)
        hits = [r for r in rows if r["ct_antigen_match"] == "yes"]
        counts = {}
        for r in hits:
            for a in r["ct_antigens"].split(";"):
                counts[a] = counts.get(a, 0) + 1
        specific = [r for r in hits if r["ct_specific"] == "yes"]
        unknown = [r for r in hits if r["ct_specific"] == "unknown"]
        antigen_info = {"file": ag.name, "n_antigens": ag.count, "matched": len(hits), "total": len(rows),
                        "specific": len(specific), "unknown": len(unknown),
                        "top": sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))[:10]}
        if antigens_specific:
            rows = specific
            if not rows and unknown:
                raise PeptideError("Specificity cannot be judged: this input has no protein assignments "
                                   f"({len(unknown)} peptides matched by sequence). Use --antigens-only instead.")
            if not rows:
                raise PeptideError("No peptides matched the antigen list specifically "
                                   f"({len(hits)} matched but are shared with proteins outside the list).")
        elif antigens_only:
            rows = hits
            if not rows:
                raise PeptideError("No peptides matched the antigen list.")

    total, filter_text = len(rows), ""
    if filters:
        for field, _, _ in filters:
            if not any(field in r for r in rows):
                raise PeptideError(f"Cannot filter on '{field}': this input has no such column.")
        rows = apply_filters(rows, filters)
        filter_text = ", ".join(describe_filter(*f) for f in filters)
        if not rows:
            raise PeptideError("No peptides passed the filters.")
    return {"rows": rows, "notes": notes, "input_rows": len(records), "skipped": skipped,
            "total": total, "filter_text": filter_text, "antigens": antigen_info}


def write_csv(rows, path):
    fields = list(rows[0])
    for r in rows:
        fields += [k for k in r if k not in fields]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, restval="")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", nargs="+", help="one or more input files (they are compiled into one table)")
    ap.add_argument("-o", "--output", default="peptide_properties.csv")
    ap.add_argument("--plot", default="peptide_plots.png")
    ap.add_argument("--filter", action="append", default=[], metavar="NAME=MIN:MAX",
                    help="keep only peptides in range, e.g. length=8:11 (repeatable)")
    ap.add_argument("--antigens", metavar="FILE",
                    help="list of known antigens (UniProt accessions/gene names, or a FASTA); "
                         "adds ct_antigen_match columns")
    ap.add_argument("--antigens-only", action="store_true",
                    help="with --antigens: keep only peptides that match the list")
    ap.add_argument("--antigens-specific", action="store_true",
                    help="with --antigens: keep only matches not also assigned to proteins outside the list")
    args = ap.parse_args()
    if (args.antigens_only or args.antigens_specific) and not args.antigens:
        ap.error("--antigens-only / --antigens-specific need --antigens FILE")
    try:
        filters = [parse_filter(f) for f in args.filter]
    except ValueError as e:
        ap.error(str(e))

    try:
        result = analyze(args.input, filters, args.antigens, args.antigens_only, args.antigens_specific)
    except PeptideError as e:
        sys.exit(str(e))
    rows = result["rows"]
    for note in result["notes"]:
        print(note)
    if filters:
        print(f"Filter ({result['filter_text']}): kept {len(rows)} of {result['total']} peptides")
    try:
        write_csv(rows, args.output)
    except OSError as e:
        sys.exit(f"Cannot write {args.output}: {e.strerror}")
    after = " after filtering" if filters else ""
    print(f"{len(rows)} unique peptides{after} (from {result['input_rows']} input rows) -> {args.output}")
    print(summarize(rows))
    if result["antigens"]:
        print(antigen_text(result["antigens"]))
    if result["skipped"]:
        print(f"Skipped {len(result['skipped'])} invalid: {', '.join(result['skipped'][:5])}")
    try:
        plot(rows, args.plot)
        print(f"Plots -> {args.plot}")
    except ImportError:
        print("matplotlib not installed; skipping plots (pip install matplotlib)")
    except OSError as e:
        sys.exit(f"Results were saved, but the plots could not be written to {args.plot}: {e.strerror}")


if __name__ == "__main__":
    main()
