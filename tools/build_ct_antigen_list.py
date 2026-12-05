#!/usr/bin/env python3
"""Build a cancer-testis (CT) antigen list for peptide_calc's --antigens option.

Steps
  1. Read the gene list from CTpedia (formerly CTdatabase; Almeida et al., Nucleic Acids Res 2009,
     http://www.cta.lncc.br).
  2. For each gene, ask UniProt (rest.uniprot.org) for the human protein(s): Swiss-Prot entries
     if there are any, otherwise unreviewed ones. Synonym matches count, because UniProt often
     files a gene under another primary name (NY-ESO-1's CTAG1B is filed under CTAG1A).
  3. Write a FASTA whose records are labelled with the CTpedia symbol, a mapping table so every
     match can be audited, and a short sources/provenance file.

Usage
    python3 tools/build_ct_antigen_list.py                    # writes to data/ct_antigens/
    python3 tools/build_ct_antigen_list.py --out my_list/ --delay 0.3

Only Python's standard library is used. It makes about 280 requests to UniProt (a few minutes).
Then:  python3 peptide_calc.py export.csv --antigens data/ct_antigens/ct_antigens_uniprot.fasta
"""
import argparse
import html
import os
import re
import sys
import time
import urllib.parse
import urllib.request
from datetime import date

CTPEDIA_URL = "http://www.cta.lncc.br/"
UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"
USER_AGENT = "peptide-calc-list-builder"
HUMAN = 9606

# CTpedia prints a few entries with extra text glued on. These were fixed by hand; check them if
# you care. Anything else that does not look like a gene symbol is reported, not guessed.
MANUAL_FIXES = {
    "cyclin A1": "CCNA1",
    "HIWI, MIWI, PIWI": "PIWIL1",
    "MAGEA9BLOC728269": "MAGEA9B",
    "XAGE2BCTD-2267G17.3": "XAGE2B",
}
SKIP = {"EDAG, NDR", "GOLGAGL2 FA", "XAGE-4RP11-167P23.2"}   # too ambiguous to guess

MIN_GENES = 150   # CTpedia lists ~277; far fewer means the page layout changed


class BuildError(Exception):
    pass


def http_get(url: str, timeout: int = 60) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", errors="replace")


def parse_ctpedia_genes(page: str):
    """Gene entries from the CTpedia page, as written there (aliases removed)."""
    names = []
    for _num, label in re.findall(r'<a[^>]*href=["\']summary_(\d+)\.html["\'][^>]*>(.*?)</a>', page, re.S):
        text = html.unescape(re.sub(r"<[^>]+>", "", label)).strip()
        symbol = text.split("Alias:")[0].strip()
        if symbol:
            names.append(symbol)
    return names


def clean_symbols(names):
    """Apply MANUAL_FIXES/SKIP. Returns (symbols to query, entries skipped, entries that look odd)."""
    symbols, skipped, odd = [], [], []
    for n in names:
        if n in SKIP:
            skipped.append(n)
            continue
        fixed = MANUAL_FIXES.get(n, n)
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9.\-]*", fixed):
            odd.append(n)
        symbols.append(fixed)
    return sorted(set(symbols)), skipped, odd


def uniprot_query(symbol: str, reviewed: bool, fetch=http_get):
    q = (f"(organism_id:{HUMAN}) AND (reviewed:{'true' if reviewed else 'false'}) "
         f"AND (gene_exact:{symbol})")
    url = UNIPROT_STREAM + "?format=fasta&query=" + urllib.parse.quote(q)
    for attempt in range(3):
        try:
            text = fetch(url)
            break
        except Exception:
            if attempt == 2:
                raise BuildError(f"UniProt request failed for {symbol}")
            time.sleep(2)
    out = []
    for rec in text.split(">")[1:]:
        head, _, seq = rec.partition("\n")
        out.append((head.strip(), seq))
    return out


def relabel(head: str, symbol: str) -> str:
    """Make the record carry the CTpedia symbol as its gene name (GN=)."""
    return re.sub(r"GN=\S+", f"GN={symbol}", head) if "GN=" in head else f"{head} GN={symbol}"


def build(out_dir, fetch_page=http_get, fetch_uniprot=http_get, delay=0.15, log=print):
    page = fetch_page(CTPEDIA_URL)
    names = parse_ctpedia_genes(page)
    if len(names) < MIN_GENES:
        raise BuildError(f"Only {len(names)} genes found on {CTPEDIA_URL}; the page layout may have changed.")
    symbols, skipped, odd = clean_symbols(names)
    log(f"CTpedia: {len(names)} entries -> {len(symbols)} symbols to look up")

    fasta, mapping, none, unreviewed = [], [], [], 0
    for n, sym in enumerate(symbols, 1):
        recs, status = uniprot_query(sym, True, fetch_uniprot), "reviewed"
        if not recs:
            recs, status = uniprot_query(sym, False, fetch_uniprot), "unreviewed"
        if not recs:
            none.append(sym)
        else:
            unreviewed += status == "unreviewed"
            for head, seq in recs:
                acc = head.split("|")[1] if head.count("|") >= 2 else head.split()[0]
                primary = (re.search(r"GN=(\S+)", head) or [None, ""])[1]
                fasta.append(f">{relabel(head, sym)}\n{seq.rstrip()}\n")
                mapping.append(f"{sym}\t{acc}\t{primary}\t{status}")
        if n % 50 == 0:
            log(f"  {n}/{len(symbols)} genes looked up")
        if delay:
            time.sleep(delay)

    os.makedirs(out_dir, exist_ok=True)
    paths = {k: os.path.join(out_dir, v) for k, v in {
        "fasta": "ct_antigens_uniprot.fasta", "mapping": "ct_antigens_mapping.tsv",
        "genes": "ctpedia_genes.txt", "sources": "SOURCES.txt"}.items()}
    with open(paths["fasta"], "w") as fh:
        fh.write("".join(fasta))
    with open(paths["mapping"], "w") as fh:
        fh.write("ctpedia_symbol\tuniprot_accession\tuniprot_primary_gene\tstatus\n" + "\n".join(mapping) + "\n")
    with open(paths["genes"], "w") as fh:
        fh.write("\n".join(names) + "\n")
    resolved = len(symbols) - len(none)
    with open(paths["sources"], "w") as fh:
        fh.write(
            f"Built on {date.today().isoformat()} by tools/build_ct_antigen_list.py\n\n"
            f"Gene list : CTpedia / CTdatabase, {CTPEDIA_URL}\n"
            "            Almeida LG et al. CTdatabase: a knowledge-base of high-throughput and curated data on\n"
            "            cancer-testis antigens. Nucleic Acids Res 2009;37:D816-D819.\n"
            f"Proteins  : UniProtKB, human (taxon {HUMAN}), via rest.uniprot.org\n\n"
            f"CTpedia entries              : {len(names)}\n"
            f"Symbols looked up            : {len(symbols)}\n"
            f"  with a UniProt entry       : {resolved} ({len(symbols) - len(none) - unreviewed} Swiss-Prot, "
            f"{unreviewed} unreviewed only)\n"
            f"  with no UniProt entry      : {len(none)}\n"
            f"FASTA records                : {len(fasta)}\n\n"
            f"Entries skipped as ambiguous : {'; '.join(skipped) or 'none'}\n"
            f"Entries fixed by hand        : {'; '.join(f'{k} -> {v}' for k, v in MANUAL_FIXES.items() if k in names) or 'none'}\n"
            f"Entries that still look odd  : {', '.join(odd) or 'none'}\n\n"
            f"No UniProt entry for: {', '.join(none) or 'none'}\n\n"
            "Records are labelled with the CTpedia symbol; ct_antigens_mapping.tsv shows the UniProt\n"
            "accession and primary gene name each one resolved to (synonym matches differ).\n")
    log(f"{resolved} of {len(symbols)} symbols resolved, {len(fasta)} FASTA records, "
        f"{len(none)} without a UniProt entry")
    log(f"Wrote {paths['fasta']}")
    return {"names": names, "symbols": symbols, "skipped": skipped, "odd": odd, "none": none,
            "records": len(fasta), "paths": paths}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=os.path.join("data", "ct_antigens"), help="output folder (default: data/ct_antigens)")
    ap.add_argument("--delay", type=float, default=0.15, help="seconds to wait between UniProt requests")
    args = ap.parse_args()
    try:
        build(args.out, delay=args.delay)
    except BuildError as e:
        sys.exit(str(e))
    except OSError as e:
        sys.exit(f"Network or file error: {e}")


if __name__ == "__main__":
    main()
