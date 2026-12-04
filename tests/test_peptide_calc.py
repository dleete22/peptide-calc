import csv, os, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import peptide_calc as pc

SCRIPT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "peptide_calc.py")


def write(content, name="in.txt", mode="w", **kw):
    d = tempfile.mkdtemp()
    p = os.path.join(d, name)
    with open(p, mode, **kw) as fh:
        fh.write(content)
    return p


# ---- calculations ----
def test_known_mass():
    assert abs(pc.properties("SIINFEKL")["mono_mass"] - 962.5437) < 0.001
    assert abs(pc.properties("GILGFVFTL")["mono_mass"] - 965.5586) < 0.001

def test_single_residue_mass_includes_water():
    assert abs(pc.properties("G")["mono_mass"] - (57.02146 + 18.010565)) < 1e-4

def test_gravy():
    assert pc.properties("AAAA")["gravy"] == 1.8
    assert pc.properties("IK")["gravy"] == round((4.5 - 3.9) / 2, 3)

def test_charge_direction():
    assert pc.net_charge("KKKKK", 7) > 4
    assert pc.net_charge("DDDDD", 7) < -4
    assert pc.net_charge("KKKKK", 14) < pc.net_charge("KKKKK", 7)   # decreases with pH

def test_pI_ordering():
    assert pc.isoelectric_point("KKKKK") > 10
    assert pc.isoelectric_point("DDDDD") < 4
    assert 4 < pc.isoelectric_point("SIINFEKL") < 8
    # charge at the pI is ~0
    assert abs(pc.net_charge("SIINFEKL", pc.isoelectric_point("SIINFEKL"))) < 0.05


# ---- parsing ----
def test_peaks_cleaning():
    assert pc.clean_peptide("K.AAC(+57.02)GIGILTV.K") == "AACGIGILTV"
    assert pc.clean_peptide("M(+15.99)LLSV") == "MLLSV"
    assert pc.clean_peptide("-.SIINFEKL.-") == "SIINFEKL"
    assert pc.clean_peptide("sIInfekl") == "SIINFEKL"
    # one-sided flank: peptide at a protein N- or C-terminus
    assert pc.clean_peptide("L.VSESSDVLPK") == "VSESSDVLPK"
    assert pc.clean_peptide("VSESSDVLPK.L") == "VSESSDVLPK"
    assert pc.clean_peptide("-.MSIINFEKL") == "MSIINFEKL"
    assert pc.clean_peptide("K.AAC(+57.02)GIGILTV") == "AACGIGILTV"
    assert pc.clean_peptide("PEPT[Phospho]IDE") == "PEPTIDE"

def test_maxquant_filters_and_dedup():
    p = write("Sequence\tReverse\tPotential contaminant\nAAAK\t\t\nAAAK\t\t\nGGGK\t+\t\nLLLK\t\t+\nVVVK\t\t\n")
    seqs, note = pc.read_sequences(p)
    assert seqs == ["AAAK", "VVVK"]

def test_maxquant_without_flag_columns():
    seqs, _ = pc.read_sequences(write("Sequence\tLength\nAAAK\t4\nGGGK\t4\n"))
    assert seqs == ["AAAK", "GGGK"]

def test_plain_list_with_comments_and_fasta_headers():
    seqs, note = pc.read_sequences(write(">hdr\n# c\nsiinfekl\n\nGILGFVFTL\n"))
    assert seqs == ["SIINFEKL", "GILGFVFTL"] and note == "plain list"

def test_crlf_and_bom():
    p = write("﻿Sequence,Length\r\nAAAK,4\r\nGGGK,4\r\n", newline="")
    seqs, _ = pc.read_sequences(p)
    assert seqs == ["AAAK", "GGGK"]

def test_empty_file():
    seqs, note = pc.read_sequences(write(""))
    assert seqs == []


# ---- CLI behavior ----
def run(inp, *extra):
    out = os.path.join(tempfile.mkdtemp(), "out.csv")
    r = subprocess.run([sys.executable, SCRIPT, inp, "-o", out, "--plot", out + ".png", *extra],
                       capture_output=True, text=True)
    return r, out

def test_cli_end_to_end():
    r, out = run(os.path.join(os.path.dirname(SCRIPT), "sample_peptides.txt"))
    assert r.returncode == 0
    rows = list(csv.DictReader(open(out)))
    assert len(rows) == 12 and set(rows[0]) == {"sequence", "length", "mono_mass", "charge_pH7", "gravy", "pI"}
    assert os.path.getsize(out + ".png") > 1000

def test_cli_skips_invalid_but_continues():
    r, out = run(write("SIINFEKL\nXXBZ\nPEP*TIDE\nGILGFVFTL\n"))
    assert r.returncode == 0 and "Skipped 2" in r.stdout
    assert len(list(csv.DictReader(open(out)))) == 2

def test_cli_all_invalid_exits_nonzero():
    r, _ = run(write("123\nXXX\n"))
    assert r.returncode != 0

def test_cli_empty_file_exits_cleanly():
    r, _ = run(write(""))
    assert r.returncode != 0 and "Traceback" not in r.stderr

def test_cli_missing_file():
    r, _ = run("/nonexistent/file.txt")
    assert r.returncode != 0 and "Traceback" not in r.stderr and "Cannot read" in r.stderr

def test_cli_header_only():
    r, _ = run(write("Sequence\tLength\n"))
    assert r.returncode != 0 and "Traceback" not in r.stderr

def test_cli_plot_handles_any_length():
    r, out = run(write("AAK\nGGGGGGGGGGGGGGGGGGGGK\nSIINFEKL\n"))
    assert r.returncode == 0 and os.path.getsize(out + ".png") > 1000

def test_cli_large_input():
    import random
    random.seed(1)
    seqs = ["".join(random.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(random.randint(8, 12))) for _ in range(20000)]
    r, out = run(write("\n".join(seqs)))
    assert r.returncode == 0 and len(list(csv.DictReader(open(out)))) <= 20000


if __name__ == "__main__":
    fails = 0
    for name, fn in sorted(globals().items()):
        if name.startswith("test_"):
            try:
                fn(); print("PASS", name)
            except Exception as e:
                fails += 1; print("FAIL", name, "->", type(e).__name__, e)
    sys.exit(1 if fails else 0)
