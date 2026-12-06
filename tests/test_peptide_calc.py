import csv, os, subprocess, sys, tempfile
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import peptide_calc as pc

class Skip(Exception):
    pass


def need_matplotlib():
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        raise Skip("matplotlib not installed")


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
    need_matplotlib()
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
    need_matplotlib()
    r, out = run(write("AAK\nGGGGGGGGGGGGGGGGGGGGK\nSIINFEKL\n"))
    assert r.returncode == 0 and os.path.getsize(out + ".png") > 1000

def test_cli_large_input():
    import random
    random.seed(1)
    seqs = ["".join(random.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(random.randint(8, 12))) for _ in range(20000)]
    r, out = run(write("\n".join(seqs)))
    assert r.returncode == 0 and len(list(csv.DictReader(open(out)))) <= 20000


# ---- real-data slices (public PRIDE excerpts, committed in tests/data) ----
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")

def test_real_maxquant_slice():
    seqs, note = pc.read_sequences(os.path.join(DATA, "maxquant_real_slice.txt"))
    assert "5 reverse" not in note and len(seqs) == len(set(seqs))
    assert 38 <= len(seqs) <= 40                       # 40 normal rows, minus any duplicates
    reported = {}
    for r in csv.DictReader(open(os.path.join(DATA, "maxquant_real_slice.txt")), delimiter="\t"):
        reported[r["Sequence"]] = float(r["Mass"])
    for s in seqs:
        assert abs(pc.properties(s)["mono_mass"] - reported[s]) < 0.001, s
    assert all(r["Reverse"] != "+" or r["Sequence"] not in seqs
               for r in csv.DictReader(open(os.path.join(DATA, "maxquant_real_slice.txt")), delimiter="\t"))

def test_real_peaks_slice():
    path = os.path.join(DATA, "peaks_real_slice.csv")
    seqs, _ = pc.read_sequences(path)
    assert seqs and all(all(a in pc.RESIDUE_MASS for a in s) for s in seqs)
    checked = 0
    for r in csv.DictReader(open(path)):
        s = pc.clean_peptide(r["Peptide"])
        assert len(s) == int(r["Length"]), (r["Peptide"], s)          # catches stray flank residues
        if not r["PTM"]:
            assert abs(pc.properties(s)["mono_mass"] - float(r["Mass"])) < 0.001, r["Peptide"]
            checked += 1
    assert checked >= 30


# ---- summary ----
def test_summary_contents():
    rows = [pc.properties(s) for s in ("SIINFEKL", "GILGFVFTL", "NLVPMVATV", "AAAAAAAAAAAAAAA")]
    out = pc.summarize(rows)
    assert "Peptides:        4" in out and "75%" in out and "median 9" in out


# ---- independent cross-check against Biopython (skipped if it is not installed) ----
def test_matches_biopython():
    try:
        from Bio.SeqUtils.ProtParam import ProteinAnalysis
        from Bio.SeqUtils.IsoelectricPoint import IsoelectricPoint
    except ImportError:
        raise Skip("biopython not installed")
    seqs = pc.read_sequences(os.path.join(DATA, "maxquant_real_slice.txt"))[0] + \
           pc.read_sequences(os.path.join(DATA, "peaks_real_slice.csv"))[0]
    for s in seqs:
        mine = pc.properties(s)
        a = ProteinAnalysis(s, monoisotopic=True)
        assert abs(a.molecular_weight() - mine["mono_mass"]) < 0.001, s
        assert abs(a.gravy() - mine["gravy"]) < 0.001, s
        # pI and charge agree when Biopython is given the same pKa table and pH range
        ip = IsoelectricPoint(s)
        ip.pos_pKs, ip.neg_pKs = dict(pc.PK_POS), dict(pc.PK_NEG)
        assert abs(ip.charge_at_pH(7.0) - mine["charge_pH7"]) < 0.006, s
        assert abs(ip.pi(pH=7.775, min_=0.0, max_=14.0) - mine["pI"]) < 0.02, s


# ---- PEAKS compile: charge states, PSM counts, mass, multiple files ----
def run_cli(*inputs):
    out = os.path.join(tempfile.mkdtemp(), "out.csv")
    r = subprocess.run([sys.executable, SCRIPT, *inputs, "-o", out, "--plot", out + ".png"],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return list(csv.DictReader(open(out)))

def test_peaks_compile_fields():
    rows = run_cli(os.path.join(DATA, "peaks_real_slice.csv"))
    src = list(csv.DictReader(open(os.path.join(DATA, "peaks_real_slice.csv"))))
    assert len(rows) < len(src)                                   # repeated rows were merged
    assert sum(int(r["psm_count"]) for r in rows) == len(src)     # nothing lost
    assert len({r["sequence"] for r in rows}) == len(rows)
    for r in rows:
        zs = {x["z"] for x in src if pc.clean_peptide(x["Peptide"]) == r["sequence"]}
        assert set(r["charge_states"].split(";")) == zs
        assert int(r["length"]) == len(r["sequence"])
    assert "source_files" not in rows[0]                          # single input: no file column

def test_peaks_mass_diff_flags_modifications():
    rows = run_cli(os.path.join(DATA, "peaks_real_slice.csv"))
    plain = [r for r in rows if not r["modifications"]]
    mod = [r for r in rows if "Oxidation" in r["modifications"]]
    assert plain and mod
    assert all(abs(float(r["mass_diff"])) < 0.001 for r in plain)
    assert all(abs(float(r["mass_diff"]) - 15.9949) < 0.01 for r in mod if r["modifications"] == "Oxidation (M)")

def test_multiple_files_are_compiled():
    d = tempfile.mkdtemp()
    for name in ("A.csv", "B.csv"):
        with open(os.path.join(d, name), "w") as fh:
            fh.write(open(os.path.join(DATA, "peaks_real_slice.csv")).read())
    single = run_cli(os.path.join(DATA, "peaks_real_slice.csv"))
    both = run_cli(os.path.join(d, "A.csv"), os.path.join(d, "B.csv"))
    assert len(both) == len(single)                               # same peptides, deduplicated across files
    assert all(r["source_files"] == "A.csv;B.csv" for r in both)
    assert sum(int(r["psm_count"]) for r in both) == 2 * sum(int(r["psm_count"]) for r in single)

def test_maxquant_output_unchanged_shape():
    rows = run_cli(os.path.join(DATA, "maxquant_real_slice.txt"))
    assert set(rows[0]) == {"sequence", "length", "mono_mass", "charge_pH7", "gravy", "pI"}


# ---- --filter ----
def test_parse_filter():
    assert pc.parse_filter("length=8:11") == ("length", 8.0, 11.0)
    assert pc.parse_filter("mass=:1500") == ("mono_mass", None, 1500.0)
    assert pc.parse_filter("charge=0:") == ("charge_pH7", 0.0, None)
    assert pc.parse_filter("gravy=-1.5:2") == ("gravy", -1.5, 2.0)      # negatives work
    assert pc.parse_filter("length=9") == ("length", 9.0, 9.0)
    assert pc.parse_filter("PI=4:7")[0] == "pI"
    for bad in ("length", "lenght=8:11", "length=11:8", "length=abc", "length=:", "=8:11"):
        try:
            pc.parse_filter(bad)
        except ValueError:
            continue
        raise AssertionError("accepted bad filter: " + bad)

def test_filter_bounds_are_inclusive():
    rows = [{"length": n} for n in range(6, 14)]
    kept = [r["length"] for r in pc.apply_filters(rows, [pc.parse_filter("length=8:11")])]
    assert kept == [8, 9, 10, 11]

def test_filters_combine_and_missing_values_fail():
    rows = [{"length": 9, "gravy": 1.0}, {"length": 9, "gravy": -1.0}, {"length": 12, "gravy": 1.0},
            {"length": 9, "gravy": ""}]
    f = [pc.parse_filter("length=8:11"), pc.parse_filter("gravy=0:")]
    assert pc.apply_filters(rows, f) == [rows[0]]

def test_cli_length_filter_real_peaks():
    path = os.path.join(DATA, "peaks_real_slice.csv")
    everything = run_cli(path)
    kept = run_cli(path, "--filter", "length=8:11")
    assert 0 < len(kept) < len(everything)
    assert all(8 <= int(r["length"]) <= 11 for r in kept)
    assert {r["sequence"] for r in kept} == {r["sequence"] for r in everything if 8 <= int(r["length"]) <= 11}

def test_cli_filters_stack_and_use_peaks_columns():
    path = os.path.join(DATA, "peaks_real_slice.csv")
    kept = run_cli(path, "--filter", "length=8:11", "--filter", "score=30:", "--filter", "gravy=:1")
    assert all(8 <= int(r["length"]) <= 11 and float(r["best_score"]) >= 30 and float(r["gravy"]) <= 1 for r in kept)

def test_cli_filter_errors():
    path = os.path.join(DATA, "peaks_real_slice.csv")
    def fail(*extra):
        r = subprocess.run([sys.executable, SCRIPT, path, *extra, "-o", os.path.join(tempfile.mkdtemp(), "o.csv"),
                            "--plot", os.path.join(tempfile.mkdtemp(), "p.png")], capture_output=True, text=True)
        assert r.returncode != 0 and "Traceback" not in r.stderr, extra
        return r.stderr
    assert "minimum" in fail("--filter", "length=11:8")
    assert "bad filter" in fail("--filter", "lenght=8:11")
    assert "No peptides passed" in fail("--filter", "length=100:200")
    mq = os.path.join(DATA, "maxquant_real_slice.txt")
    r = subprocess.run([sys.executable, SCRIPT, mq, "--filter", "score=40:", "-o", os.path.join(tempfile.mkdtemp(), "o.csv")],
                       capture_output=True, text=True)
    assert r.returncode != 0 and "no such column" in (r.stdout + r.stderr)


# ---- desktop app (skipped when there is no display / tkinter) ----
def make_app(files):
    try:
        import tkinter
        sys.path.insert(0, os.path.dirname(SCRIPT))
        import peptide_gui
        app = peptide_gui.App(files=files)
    except (ImportError, tkinter.TclError) as e:
        raise Skip(f"no GUI available: {e}")
    app.withdraw()
    return app, peptide_gui

def test_gui_remove_updates_status_and_settings_toggle():
    app, _ = make_app([os.path.join(DATA, "peaks_real_slice.csv")])
    try:
        app.listbox.selection_set(0)
        app.remove_selected()
        assert app.files == [] and "Add one or more" in app.status.get(), app.status.get()
        app.update_idletasks()
        app.deiconify(); app.update()
        assert app.settings.winfo_ismapped()
        app.toggle_settings()
        app.update()
        assert not app.settings.winfo_ismapped() and "Show" in app.toggle_btn.cget("text")
        app.toggle_settings()
        app.update()
        assert app.settings.winfo_ismapped() and "Hide" in app.toggle_btn.cget("text")
    finally:
        app.destroy()

def test_gui_failed_run_clears_previous_results():
    app, ui = make_app([os.path.join(DATA, "peaks_real_slice.csv")])
    shown = []
    ui.messagebox.showerror = lambda *a, **k: shown.append(a)
    try:
        app.run()
        assert app.tree.get_children()
        app.filter_vars["length"][0].set("500")        # nothing can pass
        app.run()
        assert shown and app.result is None and not app.tree.get_children()
    finally:
        app.destroy()

def test_gui_table_column_fits_long_sequences():
    app, _ = make_app([os.path.join(DATA, "peaks_real_slice.csv")])
    try:
        app.run()
        longest = max(len(r["sequence"]) for r in app.result["rows"])
        assert int(app.tree.column("sequence", "width")) >= min(300, longest * 8)
    finally:
        app.destroy()

def test_gui_calculate_filter_and_table():
    path = os.path.join(DATA, "peaks_real_slice.csv")
    app, gui = make_app([path])
    try:
        app.preset_class_i()
        app.run()
        expected = [r for r in run_cli(path) if 8 <= int(r["length"]) <= 11]
        shown = app.tree.get_children()
        assert len(shown) == len(expected) > 0
        col = app.columns.index("length")
        assert all(8 <= int(app.tree.item(i)["values"][col]) <= 11 for i in shown)
        assert "Peptides:" in app.summary.get("1.0", "end")
        try:
            import matplotlib  # noqa: F401
            assert app.figure is not None                     # plots only exist when matplotlib is installed
        except ImportError:
            assert app.figure is None
        assert "peptides shown" in app.status.get()
        app.sort_by("mono_mass", False)                       # sorting works and is numeric
        masses = [float(app.tree.set(i, "mono_mass")) for i in app.tree.get_children()]
        assert masses == sorted(masses)
    finally:
        app.destroy()

def test_gui_reports_errors_instead_of_crashing():
    app, gui = make_app([os.path.join(DATA, "maxquant_real_slice.txt")])
    errors = []
    gui.messagebox.showerror = lambda title, msg: errors.append(msg)
    try:
        app.filter_vars["score"][0].set("40")                 # PEAKS-only column on MaxQuant data
        app.run()
        assert errors and "no such column" in errors[0]
        app.reset_filters()
        app.filter_vars["length"][0].set("abc")
        app.run()
        assert len(errors) == 2 and "Length" in errors[1]
        app.reset_filters()
        app.run()                                             # recovers and works afterwards
        assert len(errors) == 2 and app.tree.get_children()
    finally:
        app.destroy()


# ---- known-antigen matching (e.g. cancer-testis antigens) ----
FASTA = (">sp|P43357|MAGA3_HUMAN Melanoma-associated antigen 3 OS=Homo sapiens OX=9606 GN=MAGEA3 PE=1 SV=1\n"
         "MPLEQRSQHCKPEEGLEARGEALGLVGAQAPATEEQEAASSSSTLVEVTLGEVPAAESPDPPQSPQGASSLPTTMNYPLWSQSYEDSSNQEEEGPSTFPDLESEFQAALSRKVAELVHFLLLKYRAREPVTKAEMLGSVVGNWQYFFPVIFSKASSSLQLVFGIELMEVDPIGHLYIFATCLGLSYDGLLGDNQIMPKAGLLIIVLAIIAREGDCAPEEKIWEELSVLEVFEGREDSILGDPKKLLTQHFVQENYLEYRQVPGSDPACYEFLWGPRALVETSYVKVLHHMVKISGGPHISYPPLHEWVLREGEE\n"
         ">sp|P78358|CTG1B_HUMAN Cancer/testis antigen 1B OS=Homo sapiens OX=9606 GN=CTAG1B PE=1 SV=1\n"
         "MQAEGRGTGGSTGDADGPGGPGIPDGPGGNAGGPGEAGATGGRGPRGAGAARASGPGGGAPR\n"
         "GPHGGAASGLNGCCRCGARGPESRLLEFYLAMPFATPMEAELARRSLAQDAPPLPVPGVLLKEFTVSGNILTIRLTAADHRQLQLSISSCLQQLSLLMWITQCFLPVFLAQPPSGQRR\n")

def write_tmp(content, name):
    d = tempfile.mkdtemp()
    p = os.path.join(d, name)
    open(p, "w").write(content)
    return p

def test_load_antigens_list_formats():
    ag = pc.load_antigens(write_tmp("# comment\nGene,Accession,Name\nMAGEA3,P43357,MAGE family\nssx2\n\nPRAME\tP78395\n", "a.csv"))
    assert ag.count == 3                                          # header and comment skipped
    assert ag.ids["P43357"] == "MAGEA3" and ag.ids["MAGEA3"] == "MAGEA3"
    assert ag.ids["SSX2"] == "ssx2" and ag.ids["P78395"] == "PRAME"   # case-insensitive lookup, label kept

def test_load_antigens_fasta():
    ag = pc.load_antigens(write_tmp(FASTA, "a.fasta"))
    assert ag.count == 2 and len(ag.seqs) == 2
    assert ag.ids["P43357"] == "MAGEA3" and ag.ids["MAGA3_HUMAN"] == "MAGEA3" and ag.ids["CTAG1B"] == "CTAG1B"
    assert "NYKHCFPEI".replace("I", "L") not in ag.seqs[0][1]     # sequence stored with I -> L

def test_load_antigens_errors():
    for content in ("", "# only a comment\n\n"):
        try:
            pc.load_antigens(write_tmp(content, "e.txt"))
        except pc.PeptideError:
            continue
        raise AssertionError("empty list accepted")
    try:
        pc.load_antigens("/nonexistent/list.txt")
    except pc.PeptideError as e:
        assert "Cannot read antigen list" in str(e)
    else:
        raise AssertionError("missing file accepted")

def test_antigen_accession_matching():
    ag = pc.load_antigens(write_tmp("MAGEA3,P43357\n", "a.txt"))
    rows = [{"sequence": "AAK", "proteins": "P43357"}, {"sequence": "GGK", "proteins": "P43357-2"},
            {"sequence": "SSK", "proteins": "Q00000;P43357"}, {"sequence": "TTK", "proteins": "Q00000"},
            {"sequence": "VVK", "proteins": ""}]
    pc.annotate_antigens(rows, ag)
    assert [r["ct_antigen_match"] for r in rows] == ["yes", "yes", "yes", "no", "no"]
    assert rows[1]["ct_antigens"] == "MAGEA3" and rows[0]["ct_match_by"] == "accession" and rows[3]["ct_match_by"] == ""

def test_antigen_sequence_matching_treats_I_and_L_alike():
    ag = pc.load_antigens(write_tmp(FASTA, "a.fasta"))
    # SLLMWITQCF occurs in CTAG1B ('SLLMWITQCF'); the I/L swapped version must match too
    rows = [{"sequence": "SLLMWITQCF"}, {"sequence": "SLIMWLTQCF"}, {"sequence": "WWWWWWWW"}]
    pc.annotate_antigens(rows, ag)
    assert [r["ct_antigen_match"] for r in rows] == ["yes", "yes", "no"]
    assert rows[0]["ct_antigens"] == "CTAG1B" and rows[0]["ct_match_by"] == "sequence"

def test_antigen_needs_protein_info_or_fasta():
    ag = pc.load_antigens(write_tmp("MAGEA3\n", "a.txt"))
    try:
        pc.annotate_antigens([{"sequence": "AAK"}], ag)
    except pc.PeptideError as e:
        assert "no protein column" in str(e)
    else:
        raise AssertionError("matched without protein information")

def test_cli_antigens_real_peaks_slice():
    path = os.path.join(DATA, "peaks_real_slice.csv")
    src = list(csv.DictReader(open(path)))
    import collections
    in_window = collections.Counter(r["Protein Accession"] for r in src if 8 <= len(pc.clean_peptide(r["Peptide"])) <= 11)
    acc = in_window.most_common(1)[0][0]                          # a protein with peptides inside the 8-11 window
    expected = {pc.clean_peptide(r["Peptide"]) for r in src if r["Protein Accession"] == acc}
    lst = write_tmp(f"# test list\nGene,Accession\nFAKEGENE,{acc}\nMAGEA3,P43357\n", "ct.txt")
    rows = run_cli(path, "--antigens", lst)
    got = {r["sequence"] for r in rows if r["ct_antigen_match"] == "yes"}
    assert got == expected and got                                # exactly the peptides of that protein
    assert all(r["ct_antigens"] == "FAKEGENE" for r in rows if r["ct_antigen_match"] == "yes")
    only = run_cli(path, "--antigens", lst, "--antigens-only")
    assert {r["sequence"] for r in only} == expected
    both = run_cli(path, "--antigens", lst, "--antigens-only", "--filter", "length=8:11")
    assert {r["sequence"] for r in both} == {s for s in expected if 8 <= len(s) <= 11}

def test_cli_antigen_errors_and_non_peaks_input():
    mq = os.path.join(DATA, "maxquant_real_slice.txt")
    lst = write_tmp("MAGEA3,P43357\n", "ct.txt")
    def run_raw(*args):
        return subprocess.run([sys.executable, SCRIPT, *args, "-o", os.path.join(tempfile.mkdtemp(), "o.csv"),
                               "--plot", os.path.join(tempfile.mkdtemp(), "p.png")], capture_output=True, text=True)
    r = run_raw(mq, "--antigens", lst)
    assert r.returncode != 0 and "no protein column" in r.stderr and "Traceback" not in r.stderr
    r = run_raw(mq, "--antigens-only")
    assert r.returncode == 2 and "need --antigens" in r.stderr
    r = run_raw(mq, "--antigens", write_tmp("", "empty.txt"))
    assert r.returncode != 0 and "empty" in r.stderr
    # a FASTA works on any input, matching by sequence
    seq = pc.read_sequences(mq)[0][0]
    fasta = write_tmp(f">sp|P99999|TEST_HUMAN Test OS=x GN=TESTGENE PE=1 SV=1\nAAAA{seq}AAAA\n", "t.fasta")
    rows = run_cli(mq, "--antigens", fasta)
    hit = [r for r in rows if r["ct_antigen_match"] == "yes"]
    assert [r["sequence"] for r in hit] == [seq] and hit[0]["ct_antigens"] == "TESTGENE"

def test_antigen_specificity_flags_shared_peptides():
    """A peptide inside a POTE-like antigen that PEAKS assigned to actin is a match, but not specific."""
    fasta = write_tmp(">sp|Q6S8J3|POTEE_HUMAN POTE family OS=x GN=POTEE PE=1 SV=1\nMMMMSYELPDGQVITIGNERMMMM\nKKKKCTAGSPECIFICKKKK\n", "p.fasta")
    ag = pc.load_antigens(fasta)
    rows = [
        {"sequence": "SYELPDGQVITIGNER", "proteins": "P60709;P63261"},     # actin peptide that occurs in POTEE
        {"sequence": "CTAGSPECIFICK", "proteins": "Q6S8J3"},               # assigned only to the antigen
        {"sequence": "CTAGSPECIFICK", "proteins": "Q6S8J3;P60709"},       # antigen plus another protein
        {"sequence": "SYELPDGQVITIGNER", "proteins": ""},                 # no protein information
        {"sequence": "WWWWWWWW", "proteins": "P60709"},                   # no match at all
    ]
    pc.annotate_antigens(rows, ag)
    assert [r["ct_antigen_match"] for r in rows] == ["yes", "yes", "yes", "yes", "no"]
    assert [r["ct_specific"] for r in rows] == ["no", "yes", "no", "unknown", ""]
    assert rows[0]["ct_match_by"] == "sequence" and rows[1]["ct_match_by"] == "accession+sequence"

def test_cli_antigens_specific_on_real_peaks_slice():
    path = os.path.join(DATA, "peaks_real_slice.csv")
    src = list(csv.DictReader(open(path)))
    first, second = src[0]["Protein Accession"], None
    # a list that contains the first peptide's protein only: peptides that PEAKS also put under other proteins are not specific
    by_pep = {}
    for r in src:
        by_pep.setdefault(pc.clean_peptide(r["Peptide"]), set()).add(r["Protein Accession"])
    lst = write_tmp(f"G1,{first}\n", "ct.txt")
    expected = {p for p, accs in by_pep.items() if first in accs}
    expected_specific = {p for p, accs in by_pep.items() if accs == {first}}
    rows = run_cli(path, "--antigens", lst)
    assert {r["sequence"] for r in rows if r["ct_antigen_match"] == "yes"} == expected
    assert {r["sequence"] for r in rows if r["ct_specific"] == "yes"} == expected_specific
    if expected_specific:
        spec = run_cli(path, "--antigens", lst, "--antigens-specific")
        assert {r["sequence"] for r in spec} == expected_specific


def test_gui_antigen_matching():
    path = os.path.join(DATA, "peaks_real_slice.csv")
    src = list(csv.DictReader(open(path)))
    acc = src[0]["Protein Accession"]
    app, gui = make_app([path])
    try:
        app.antigen_path.set(write_tmp(f"GENE1,{acc}\n", "ct.txt"))
        app.antigens_only.set(True)
        app.run()
        col = app.columns.index("ct_antigen_match")
        shown = app.tree.get_children()
        assert shown and all(app.tree.item(i)["values"][col] == "yes" for i in shown)
        assert "Matches:" in app.summary.get("1.0", "end")
    finally:
        app.destroy()


# ---- behavior regressions (found by the behavior sweep) ----
def run_raw_cli(*args):
    return subprocess.run([sys.executable, SCRIPT, *args], capture_output=True, text=True)

def test_binary_files_give_clean_errors():
    junk = os.path.join(tempfile.mkdtemp(), "junk.bin")
    open(junk, "wb").write(bytes(range(256)) * 20)
    peaks = os.path.join(DATA, "peaks_real_slice.csv")
    out = ["-o", os.path.join(tempfile.mkdtemp(), "o.csv"), "--plot", os.path.join(tempfile.mkdtemp(), "p.png")]
    r = run_raw_cli(junk, *out)
    assert r.returncode != 0 and "Traceback" not in r.stderr and "not a text file" in r.stderr
    r = run_raw_cli(peaks, "--antigens", junk, *out)
    assert r.returncode != 0 and "Traceback" not in r.stderr and "not a text file" in r.stderr

def test_unwritable_outputs_give_clean_errors():
    peaks = os.path.join(DATA, "peaks_real_slice.csv")
    r = run_raw_cli(peaks, "-o", "/nonexistent_dir/o.csv", "--plot", os.path.join(tempfile.mkdtemp(), "p.png"))
    assert r.returncode != 0 and "Traceback" not in r.stderr and "Cannot write" in r.stderr
    need_matplotlib()
    good_csv = os.path.join(tempfile.mkdtemp(), "o.csv")
    r = run_raw_cli(peaks, "-o", good_csv, "--plot", "/nonexistent_dir/p.png")
    assert r.returncode != 0 and "Traceback" not in r.stderr and "Results were saved" in r.stderr
    assert os.path.getsize(good_csv) > 100                        # the CSV was still written

def test_specificity_wording_when_proteins_unknown():
    ag = pc.load_antigens(write_tmp(FASTA, "a.fasta"))
    rows = [{"sequence": "SLLMWITQCF"}]                          # a plain list: no protein assignments
    pc.annotate_antigens(rows, ag)
    assert rows[0]["ct_specific"] == "unknown"
    lst = write_tmp("SLLMWITQCF\nWWWWWWWW\n", "pep.txt")
    out = ["-o", os.path.join(tempfile.mkdtemp(), "o.csv"), "--plot", os.path.join(tempfile.mkdtemp(), "p.png")]
    fasta = write_tmp(FASTA, "b.fasta")
    r = run_raw_cli(lst, "--antigens", fasta, *out)
    assert r.returncode == 0 and "0 specific" in r.stdout and "cannot be judged" in r.stdout
    r = run_raw_cli(lst, "--antigens", fasta, "--antigens-specific", *out)       # cannot be judged -> says so
    assert r.returncode != 0 and "Specificity cannot be judged" in r.stderr and "--antigens-only" in r.stderr

def test_published_ct_epitopes_are_found():
    """Positive control: well-known CT epitopes against a small FASTA containing their source proteins."""
    ag = pc.load_antigens(write_tmp(FASTA, "a.fasta"))
    rows = [{"sequence": s} for s in ("SLLMWITQC", "GILGFVFTL")]  # NY-ESO-1 epitope; influenza M1 epitope
    pc.annotate_antigens(rows, ag)
    assert rows[0]["ct_antigen_match"] == "yes" and rows[0]["ct_antigens"] == "CTAG1B"
    assert rows[1]["ct_antigen_match"] == "no"

def test_gui_save_errors_and_filter_wording():
    app, gui = make_app([os.path.join(DATA, "peaks_real_slice.csv")])
    errors = []
    gui.messagebox.showerror = lambda title, msg: errors.append(msg)
    try:
        app.run()
        gui.filedialog.asksaveasfilename = lambda **k: "/nonexistent_dir/x.csv"
        app.save_csv()
        assert errors and "Could not write" in errors[-1]
        app.filter_vars["length"][0].set("abc")
        app.run()
        assert "'abc' is not a number" in errors[-1] and "length=" not in errors[-1]
    finally:
        app.destroy()


# ---- tools/build_ct_antigen_list.py (offline: fake CTpedia page and fake UniProt) ----
def load_builder():
    sys.path.insert(0, os.path.join(os.path.dirname(SCRIPT), "tools"))
    import build_ct_antigen_list as b
    return b

FAKE_PAGE_LINKS = [
    ('1', 'ACRBP<span>Alias:OY-TES-1, SP32</span>'), ('2', 'MAGEA3'), ('3', 'CTAG1B<i>Alias:CTAG1B, LAGE-2</i>'),
    ('4', 'cyclin A1'), ('5', 'EDAG, NDR'), ('6', 'NOENTRY1'), ('7', 'HIWI, MIWI, PIWI'),
] + [(str(100 + i), f"GENE{i}") for i in range(160)]

def fake_page():
    return "<html><body>" + "".join(f'<a href="summary_{n}.html">{label}</a> ' for n, label in FAKE_PAGE_LINKS) + "</body></html>"

UNI = {  # symbol -> (reviewed?, FASTA text) for the fake UniProt
    "MAGEA3": (True, ">sp|P43357|MAGA3_HUMAN Melanoma-associated antigen 3 OS=Homo sapiens OX=9606 GN=MAGEA3 PE=1 SV=1\nEVDPIGHLYAAAK\n"),
    "CTAG1B": (True, ">sp|P78358|CTG1B_HUMAN Cancer/testis antigen 1 OS=Homo sapiens OX=9606 GN=CTAG1A PE=1 SV=1\nSLLMWITQCFLPV\n"),
    "ACRBP": (False, ">tr|Q8NEB7|Q8NEB7_HUMAN Acrosin-binding protein OS=Homo sapiens OX=9606 GN=ACRBP PE=2 SV=1\nMMMACRBPSEQ\n"),
    "CCNA1": (True, ">sp|P78396|CCNA1_HUMAN Cyclin-A1 OS=Homo sapiens OX=9606 GN=CCNA1 PE=1 SV=2\nMETGEQDTFCCC\n"),
}

def fake_uniprot(url):
    import urllib.parse as up
    q = up.unquote(url.split("query=")[1])
    sym = q.split("gene_exact:")[1].rstrip(")")
    reviewed = "reviewed:true" in q
    hit = UNI.get(sym)
    return hit[1] if hit and hit[0] == reviewed else ""

def test_ctpedia_parsing_and_cleaning():
    b = load_builder()
    names = b.parse_ctpedia_genes(fake_page())
    assert names[:3] == ["ACRBP", "MAGEA3", "CTAG1B"]                 # aliases stripped, nested tags handled
    assert "cyclin A1" in names and len(names) == len(FAKE_PAGE_LINKS)
    symbols, skipped, odd = b.clean_symbols(names)
    assert "CCNA1" in symbols and "PIWIL1" in symbols and "cyclin A1" not in symbols   # hand fixes applied
    assert skipped == ["EDAG, NDR"] and odd == []
    assert symbols == sorted(set(symbols))

def test_relabel_uses_ctpedia_symbol():
    b = load_builder()
    head = "sp|P78358|CTG1B_HUMAN Cancer/testis antigen 1 OS=Homo sapiens OX=9606 GN=CTAG1A PE=1 SV=1"
    assert "GN=CTAG1B" in b.relabel(head, "CTAG1B") and "GN=CTAG1A" not in b.relabel(head, "CTAG1B")
    assert b.relabel("sp|X|Y desc", "FOO").endswith("GN=FOO")

def test_builder_end_to_end_with_fakes():
    b = load_builder()
    out = os.path.join(tempfile.mkdtemp(), "ct")
    res = b.build(out, fetch_page=lambda u: fake_page(), fetch_uniprot=fake_uniprot, delay=0, log=lambda *a: None)
    assert "NOENTRY1" in res["none"] and "MAGEA3" not in res["none"]
    mapping = open(res["paths"]["mapping"]).read().splitlines()
    assert mapping[0].startswith("ctpedia_symbol\t")
    assert "CTAG1B\tP78358\tCTAG1A\treviewed" in mapping            # synonym match recorded for auditing
    assert "ACRBP\tQ8NEB7\tACRBP\tunreviewed" in mapping            # fallback to unreviewed
    assert any(l.startswith("CCNA1\tP78396") for l in mapping)       # hand-fixed symbol resolved
    sources = open(res["paths"]["sources"]).read()
    assert "NOENTRY1" in sources and "cyclin A1 -> CCNA1" in sources and "EDAG, NDR" in sources
    # the result is directly usable by peptide_calc: a CTAG1B epitope matches and carries the CTpedia name
    ag = pc.load_antigens(res["paths"]["fasta"])
    rows = [{"sequence": "SLLMWITQC"}, {"sequence": "EVDPIGHLY"}, {"sequence": "WWWWWWWW"}]
    pc.annotate_antigens(rows, ag)
    assert [r["ct_antigens"] for r in rows] == ["CTAG1B", "MAGEA3", ""]
    # the fasta file is well formed: every header is followed by exactly one sequence line
    lines = open(res["paths"]["fasta"]).read().splitlines()
    assert all(l.startswith(">") == (i % 2 == 0) for i, l in enumerate(lines))

def test_builder_errors_are_clear():
    b = load_builder()
    out = os.path.join(tempfile.mkdtemp(), "ct")
    try:
        b.build(out, fetch_page=lambda u: "<html><a href='summary_1.html'>ONLY</a></html>",
                fetch_uniprot=fake_uniprot, delay=0, log=lambda *a: None)
    except b.BuildError as e:
        assert "page layout may have changed" in str(e)
    else:
        raise AssertionError("tiny page accepted")
    import time as _t
    real_sleep, _t.sleep = _t.sleep, lambda s: None
    try:
        def boom(url):
            raise OSError("network down")
        try:
            b.build(out, fetch_page=lambda u: fake_page(), fetch_uniprot=boom, delay=0, log=lambda *a: None)
        except b.BuildError as e:
            assert "UniProt request failed" in str(e)
        else:
            raise AssertionError("network failure not reported")
    finally:
        _t.sleep = real_sleep


# ---- app: Graph tab ----
def graph_app():
    app, gui = make_app([os.path.join(DATA, "peaks_real_slice.csv")])
    errors = []
    gui.messagebox.showerror = lambda title, msg: errors.append(msg)
    return app, gui, errors

def test_gui_graph_tab_offers_this_results_columns_and_draws():
    need_matplotlib()
    app, gui, errors = graph_app()
    try:
        assert app.graph_figure is None                           # nothing drawn before Calculate
        app.run()
        values = list(app.value_combo.cget("values"))
        assert "length" in values and "best_score" in values and "pI" in values
        groups = list(app.group_combo.cget("values"))
        assert groups[0] == "(none)" and "charge_states" in groups
        assert app.graph_figure is not None
        ax = app.graph_figure.axes[0]
        assert ax.get_xlabel() == "Length (residues)" and ax.get_ylabel() == "Number of peptides"
    finally:
        app.destroy()

def test_gui_graph_controls_change_the_graph():
    need_matplotlib()
    app, gui, errors = graph_app()
    try:
        app.run()
        V = app.graph_vars
        V["kind"].set("box"); V["value"].set("best_score"); V["group"].set("charge_states")
        V["title"].set("My title"); V["ylabel"].set("Score!"); V["show_mean"].set(True)
        V["whiskers"].set(gui.gr.WHISKERS["minmax"][0]); V["palette"].set("Colorblind-safe")
        app.draw_graph()
        ax = app.graph_figure.axes[0]
        assert ax.get_title() == "My title" and ax.get_ylabel() == "Score!"
        assert len(ax.patches) >= 2 and ax.get_xticklabels()[0].get_text().startswith("2")
        s = app.graph_settings()
        assert s.kind == "box" and s.whiskers == "minmax" and s.group == "charge_states" and s.show_mean
        V["kind"].set("histogram"); V["value"].set("length"); V["group"].set("(none)"); V["y_mode"].set("Percent")
        V["title"].set(""); V["ylabel"].set(""); app.draw_graph()
        assert app.graph_figure.axes[0].get_ylabel() == "Percent of peptides (%)"
        V["xmin"].set("5"); V["xmax"].set("20"); V["log_y"].set(True); app.draw_graph()
        ax = app.graph_figure.axes[0]
        assert ax.get_xlim() == (5, 20) and ax.get_yscale() == "log"
    finally:
        app.destroy()

def test_gui_graph_bad_entries_keep_the_old_graph_and_explain():
    need_matplotlib()
    app, gui, errors = graph_app()
    try:
        app.run()
        before = app.graph_figure
        for key, text, word in [("bins", "abc", "Bins"), ("bins", "0", "bins"), ("alpha", "2", "Opacity"),
                                ("xmin", "x", "X min"), ("font_size", "", "Font size")]:
            for k, v in app.GRAPH_DEFAULTS.items():
                app.graph_vars[k].set(v)
            app.graph_vars[key].set(text)
            app.draw_graph()
            assert app.graph_figure is before, (key, text)        # old graph stays on screen
            assert word.lower() in app.graph_msg.get().lower(), (key, text, app.graph_msg.get())
        assert not errors                                         # explained in the tab, no pop-up per keystroke
        app.reset_graph(); app.draw_graph()
        assert app.graph_figure is not before and app.graph_msg.get() == ""     # recovers
    finally:
        app.destroy()

def test_gui_graph_redraw_is_debounced():
    need_matplotlib()
    app, gui, errors = graph_app()
    try:
        app.run()
        app.graph_vars["title"].set("a"); first = app._graph_job
        app.graph_vars["title"].set("ab"); second = app._graph_job
        assert first is not None and second is not None and first != second     # the earlier redraw was cancelled
        app.after_cancel(second)
    finally:
        app.destroy()

def test_gui_graph_save_honours_export_size_and_format():
    need_matplotlib()
    app, gui, errors = graph_app()
    try:
        app.run()
        d = tempfile.mkdtemp()
        V = app.graph_vars
        V["width"].set("6"); V["height"].set("3"); V["dpi"].set("100")
        gui.filedialog.asksaveasfilename = lambda **k: os.path.join(d, "g.png")
        app.save_graph_file()
        import struct
        head = open(os.path.join(d, "g.png"), "rb").read(24)
        assert struct.unpack(">II", head[16:24]) == (600, 300) and not errors
        gui.filedialog.asksaveasfilename = lambda **k: os.path.join(d, "g.svg")
        V["title"].set("Exported")
        app.save_graph_file()
        assert "Exported" in open(os.path.join(d, "g.svg")).read()
        gui.filedialog.asksaveasfilename = lambda **k: os.path.join(d, "g.xyz")
        app.save_graph_file()
        assert errors and ".png" in errors[-1]
        V["dpi"].set("10"); errors.clear(); app.save_graph_file()
        assert errors and "50 dpi" in errors[-1]
        V["dpi"].set("100"); gui.filedialog.asksaveasfilename = lambda **k: ""
        errors.clear(); app.save_graph_file()
        assert not errors                                         # cancelling does nothing
    finally:
        app.destroy()

def test_gui_graph_reset_and_kind_toggle():
    need_matplotlib()
    app, gui, errors = graph_app()
    try:
        app.run()
        V = app.graph_vars
        V["value"].set("pI"); V["group"].set("charge_states"); V["bins"].set("30"); V["title"].set("x"); V["style"].set("Default")
        app.reset_graph()
        assert V["value"].get() == "pI" and V["group"].get() == "charge_states"     # what is plotted is kept
        assert V["bins"].get() == "" and V["title"].get() == "" and V["style"].get() == "Prism"
        V["kind"].set("box"); app.update_idletasks()
        assert all(str(w.cget("state")) == "disabled" for w in app.hist_widgets)
        assert any(str(w.cget("state")) != "disabled" for w in app.box_widgets)
        V["kind"].set("histogram"); app.update_idletasks()
        assert all(str(w.cget("state")) != "disabled" for w in app.hist_widgets)
        assert all(str(w.cget("state")) == "disabled" for w in app.box_widgets)
    finally:
        app.destroy()

def test_gui_graph_follows_antigen_columns():
    need_matplotlib()
    path = os.path.join(DATA, "peaks_real_slice.csv")
    acc = list(csv.DictReader(open(path)))[0]["Protein Accession"]
    app, gui, errors = graph_app()
    try:
        app.antigen_path.set(write_tmp(f"GENE1,{acc}\n", "ct.txt"))
        app.run()
        assert "ct_antigen_match" in list(app.group_combo.cget("values"))
        app.graph_vars["group"].set("ct_antigen_match"); app.graph_vars["kind"].set("box"); app.draw_graph()
        labels = [t.get_text().split("\n")[0] for t in app.graph_figure.axes[0].get_xticklabels()]
        assert labels == ["no", "yes"]
    finally:
        app.destroy()


def test_gui_without_matplotlib_still_calculates():
    """The Graph tab must degrade gracefully (message, no crash) when matplotlib is missing."""
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        app, gui, errors = graph_app()
        try:
            app.run()
            assert app.tree.get_children() and app.graph_figure is None
            assert "Install matplotlib" in app.graph_msg.get() and not errors
        finally:
            app.destroy()
    else:
        raise Skip("matplotlib is installed; this check only applies without it")


if __name__ == "__main__":
    fails = 0
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import test_graphs                                            # graph tests run with the rest
    tests = {k: v for k, v in globals().items() if k.startswith("test_") and callable(v)}
    tests.update({k: v for k, v in vars(test_graphs).items() if k.startswith("test_") and callable(v)})
    for name, fn in sorted(tests.items()):
            try:
                fn(); print("PASS", name)
            except Exception as e:
                if type(e).__name__ == "Skip":                    # also catches test_graphs.Skip
                    print("SKIP", name, "->", e)
                else:
                    fails += 1; print("FAIL", name, "->", type(e).__name__, e)
    sys.exit(1 if fails else 0)
