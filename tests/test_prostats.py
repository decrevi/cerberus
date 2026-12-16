import pandas as pd
import pytest

from cerberus_x import cerberus_prostats

getStats = cerberus_prostats.getStats.func


@pytest.fixture
def stats_run(tmp_path, lookup_db):
    faa = tmp_path / "proteins.faa"
    faa.write_text(">p1 first\nMKKLL\nAAA\n>p2 second\nMSSS\n")
    hits = tmp_path / "filtered-COG.tsv"
    hits.write_text(
        "target\tquery\te-value\tscore\tlength\tstart\tend\n"
        "p1\tCOG0002\t1e-30\t100.0\t8\t1\t8\n"
    )
    summary = tmp_path / "final" / "final_annotation_summary.tsv"
    summary.parent.mkdir()
    out_faa = tmp_path / "final" / "annotated.faa"

    stats = getStats(faa, {"COG": hits}, {}, 60, {"COG": lookup_db}, summary, out_faa)
    return stats, summary, out_faa


def test_getStats_summary_rows(stats_run):
    _, summary, _ = stats_run
    df = pd.read_csv(summary, sep="\t", dtype=str).fillna("")
    p1 = df[df.target == "p1"].iloc[0]
    p2 = df[df.target == "p2"].iloc[0]
    assert p1["product"] == "N-acetyl reductase"
    assert p1.best_hit == "COG0002"
    assert p1.HMM == "COG"
    assert p1.EC == "1.2.1.38"
    assert p1["ORF_length-aa"] == "8"
    assert p2["product"] == "Hypothetical"


def test_getStats_writes_annotated_faa(stats_run):
    _, _, out_faa = stats_run
    assert out_faa.read_text() == ">p1 N-acetyl reductase\nMKKLL\nAAA\n>p2 Hypothetical\nMSSS\n"


def test_getStats_totals(stats_run):
    stats, _, _ = stats_run
    assert stats["Protein Count (Total)"] == 2
    assert stats["Average Protein Length"] == 6


def test_getStats_counts_single_hit_proteins(stats_run):
    stats, _, _ = stats_run
    assert stats["Protein Count (>Min Score)"] == 1
    assert stats["% Proteins > Min Score"] == 50.0


def test_getStats_per_db_summary_filename(stats_run):
    _, summary, _ = stats_run
    assert (summary.parent / "annotation_summary_COG.tsv").exists()


# ---------- column values ----------

@pytest.fixture
def stats_run_gff(tmp_path, lookup_db):
    """Two proteins (with stop '*'), a GFF listing them in a different order, two hits for p1."""
    faa = tmp_path / "proteins.faa"
    faa.write_text(">p1\nMKKLLAAA*\n>p2\nMSSS*\n")
    faa.with_suffix(".gff").write_text(
        "##gff-version 3\n"
        "ctg\tcaller\tCDS\t100\t114\t.\t-\t0\tID=p2;note=x\n"
        "ctg\tcaller\tCDS\t1\t27\t.\t+\t0\tID=p1;note=y\n")
    hits = tmp_path / "filtered-COG.tsv"
    hits.write_text(
        "target\tquery\te-value\tscore\tlength\tstart\tend\n"
        "p1\tCOG0002\t1e-30\t100.0\t9\t2\t7\n"
        "p1\tCOG0001\t1e-10\t70.0\t9\t1\t3\n")
    summary = tmp_path / "final" / "final_annotation_summary.tsv"
    summary.parent.mkdir()
    getStats(faa, {"COG": hits}, {}, 60, {"COG": lookup_db}, summary, tmp_path / "final" / "a.faa")
    return summary


def test_getStats_columns(stats_run_gff):
    df = pd.read_csv(stats_run_gff, sep="\t", dtype=str).fillna("").set_index("target")
    p1, p2 = df.loc["p1"], df.loc["p2"]
    assert (p1.ORF_start, p1.ORF_end) == ("1", "27")        # matched by GFF ID, not by line order
    assert (p2.ORF_start, p2.ORF_end) == ("100", "114")
    assert p1["ORF_length-aa"] == "8"                       # stop '*' not counted
    assert (p1.best_hit, p1.hit_start, p1.hit_end, p1["hit_length-aa"]) == ("COG0002", "2", "7", "6")  # inclusive


def test_getStats_per_db_file_matches_header(stats_run_gff):
    per_db = pd.read_csv(stats_run_gff.with_name("annotation_summary_COG.tsv"), sep="\t", dtype=str).fillna("")
    best = per_db[per_db.target == "p1"].iloc[0]  # all hits are listed, best first
    assert (best.best_hit, best.ORF_start, best.ORF_end, best["ORF_length-aa"]) == ("COG0002", "1", "27", "8")
    assert (best.hit_start, best.hit_end, best["hit_length-aa"]) == ("2", "7", "6")
    assert list(per_db[per_db.target == "p1"].best_hit) == ["COG0002", "COG0001"]
    hypothetical = per_db[per_db.target == "p2"].iloc[0]
    assert (hypothetical["product"], hypothetical.ORF_start, hypothetical["ORF_length-aa"]) == ("Hypothetical", "100", "4")


def test_read_gff_normalises_phanotate_ids(tmp_path):
    gff = tmp_path / "x.gff"
    gff.write_text("##gff-version 3\nctg\tNone\tCDS\t1\t465\t.\t+\t.\tID=ctg_CDS_[1..465];note=a;\n"
                   "##FASTA\n>ctg\nACGT\n")
    rows = cerberus_prostats.read_gff(gff)
    assert [r[0] for r in rows] == ["ctg_CDS_1_465"]


def test_match_gff_by_position_without_ids():
    rows = [(None, ["c", ".", "CDS", "1", "9"]), (None, ["c", ".", "CDS", "20", "29"])]
    assert cerberus_prostats.match_gff(rows, ["a", "b"])["b"][3] == "20"
    assert cerberus_prostats.match_gff(rows, ["a"]) == {}  # counts differ: no guessing


def test_read_lookup_first_row_per_id(tmp_path):
    lookup = tmp_path / "DB.tsv"
    lookup.write_text("ID\tFunction\tEC\nK1\tfirst\t1.1.1.1\nK1\tsecond\t\nK2\tother\t\n")
    assert cerberus_prostats.read_lookup(lookup) == {"K1": ("first", "1.1.1.1", ""), "K2": ("other", "", "")}


def test_getStats_best_hit_by_evalue_then_score(tmp_path, lookup_db):
    faa = tmp_path / "proteins.faa"
    faa.write_text(">p1\nMKKLLAAA\n>p2\nMSSS\n")
    hits = tmp_path / "filtered-COG.tsv"
    hits.write_text(
        "target\tquery\te-value\tscore\tlength\tstart\tend\n"
        "p1\tCOG0001\t1e-10\t300.0\t8\t1\t8\n"   # higher score, worse e-value
        "p1\tCOG0002\t1e-30\t100.0\t8\t1\t8\n"
        "p2\tCOG0001\t1e-20\t50.0\t4\t1\t4\n"    # equal e-values: score breaks the tie
        "p2\tCOG0002\t1e-20\t80.0\t4\t1\t4\n")
    summary = tmp_path / "final" / "final_annotation_summary.tsv"
    summary.parent.mkdir()
    getStats(faa, {"COG": hits}, {}, 0, {"COG": lookup_db}, summary, tmp_path / "final" / "a.faa")

    df = pd.read_csv(summary, sep="\t", dtype=str).set_index("target")
    assert df.loc["p1"].best_hit == "COG0002"
    assert df.loc["p2"].best_hit == "COG0002"
    per_db = pd.read_csv(summary.with_name("annotation_summary_COG.tsv"), sep="\t", dtype=str)
    assert per_db[per_db.target == "p1"].best_hit.tolist() == ["COG0002", "COG0001"]
