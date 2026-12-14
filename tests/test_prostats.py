import pandas as pd
import pytest

from cerberus_x import cerberus_prostats
from conftest import known_bug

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


@known_bug("proteins are counted as annotated only if found > 1, so a protein "
           "with exactly one hit above min score is not counted")
def test_getStats_counts_single_hit_proteins(stats_run):
    stats, _, _ = stats_run
    assert stats["Protein Count (>Min Score)"] == 1
    assert stats["% Proteins > Min Score"] == 50.0


@known_bug("per-DB summary is named 'annotation_summary_COG..tsv' "
           "(f'.{suffix}' where suffix already contains the dot)")
def test_getStats_per_db_summary_filename(stats_run):
    _, summary, _ = stats_run
    assert (summary.parent / "annotation_summary_COG.tsv").exists()
