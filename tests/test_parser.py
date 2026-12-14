import pandas as pd

from cerberus_x import cerberus_parser
from conftest import known_bug

parseHmmer = cerberus_parser.parseHmmer.func
createCountTables = cerberus_parser.createCountTables.func
top5 = cerberus_parser.top5.func

FILTERED_HEADER = "target\tquery\te-value\tscore\tlength\tstart\tend\n"


def _filtered(tmp_path, rows, name="filtered-COG.tsv"):
    path = tmp_path / name
    path.write_text(FILTERED_HEADER + "".join("\t".join(map(str, r)) + "\n" for r in rows))
    return path


def test_parseHmmer_counts_and_rollup(tmp_path, lookup_db):
    tsv = _filtered(tmp_path, [
        ("p1", "COG0001", "1.0E-20", 80.0, 300, 1, 200),
        ("p2", "COG0001", "1.0E-30", 90.0, 300, 1, 200),
        ("p3", "COG0002", "1.0E-40", 99.0, 300, 1, 200),
    ])
    out = tmp_path / "parse"

    rollups = parseHmmer(tsv, {"MINSCORE": 0}, out, "COG", lookup_db)

    assert set(rollups) == {"COG"}
    counts = pd.read_csv(out / "counts_COG.tsv", sep="\t")
    assert dict(zip(counts.ID, counts["count"])) == {"COG0001": 2, "COG0002": 1}
    rollup = pd.read_csv(rollups["COG"], sep="\t")
    assert dict(zip(rollup.ID, rollup.Count)) == {"COG0001": 2, "COG0002": 1}
    assert (out / "top_5-COG.tsv").exists()


def test_parseHmmer_no_hits_returns_empty(tmp_path, lookup_db):
    tsv = _filtered(tmp_path, [])
    assert parseHmmer(tsv, {"MINSCORE": 0}, tmp_path / "parse", "COG", lookup_db) == {}


def test_createCountTables_levels_and_functions(tmp_path, lookup_db):
    tsv = _filtered(tmp_path, [("p1", "COG0001", "1e-20", 80.0, 300, 1, 200)])
    rollups = parseHmmer(tsv, {"MINSCORE": 0}, tmp_path / "parse", "COG", lookup_db)

    tables = createCountTables(rollups, tmp_path / "counts")

    df = pd.read_csv(tables["COG"], sep="\t")
    names = dict(zip(df.Name, df.Count))
    assert names["lvl1: Metabolism"] == 1
    assert names["lvl2: Heme biosynthesis"] == 1
    assert names["COG0001: Glutamate aminotransferase"] == 1


@known_bug("empty L-level cells are read by pandas as NaN, which is truthy, "
           "so 'lvlN: nan' categories appear in the count tables")
def test_createCountTables_skips_empty_levels(tmp_path, lookup_db):
    # COG0003 has only L1 filled in the lookup table
    tsv = _filtered(tmp_path, [("p1", "COG0003", "1e-20", 80.0, 300, 1, 200)])
    rollups = parseHmmer(tsv, {"MINSCORE": 0}, tmp_path / "parse", "COG", lookup_db)

    tables = createCountTables(rollups, tmp_path / "counts")

    names = pd.read_csv(tables["COG"], sep="\t").Name.tolist()
    assert not [n for n in names if n.endswith(": nan")]


@known_bug("top5 sorts by the e-value *string* and compares score against the "
           "e-value column, so the kept 'top 5' are not the 5 best hits")
def test_top5_keeps_five_best_hits(tmp_path):
    tsv = tmp_path / "filtered.tsv"
    # Q1..Q5 are good hits; Q6 arrives last and is the weakest, so it must
    # not displace anything.  Mixed mantissas make string order != numeric.
    evalues = ["2.0E-05", "1.0E-10", "1.0E-20", "1.0E-30", "1.0E-40", "5.0E-03"]
    scores = [30.0, 50.0, 80.0, 100.0, 120.0, 10.0]
    hits = [
        ("p1", f"Q{i}", e, s, 300, 1, 200, "COG")
        for i, (e, s) in enumerate(zip(evalues, scores), 1)
    ]
    tsv.write_text("target\tquery\te-value\tscore\tlength\tstart\tend\thmmDB\n"
                   + "".join("\t".join(map(str, h)) + "\n" for h in hits))

    out = top5(tsv, tmp_path / "top_5.tsv")

    rows = pd.read_csv(out, sep="\t")
    assert rows.ID.tolist() == ["Q5", "Q4", "Q3", "Q2", "Q1"]


def test_merge_tsv_fills_missing_with_zero(tmp_path):
    a = tmp_path / "a.tsv"
    b = tmp_path / "b.tsv"
    a.write_text("ID\tcount\nK1\t3\nK3\t1\n")
    b.write_text("ID\tcount\nK2\t5\nK3\t2\n")
    out = tmp_path / "merged.tsv"

    assert cerberus_parser.merge_tsv({"A": a, "B": b}, out)

    assert out.read_text().splitlines() == [
        "ID\tA\tB",
        "K1\t3\t0",
        "K2\t0\t5",
        "K3\t1\t2",
    ]


def test_merge_tsv_nothing_to_merge(tmp_path):
    a = tmp_path / "a.tsv"
    a.write_text("ID\tcount\n")
    assert cerberus_parser.merge_tsv({"A": a}, tmp_path / "merged.tsv") is False
