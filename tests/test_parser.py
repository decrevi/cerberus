import pandas as pd

from cerberus_x import cerberus_parser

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


def test_createCountTables_skips_empty_levels(tmp_path, lookup_db):
    # COG0003 has only L1 filled in the lookup table
    tsv = _filtered(tmp_path, [("p1", "COG0003", "1e-20", 80.0, 300, 1, 200)])
    rollups = parseHmmer(tsv, {"MINSCORE": 0}, tmp_path / "parse", "COG", lookup_db)

    tables = createCountTables(rollups, tmp_path / "counts")

    names = pd.read_csv(tables["COG"], sep="\t").Name.tolist()
    assert not [n for n in names if n.endswith(": nan")]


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


def test_createCountTables_function_counted_once_per_id(tmp_path):
    """A KEGG KO can appear in many pathways (one lookup row each). Levels are
    counted per row, but the Function entry must be counted once per ID."""
    db = tmp_path / "db"
    db.mkdir()
    (db / "KEGG.tsv").write_text(
        "L1\tL2\tL3\tID\tFunction\tEC\tGene\n"
        "Metabolism\tCarbohydrate\tGlycolysis\tK00844\tHexokinase\t2.7.1.1\tHK\n"
        "Metabolism\tCarbohydrate\tGalactose\tK00844\tHexokinase\t2.7.1.1\tHK\n"
        "Metabolism\tCarbohydrate\tStarch\tK00844\tHexokinase\t2.7.1.1\tHK\n"
    )
    tsv = _filtered(tmp_path, [
        ("p1", "K00844", "1e-20", 80.0, 300, 1, 200),
        ("p2", "K00844", "1e-20", 80.0, 300, 1, 200),
    ])
    rollups = parseHmmer(tsv, {"MINSCORE": 0}, tmp_path / "parse", "KOFam_all_KEGG",
                         db / "KOFam_all.hmm.gz")

    tables = createCountTables(rollups, tmp_path / "counts")

    names = dict(pd.read_csv(tables["KOFam_all_KEGG"], sep="\t")[["Name", "Count"]].values)
    assert names["K00844: Hexokinase"] == 2
    assert names["lvl3: Glycolysis"] == 2
    assert names["lvl2: Carbohydrate"] == 6  # one per pathway row


def test_createCountTables_resume_reuses_existing(tmp_path):
    out = tmp_path / "counts"
    out.mkdir()
    existing = out / "rollup-counts_COG.tsv"
    existing.write_text("sentinel\n")

    tables = createCountTables({"COG": tmp_path / "missing.tsv"}, out, replace=False)

    assert tables == {"COG": existing}
    assert existing.read_text() == "sentinel\n"


def test_parseHmmer_lookup_errors_logged_per_db(tmp_path, lookup_db):
    tsv = _filtered(tmp_path, [("p1", "COG9999", "1e-20", 80.0, 300, 1, 200)])
    out = tmp_path / "parse"
    parseHmmer(tsv, {"MINSCORE": 0}, out, "COG", lookup_db)
    assert "COG9999" in (out / "lookup_COG.err").read_text()


def test_top5_ranks_by_evalue_then_score(tmp_path):
    tsv = tmp_path / "filtered.tsv"
    # Q1 has the best score but the worst e-value; Q2/Q3 tie on e-value, score breaks it.
    hits = [("p1", "Q1", "1.0E-05", 200.0), ("p1", "Q2", "1.0E-30", 50.0), ("p1", "Q3", "1.0E-30", 60.0)]
    tsv.write_text("target\tquery\te-value\tscore\tlength\tstart\tend\thmmDB\n"
                   + "".join(f"{t}\t{q}\t{e}\t{s}\t300\t1\t200\tCOG\n" for t, q, e, s in hits))

    rows = pd.read_csv(top5(tsv, tmp_path / "top_5.tsv"), sep="\t")
    assert rows.ID.tolist() == ["Q3", "Q2", "Q1"]


def test_parseHmmer_top5_ranks_by_evalue_then_score(tmp_path, lookup_db):
    tsv = tmp_path / "filtered.tsv"
    # 'query' is the column parseHmmer groups by; the weakest e-value must drop out of the top 5.
    hits = [("t0", "1.0E-03", 500.0)] + [(f"t{i}", "1.0E-20", float(i)) for i in range(1, 6)]
    tsv.write_text("target\tquery\te-value\tscore\tlength\tstart\tend\n"
                   + "".join(f"{t}\tCOG0001\t{e}\t{s}\t300\t1\t200\n" for t, e, s in hits))

    parseHmmer(tsv, {"MINSCORE": 0}, tmp_path / "parse", "COG", lookup_db)

    rows = pd.read_csv(tmp_path / "parse" / "top_5-COG.tsv", sep="\t")
    assert rows["Target Name"].tolist() == ["t5", "t4", "t3", "t2", "t1"]
