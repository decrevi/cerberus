import pyhmmer
import pytest

from cerberus_x import cerberus_hmm

searchHMM = cerberus_hmm.searchHMM.func
filterHMM = cerberus_hmm.filterHMM.func


# ---------- loadHMMs ----------
# loadHMMs reads the *bundled* lib/DB/databases.tsv to know the standard DB names.

def _touch(path):
    path.write_bytes(b"")
    return path


def test_loadHMMs_standard_db(tmp_path):
    hmm = _touch(tmp_path / "COG.hmm.gz")
    assert cerberus_hmm.loadHMMs(tmp_path, ["COG"]) == {"COG": hmm}


def test_loadHMMs_skips_missing_db(tmp_path, capsys):
    assert cerberus_hmm.loadHMMs(tmp_path, ["COG"]) == {}
    assert "download" in capsys.readouterr().out


def test_loadHMMs_kofam_expands_to_kegg_and_foam(tmp_path):
    hmm = _touch(tmp_path / "KOFam_all.hmm.gz")
    assert cerberus_hmm.loadHMMs(tmp_path, ["KOFam_all"]) == {
        "KOFam_all_KEGG": hmm,
        "KOFam_all_FOAM": hmm,
    }


def test_loadHMMs_strips_commas(tmp_path):
    _touch(tmp_path / "COG.hmm.gz")
    _touch(tmp_path / "CAZy.hmm.gz")
    assert set(cerberus_hmm.loadHMMs(tmp_path, ["COG,", "CAZy"])) == {"COG", "CAZy"}


def test_loadHMMs_all_includes_kofam(tmp_path):
    _touch(tmp_path / "KOFam_all.hmm.gz")
    _touch(tmp_path / "COG.hmm.gz")
    loaded = cerberus_hmm.loadHMMs(tmp_path, ["ALL"])
    assert "COG" in loaded
    assert "KOFam_all_KEGG" in loaded


def test_loadHMMs_custom_db(tmp_path):
    hmm = _touch(tmp_path / "MyDB.hmm")
    _touch(tmp_path / "MyDB.tsv")
    assert cerberus_hmm.loadHMMs(tmp_path, [str(hmm)]) == {"MyDB": hmm}


def test_loadHMMs_custom_db_requires_tsv(tmp_path):
    hmm = _touch(tmp_path / "MyDB.hmm")
    assert cerberus_hmm.loadHMMs(tmp_path, [str(hmm)]) == {}


# ---------- searchHMM (real pyhmmer run) ----------

@pytest.fixture
def small_search(tmp_path, data_dir):
    """Build an HMM from the first COG protein and a 2-sequence target set:
    the protein itself (must hit) and a shuffled decoy (must not)."""
    alphabet = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.easel.SequenceFile(data_dir / "COG_pc_Top10.faa", digital=True,
                                    alphabet=alphabet) as fh:
        query = fh.read()
    builder = pyhmmer.plan7.Builder(alphabet)
    hmm, _, _ = builder.build(query, pyhmmer.plan7.Background(alphabet))
    hmm.name = "TESTFAM"
    hmm_path = tmp_path / "test.hmm"
    with open(hmm_path, "wb") as fh:
        hmm.write(fh)

    seq = query.textize().sequence
    decoy = "".join(sorted(seq))  # same composition, no homology
    amino = tmp_path / "proteins.faa"
    amino.write_text(f">target1 real\n{seq}\n>decoy1 sorted\n{decoy}\n")
    return amino, hmm_path


def test_searchHMM_finds_hit(tmp_path, small_search):
    amino, hmm_path = small_search
    out = tmp_path / "out" / "hits.tsv"

    result = searchHMM(amino, 1e-9, 25, hmm_path, out, CPUs=1)

    assert result == out
    rows = [l.split("\t") for l in out.read_text().splitlines()]
    assert len(rows) >= 1
    assert {r[0] for r in rows} == {"target1"}
    target, query, evalue, score, length, start, end = rows[0]
    assert query == "TESTFAM"  # str, not b'TESTFAM' (pyhmmer >= 0.11 API)
    assert float(evalue) < 1e-9 and float(score) >= 25
    assert int(start) < int(end) <= int(length)
    assert not out.with_suffix(".tmp").exists()


def test_searchHMM_minscore_filters(tmp_path, small_search):
    amino, hmm_path = small_search
    out = tmp_path / "hits.tsv"
    searchHMM(amino, 1e-9, 100000, hmm_path, out, CPUs=1)
    assert out.read_text() == ""


def test_searchHMM_resume_skips_existing(tmp_path, small_search):
    amino, hmm_path = small_search
    out = tmp_path / "hits.tsv"
    out.write_text("sentinel\n")
    searchHMM(amino, 1e-9, 25, hmm_path, out, CPUs=1, replace=False)
    assert out.read_text() == "sentinel\n"


def test_searchHMM_chunks_with_Z_match_unchunked(tmp_path, small_search):
    """E-values depend on the number of sequences searched; with Z set to the sample's total,
    searching it in chunks must give exactly the same hits as searching it whole."""
    import random
    from cerberus_x import Chunker
    amino, hmm_path = small_search
    seq = amino.read_text().split("\n")[1]
    rng = random.Random(1)
    # the real protein, plus mutated copies (weaker hits) between unrelated decoys
    records = [f">target0\n{seq}\n"]
    for i in range(1, 300):
        if i % 50 == 0:
            mutated = "".join(c if rng.random() > 0.3 else rng.choice("ACDEFGHIKLMNPQRSTVWY") for c in seq)
            records.append(f">target{i}\n{mutated}\n")
        else:
            records.append(f">decoy{i}\n{''.join(rng.sample(seq, len(seq)))}\n")
    sample = tmp_path / "sample.faa"
    sample.write_text("".join(records))

    def lines(text): # hit order follows the search, not the file
        return sorted(text.splitlines())

    whole = lines(searchHMM(sample, 1e-3, 0, hmm_path, tmp_path / "whole.tsv", CPUs=1).read_text())
    chunks, n = Chunker.create_chunks(sample, tmp_path / "chunks", "20K", ">", count=True)
    assert n == 300 and len(chunks) > 2

    def chunked(Z):
        return lines("".join(searchHMM(chunk, 1e-3, 0, hmm_path, tmp_path / f"{Z}-{i}.tsv", CPUs=1, Z=Z).read_text()
                             for i, chunk in enumerate(chunks)))

    assert len(whole) > 1
    assert chunked(None) != whole  # without Z each chunk gets smaller E-values
    assert chunked(n) == whole


@pytest.fixture
def hmm_cache():
    """Empty HMM_CACHE for the test, restored afterwards."""
    saved = dict(cerberus_hmm.HMM_CACHE)
    cerberus_hmm.HMM_CACHE.clear()
    yield cerberus_hmm.HMM_CACHE
    cerberus_hmm.HMM_CACHE.clear()
    cerberus_hmm.HMM_CACHE.update(saved)


def test_preload_hmms_then_search_uses_ram(tmp_path, small_search, hmm_cache):
    amino, hmm_path = small_search
    streamed = tmp_path / "streamed.tsv"
    searchHMM(amino, 1e-9, 25, hmm_path, streamed, CPUs=1)

    loaded = cerberus_hmm.preload_hmms([hmm_path, hmm_path], threads=2)
    assert list(loaded) == [str(hmm_path)] and [h.name for h in loaded[str(hmm_path)]] == ["TESTFAM"]
    hmm_path.write_bytes(b"") # the search must not read the file any more
    cached = tmp_path / "cached.tsv"
    searchHMM(amino, 1e-9, 25, hmm_path, cached, CPUs=1)
    assert cached.read_text() == streamed.read_text() != ""


def test_preload_hmms_smallest_first_within_memory(tmp_path, small_search, hmm_cache, capsys):
    _, hmm_path = small_search
    big = tmp_path / "big.hmm"
    big.write_bytes(hmm_path.read_bytes() * 3)
    size = hmm_path.stat().st_size * cerberus_hmm.RAM_PER_GZ_BYTE
    available = (size * 2) / cerberus_hmm.RAM_FRACTION # room for the small one, not the big one
    loaded = cerberus_hmm.preload_hmms([big, hmm_path], available=available)
    assert list(loaded) == [str(hmm_path)] and str(big) not in hmm_cache
    assert "big.hmm" in capsys.readouterr().out
    assert cerberus_hmm.preload_hmms([big], available=0) == {}


@pytest.mark.parametrize("total,max_node,searches,expected", [
    (12, 12, 1, 12),   # one search uses every CPU (was capped at 4)
    (12, 12, 3, 4),
    (12, 12, 10, 4),   # at least 4, so the largest searches don't run alone on 1 thread
    (24, 24, 5, 5),    # rounded up
    (12, 12, 50, 4),
    (2, 2, 1, 2),      # fewer than 4 CPUs
    (40, 8, 1, 8),     # no more than the largest node has
    (12, 12, 0, 12),
])
def test_search_threads(total, max_node, searches, expected):
    assert cerberus_hmm.search_threads(total, max_node, searches) == expected


# ---------- filterHMM ----------

def _hits(tmp_path, rows):
    path = tmp_path / "COG-sample.tsv"
    path.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))
    return path


def _filtered_rows(path):
    lines = path.read_text().splitlines()
    assert lines[0].split("\t") == ["target", "query", "e-value", "score", "length", "start", "end"]
    return sorted(tuple(l.split("\t")) for l in lines[1:])


def test_filterHMM_overlap_keeps_best_evalue(tmp_path, lookup_db):
    hits = _hits(tmp_path, [
        ("p1", "COG0001", 1e-20, 80.0, 300, 10, 200),
        ("p1", "COG0002", 1e-50, 150.0, 300, 20, 210),  # overlaps, better
    ])
    out = filterHMM(hits, tmp_path / "filtered.tsv", lookup_db)
    rows = _filtered_rows(out)
    assert [r[1] for r in rows] == ["COG0002"]


def test_filterHMM_non_overlapping_domains_kept(tmp_path, lookup_db):
    hits = _hits(tmp_path, [
        ("p1", "COG0001", 1e-20, 80.0, 600, 10, 200),
        ("p1", "COG0002", 1e-30, 90.0, 600, 300, 500),
    ])
    out = filterHMM(hits, tmp_path / "filtered.tsv", lookup_db)
    assert [r[1] for r in _filtered_rows(out)] == ["COG0001", "COG0002"]


def test_filterHMM_drops_ids_missing_from_lookup(tmp_path, lookup_db):
    hits = _hits(tmp_path, [("p1", "COG9999", 1e-20, 80.0, 300, 10, 200)])
    out = filterHMM(hits, tmp_path / "filtered.tsv", lookup_db)
    assert _filtered_rows(out) == []


def test_filterHMM_lookup_is_exact_match(tmp_path, lookup_db):
    hits = _hits(tmp_path, [("p1", "COG000", 1e-20, 80.0, 300, 10, 200)])
    out = filterHMM(hits, tmp_path / "filtered.tsv", lookup_db)
    assert _filtered_rows(out) == []


def test_filterHMM_lookup_handles_regex_metachars(tmp_path):
    db = tmp_path / "db"
    db.mkdir()
    (db / "Custom.tsv").write_text("ID\tFunction\nGp(1)\tPhage protein\n")
    hits = _hits(tmp_path, [("p1", "Gp(1)", 1e-20, 80.0, 300, 10, 200)])
    out = filterHMM(hits, tmp_path / "filtered.tsv", db / "Custom.hmm")
    assert [r[1] for r in _filtered_rows(out)] == ["Gp(1)"]


def test_filterHMM_logs_malformed_lines(tmp_path, lookup_db):
    hits = tmp_path / "COG-sample.tsv"
    hits.write_text("garbage line\n")
    out = filterHMM(hits, tmp_path / "filtered.tsv", lookup_db)
    assert _filtered_rows(out) == []
    assert "Failed to read line" in out.with_suffix(".log").read_text()


def test_load_lookup_ids(tmp_path):
    tsv = tmp_path / "X.tsv"
    tsv.write_text("L1\tID\tFunction\r\nA\tid1\tf\r\nB\tid2\t\r\n\n")
    assert cerberus_hmm.load_lookup_ids(tsv) == {"id1", "id2"}


def test_loadHMMs_all_uses_only_downloaded(tmp_path, capsys):
    _touch(tmp_path / "COG.hmm.gz")
    loaded = cerberus_hmm.loadHMMs(tmp_path, ["all"])
    assert loaded == {"COG": tmp_path / "COG.hmm.gz"}
    assert "ERROR" not in capsys.readouterr().out


# ---------- convertHMMER (--hmmer-tsv) ----------

convertHMMER = cerberus_hmm.convertHMMER.func

DOMTBL_HEADER = (
    "#                                                                            --- full sequence --- -------------- this domain -------------   hmm coord   ali coord   env coord\n"
    "# target name        accession   tlen query name           accession   qlen   E-value  score  bias   #  of  c-Evalue  i-Evalue  score  bias  from    to  from    to  from    to  acc description of target\n"
)


def _domtbl_row(target, tlen, query, qlen, evalue, score, ali_from, ali_to):
    return (f"{target:<20} - {tlen:>5} {query:<20} - {qlen:>5} {evalue:>9} {score + 1:>6} 0.1   1   1 "
            f"{evalue} {evalue} {score:>6} 0.1 1 {qlen} {ali_from} {ali_to} {ali_from} {ali_to} 0.99 some description\n")


def _rows(path):
    return [l.split("\t") for l in path.read_text().splitlines()]


def test_convertHMMER_domtblout_hmmsearch(tmp_path):
    src = tmp_path / "x.domtblout"
    src.write_text(DOMTBL_HEADER + _domtbl_row("prot1", 300, "COG0001", 250, "1e-30", 99.5, 10, 240)
                   + _domtbl_row("prot2", 200, "COG0002", 150, "1e-02", 20.0, 5, 120))
    out = convertHMMER(src, tmp_path / "out.tsv", 1e-9, 25)
    assert _rows(out) == [["prot1", "COG0001", "1.0E-30", "99.5", "300", "10", "240"]]  # prot2 fails both thresholds


def test_convertHMMER_domtblout_hmmscan(tmp_path):
    """hmmscan puts the HMM in the target column; the program is in the trailing comments."""
    src = tmp_path / "x.domtblout"
    src.write_text(DOMTBL_HEADER + _domtbl_row("COG0001", 250, "prot1", 300, "1e-30", 99.5, 10, 240)
                   + "#\n# Program:         hmmscan\n# Version:         3.4\n")
    out = convertHMMER(src, tmp_path / "out.tsv", 1e-9, 25)
    assert _rows(out) == [["prot1", "COG0001", "1.0E-30", "99.5", "300", "10", "240"]]


def test_convertHMMER_cerberus_table(tmp_path):
    src = tmp_path / "x.tsv"
    src.write_text("target\tquery\te-value\tscore\tlength\tstart\tend\n"
                   "prot1\tCOG0001\t1.0E-30\t99.5\t300\t10\t240\n")
    out = convertHMMER(src, tmp_path / "out.tsv", 1e-9, 25)
    assert _rows(out) == [["prot1", "COG0001", "1.0E-30", "99.5", "300", "10", "240"]]


def test_convertHMMER_rejects_tblout(tmp_path, capsys):
    src = tmp_path / "x.tblout"
    src.write_text("# target name accession query name accession E-value score bias\n"
                   "prot1 - COG0001 - 1e-30 99.5 0.1 1e-30 99.0 0.1 1.0 1 0 0 1 1 1 1 desc\n")
    assert convertHMMER(src, tmp_path / "out.tsv", 1e-9, 25) is None
    assert "--domtblout" in capsys.readouterr().out
    assert not (tmp_path / "out.tsv").exists()


def test_loadHMMs_prefers_db_path_list(tmp_path):
    """A database added to the (downloaded) list in --db-path is recognised."""
    (tmp_path / "databases.tsv").write_text(
        "name\tfilename\turl\tmd5\nNewDB\tNewDB.hmm.gz\thttp://x\t" + "0" * 32 + "\n")
    hmm = _touch(tmp_path / "NewDB.hmm.gz")
    assert cerberus_hmm.loadHMMs(tmp_path, ["NewDB"]) == {"NewDB": hmm}
