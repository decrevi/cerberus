import pytest

from cerberus_x import Chunker


@pytest.mark.parametrize(
    "text, expected",
    [
        ("0 B", 0),
        ("1 K", 1024),
        ("1 k", 1024),
        ("1 M", 1048576),
        ("5M", 5 * 1024**2),
        ("1000M", 1000 * 1024**2),
        ("1 Gi", 1073741824),
        ("1 tera", 1099511627776),
        ("0.5kilo", 512),
        ("0.1  byte", 0),
    ],
)
def test_human2bytes(text, expected):
    assert Chunker.human2bytes(text) == expected


def test_human2bytes_rejects_unknown_unit():
    with pytest.raises(ValueError):
        Chunker.human2bytes("12 foo")


def _write_fasta(path, n_records, seq_len=100):
    text = "".join(f">prot{i} desc\n{'M' * seq_len}\n" for i in range(n_records))
    path.write_text(text)
    return text


def test_create_chunks_splits_on_record_boundaries(tmp_path):
    src = tmp_path / "in.faa"
    original = _write_fasta(src, 200)  # ~23 KB

    chunks = Chunker.create_chunks(src, tmp_path / "chunks", "4K", ">")

    assert len(chunks) > 1
    for chunk in chunks:
        with open(chunk) as fh:
            assert fh.read(1) == ">", f"{chunk} does not start at a record header"
    # Concatenating the chunks back together must reproduce the input exactly.
    rebuilt = "".join(open(c).read() for c in sorted(chunks))
    assert rebuilt == original


def test_create_chunks_single_chunk_when_small(tmp_path):
    src = tmp_path / "in.faa"
    _write_fasta(src, 3)
    chunks = Chunker.create_chunks(src, tmp_path / "chunks", "1M", ">")
    assert len(chunks) == 1


def test_create_chunks_ignores_stale_files(tmp_path):
    dest = tmp_path / "chunks"
    dest.mkdir()
    (dest / "in.00007.faa").write_text(">stale\nMMMM\n")
    src = tmp_path / "in.faa"
    _write_fasta(src, 3)

    chunks = Chunker.create_chunks(src, dest, "1M", ">")

    assert all("00007" not in str(c) for c in chunks)


def test_create_chunks_counts_records(tmp_path):
    src = tmp_path / "in.faa"
    _write_fasta(src, 200)
    chunks, records = Chunker.create_chunks(src, tmp_path / "chunks", "4K", ">", count=True)
    assert len(chunks) > 1
    assert records == 200


def test_create_chunks_counts_line_groups(tmp_path):
    src = tmp_path / "in.fq"
    src.write_text("".join(f"@r{i}\nACGT\n+\nIIII\n" for i in range(10)))
    _, records = Chunker.create_chunks(src, tmp_path / "chunks", "1M", lines=4, count=True)
    assert records == 10
