from pathlib import Path

from cerberus_x import cerberus_formatFasta
from conftest import known_bug

reformat = cerberus_formatFasta.reformat.func
removeN = cerberus_formatFasta.removeN.func
split_sequenceN = cerberus_formatFasta.split_sequenceN


# ---------- reformat (FASTQ -> FASTA) ----------

def test_reformat_converts_fastq_to_fasta(tmp_path):
    fq = tmp_path / "reads.fastq"
    fq.write_text("@r1 desc one\nACGT\n+\nIIII\n@r2 desc two\nGGCC\n+\nIIII\n")

    out = reformat(fq, tmp_path / "out")

    assert out.suffix == ".fna"
    assert out.read_text() == ">r1 desc one\nACGT\n>r2 desc two\nGGCC\n"


def test_reformat_renames_duplicate_header(tmp_path):
    fq = tmp_path / "reads.fastq"
    fq.write_text("@r1 a\nACGT\n+\nIIII\n@r1 b\nGGCC\n+\nIIII\n")

    out = reformat(fq, tmp_path / "out")

    headers = [l.split()[0] for l in out.read_text().splitlines() if l.startswith(">")]
    assert headers == [">r1", ">r1:2"]


@known_bug("headers without a description (e.g. '@read1') raise IndexError "
           "on line[1]", raises=IndexError)
def test_reformat_header_without_description(tmp_path):
    fq = tmp_path / "reads.fastq"
    fq.write_text("@r1\nACGT\n+\nIIII\n")

    out = reformat(fq, tmp_path / "out")

    assert out.read_text().startswith(">r1")


@known_bug("de-duplication only appends ':2', so a third copy collides again")
def test_reformat_three_duplicate_headers_are_unique(tmp_path):
    fq = tmp_path / "reads.fastq"
    fq.write_text("".join(f"@r1 x\nACGT\n+\nIIII\n" for _ in range(3)))

    out = reformat(fq, tmp_path / "out")

    headers = [l.split()[0] for l in out.read_text().splitlines() if l.startswith(">")]
    assert len(set(headers)) == 3


# ---------- N-repeat splitting ----------

def test_split_sequenceN_splits_and_records_lengths():
    seqs, stats = split_sequenceN("ctg1 some info", "ACGTNNNNGGCC")
    assert seqs == [">ctg1_1 some info", "ACGT", ">ctg1_2 some info", "GGCC"]
    assert stats == [4]


@known_bug("leading/trailing N runs create empty FASTA records")
def test_split_sequenceN_no_empty_records():
    seqs, _ = split_sequenceN("ctg1", "NNACGTNN")
    # every header must be followed by at least one sequence line
    for i, line in enumerate(seqs):
        if line.startswith(">"):
            assert i + 1 < len(seqs) and not seqs[i + 1].startswith(">")


def test_removeN_splits_contigs_with_N(tmp_path):
    fasta = tmp_path / "contigs.fna"
    fasta.write_text(">c1 desc\nACGTNNNNN\nGGCC\n>c2\nAAAATTTT\n")

    out, nstats = removeN(str(fasta), tmp_path / "out")

    text = Path(out).read_text()
    assert ">c1_1 desc\nACGT\n>c1_2 desc\nGGCC\n" in text
    assert ">c2\nAAAATTTT\n" in text
    assert nstats == {"c1 desc": [5]}


def test_removeN_returns_input_when_no_N(tmp_path):
    fasta = tmp_path / "contigs.fna"
    fasta.write_text(">c1\nACGT\n")

    out, nstats = removeN(str(fasta), tmp_path / "out")

    assert Path(out) == fasta
    assert nstats is None
