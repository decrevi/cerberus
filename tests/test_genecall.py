import io
from types import SimpleNamespace

import pyrodigal
import pytest

from cerberus_x import cerberus_genecall

findORF_prod = cerberus_genecall.findORF_prod.func
CONFIG = {"REPLACE": False}


@pytest.fixture
def genome(data_dir):
    return data_dir / "five_genomes" / "RW1.fna"


def _faa_headers(faa):
    return [l for l in faa.read_text().splitlines() if l.startswith(">")]


def test_findORF_prod_meta(tmp_path, genome):
    faa = findORF_prod(genome, CONFIG, tmp_path / "orf", meta=True)

    headers = _faa_headers(faa)
    assert len(headers) > 50
    for ext in (".fna", ".gff", ".gbk"):
        assert faa.with_suffix(ext).stat().st_size > 0
    assert (tmp_path / "orf" / "complete").exists()


def test_findORF_prod_single_genome(tmp_path, genome):
    faa = findORF_prod(genome, CONFIG, tmp_path / "orf", meta=False)
    assert len(_faa_headers(faa)) > 50


def test_findORF_prod_resume(tmp_path, genome):
    out = tmp_path / "orf"
    out.mkdir()
    (out / "proteins.faa").write_text(">cached\nM\n")
    (out / "complete").touch()
    faa = findORF_prod(genome, CONFIG, out, meta=True)
    assert faa.read_text() == ">cached\nM\n"


def test_read_fasta(tmp_path):
    fasta = tmp_path / "x.fna"
    fasta.write_text(">c1 some description\nACGT\nGG\n>c2\nTTTT\n\n>c3\n")
    assert list(cerberus_genecall.read_fasta(fasta)) == [
        ("c1", "ACGTGG"), ("c2", "TTTT"), ("c3", ""),
    ]


def test_findORF_prod_single_genome_matches_pyrodigal(tmp_path, genome):
    """Output must equal pyrodigal trained on the parsed sequences
    (i.e. what `prodigal -p single` would do)."""
    records = list(cerberus_genecall.read_fasta(genome))
    finder = pyrodigal.GeneFinder(meta=False)
    finder.train(*(seq for _, seq in records))
    expected = io.StringIO()
    for seq_id, seq in records:
        finder.find_genes(seq).write_translations(expected, seq_id)

    faa = findORF_prod(genome, CONFIG, tmp_path / "orf", meta=False)

    assert faa.read_text() == expected.getvalue()


def test_findORF_prod_short_genome_falls_back_to_meta(tmp_path, genome, capsys):
    seq_id, seq = next(cerberus_genecall.read_fasta(genome))
    short = tmp_path / "short.fna"
    short.write_text(f">{seq_id}\n{seq[:15000]}\n")

    faa = findORF_prod(short, CONFIG, tmp_path / "orf", meta=False)

    assert "too short to train" in capsys.readouterr().out
    assert len(_faa_headers(faa)) > 0


def test_findORF_prod_trains_on_sequence_only(tmp_path, genome, monkeypatch):
    captured = []

    class FakeGenes:
        def __getattr__(self, name):  # write_translations, write_gff, ...
            return lambda *a, **k: None

    class FakeGeneFinder:
        def __init__(self, *a, **k):
            pass

        def train(self, *sequences, **k):
            captured.extend(sequences)
            return object()

        def find_genes(self, seq):
            return FakeGenes()

    monkeypatch.setattr(cerberus_genecall, "pyrodigal",
                        SimpleNamespace(GeneFinder=FakeGeneFinder))

    findORF_prod(genome, CONFIG, tmp_path / "orf", meta=False)

    training = "".join(s if isinstance(s, str) else s.decode() for s in captured)
    assert ">" not in training
    assert "\n" not in training
