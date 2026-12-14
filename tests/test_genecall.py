from types import SimpleNamespace

import pytest

from cerberus_x import cerberus_genecall
from conftest import known_bug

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


@known_bug("single-genome training is given the raw FASTA text "
           "(open(contig).read()), so headers and newlines are trained on as "
           "sequence; each newline shifts the reading frame")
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
