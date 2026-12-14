import hashlib
import re
import shutil

import pytest

from cerberus_x import cerberus_setup
from conftest import LIB, known_bug


@pytest.fixture
def offline(monkeypatch):
    """Make the databases.tsv download fail, recording the URL requested."""
    urls = []

    def fail(url, *a, **k):
        urls.append(url)
        raise OSError("offline")

    monkeypatch.setattr(cerberus_setup.url, "urlretrieve", fail)
    return urls


def _md5(data: bytes):
    return hashlib.md5(data).hexdigest()


def test_get_hash(tmp_path):
    f = tmp_path / "x.bin"
    f.write_bytes(b"cerberus" * 10000)
    assert cerberus_setup.get_hash(f) == _md5(b"cerberus" * 10000)


def test_list_db_with_md5_table(tmp_path, offline):
    (tmp_path / "COG.hmm.gz").write_bytes(b"hmm")
    (tmp_path / "COG.tsv").write_bytes(b"tsv")
    (tmp_path / "databases.tsv").write_text(
        "name\tfilename\turl\tmd5\n"
        f"COG\tCOG.tsv\thttp://x/1\t{_md5(b'tsv')}\n"
        f"COG\tCOG.hmm.gz\thttp://x/2\t{_md5(b'hmm')}\n"
        f"PFAM\tPFAM.hmm.gz\thttp://x/3\t{_md5(b'pfam')}\n"
    )

    downloaded, to_download, urls, _ = cerberus_setup.list_db(tmp_path)

    assert set(downloaded) == {"COG"}
    assert set(to_download) == {"PFAM"}
    assert urls["PFAM"] == {"PFAM.hmm.gz": "http://x/3"}


def test_list_db_flags_outdated_file(tmp_path, offline):
    (tmp_path / "COG.hmm.gz").write_bytes(b"old")
    (tmp_path / "databases.tsv").write_text(
        "name\tfilename\turl\tmd5\n"
        f"COG\tCOG.hmm.gz\thttp://x/2\t{_md5(b'new')}\n"
    )
    downloaded, to_download, _, _ = cerberus_setup.list_db(tmp_path)
    assert "COG" in to_download


def test_list_db_offline_without_table(tmp_path, offline):
    assert cerberus_setup.list_db(tmp_path) == ({}, {}, {}, {})


def test_list_db_url(tmp_path, offline):
    cerberus_setup.list_db(tmp_path)
    assert offline == ["https://raw.githubusercontent.com/raw-lab/cerberus/main/lib/DB/databases.tsv"]


def test_bundled_databases_tsv_has_md5_column():
    """list_db compares the 4th column against file md5s, so it must be one."""
    lines = (LIB / "DB" / "databases.tsv").read_text().splitlines()
    assert lines[0].split("\t") == ["name", "filename", "url", "md5"]
    for line in lines[1:]:
        name, filename, urlpath, md5 = line.split("\t")
        assert re.fullmatch(r"[0-9a-f]{32}", md5), line
        assert urlpath.startswith("https://")


def test_list_db_bundled_table_recognises_installed_db(tmp_path, offline):
    shutil.copy(LIB / "DB" / "databases.tsv", tmp_path / "databases.tsv")
    md5 = dict(l.split("\t")[1::2] for l in (tmp_path / "databases.tsv").read_text().splitlines()[1:])
    # Fake files whose md5 we then write into the table, as a real download would match.
    table = (tmp_path / "databases.tsv").read_text()
    for fname in ("COG.hmm.gz", "COG.tsv"):
        (tmp_path / fname).write_bytes(fname.encode())
        table = table.replace(md5[fname], _md5(fname.encode()))
    (tmp_path / "databases.tsv").write_text(table)

    downloaded, to_download, _, _ = cerberus_setup.list_db(tmp_path)

    assert "COG" in downloaded
    assert "COG" not in to_download


@known_bug("FGS() ignores its pathFGS argument and always extracts into the "
           "package directory")
def test_FGS_uses_given_path(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(cerberus_setup.subprocess, "run",
                        lambda *a, **k: calls.append(k))
    cerberus_setup.FGS(tmp_path)
    assert calls and str(calls[0]["cwd"]) == str(tmp_path)


@known_bug("remove() deletes 'FragGeneScanRS' but the tarball extracts "
           "'FragGeneScanRs' (case differs), so the binary is never removed")
def test_remove_deletes_fgs_binary(tmp_path):
    db = tmp_path / "db"
    fgs = tmp_path / "fgs"
    db.mkdir()
    fgs.mkdir()
    (fgs / "FragGeneScanRs").write_bytes(b"bin")

    cerberus_setup.remove(db, fgs)

    assert not db.exists()
    assert not (fgs / "FragGeneScanRs").exists()
