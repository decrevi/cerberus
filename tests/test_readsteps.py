"""Read processing steps: trimming, decontamination, assembly stats.
External tools are replaced by `false` (always fails) to test error handling."""

from pathlib import Path

from cerberus_x import cerberus_decon, cerberus_metastats, cerberus_trim

FAIL = "false"  # coreutils: exits with status 1


def _config(**kw):
    config = dict(REPLACE=False, ADAPTERS="", NANOPORE=False, CPUS=1, QC_SEQ="",
                  EXE_FASTP=FAIL, EXE_PORECHOP=FAIL, EXE_BBDUK=FAIL, EXE_COUNT_ASSEMBLY=FAIL)
    config.update(kw)
    return config


def test_trimSingleRead_failure_falls_back_to_input(tmp_path, capsys):
    reads = tmp_path / "r.fastq"
    reads.write_text("@r\nACGT\n+\nIIII\n")
    out = cerberus_trim.trimSingleRead.func(["s1", reads], _config(), tmp_path / "trim")
    assert Path(out) == reads
    assert not (tmp_path / "trim" / "complete").exists()  # retried on resume
    assert "WARNING" in capsys.readouterr().out


def test_trimPairedRead_failure_falls_back_to_input(tmp_path):
    r1, r2 = tmp_path / "s_R1.fastq", tmp_path / "s_R2.fastq"
    for r in (r1, r2):
        r.write_text("@r\nACGT\n+\nIIII\n")
    out = cerberus_trim.trimPairedRead(["s", [r1, r2]], _config(), tmp_path / "trim")
    assert tuple(out) == (r1, r2)
    assert not (tmp_path / "trim" / "complete").exists()


def test_deconSingleReads_failure_falls_back_to_input(tmp_path):
    reads = tmp_path / "trimmed.fastq"
    reads.write_text("@r\nACGT\n+\nIIII\n")
    out = cerberus_decon.deconSingleReads.func(["s1", reads], _config(), tmp_path / "decon")
    assert Path(out) == reads
    assert not (tmp_path / "decon" / "complete").exists()


def test_getReadStats_failure_returns_empty(tmp_path, data_dir):
    assert cerberus_metastats.getReadStats(data_dir / "five_genomes" / "RW1.fna", _config(), tmp_path) == ""


def test_getReadStats_missing_tool(tmp_path, data_dir):
    assert cerberus_metastats.getReadStats(data_dir / "five_genomes" / "RW1.fna",
                                           _config(EXE_COUNT_ASSEMBLY=None), tmp_path) == ""


def test_getReadStats(tmp_path, data_dir):
    import shutil, sys
    venv_exe = Path(sys.executable).parent / "countAssembly.py"
    exe = shutil.which("countAssembly.py") or (str(venv_exe) if venv_exe.exists() else None)
    if not exe:
        import pytest
        pytest.skip("countAssembly.py (metaomestats) not installed")
    stats = cerberus_metastats.getReadStats(data_dir / "five_genomes" / "RW1.fna",
                                            _config(EXE_COUNT_ASSEMBLY=exe), tmp_path)
    assert "Total length of sequence:\t308429 bp" in stats
