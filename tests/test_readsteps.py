"""Read processing steps: trimming, decontamination, assembly stats.
External tools are replaced by `false` (always fails) to test error handling."""

from pathlib import Path

import json
import sys

import pytest

from cerberus_x import cerberus_decon, cerberus_genecall, cerberus_merge, cerberus_metastats, cerberus_qc, cerberus_trim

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
    assert cerberus_metastats.getReadStats.func(data_dir / "five_genomes" / "RW1.fna", _config(), tmp_path) == ""


def test_getReadStats_missing_tool(tmp_path, data_dir):
    assert cerberus_metastats.getReadStats.func(data_dir / "five_genomes" / "RW1.fna",
                                           _config(EXE_COUNT_ASSEMBLY=None), tmp_path) == ""


def test_getReadStats(tmp_path, data_dir):
    import shutil, sys
    venv_exe = Path(sys.executable).parent / "countAssembly.py"
    exe = shutil.which("countAssembly.py") or (str(venv_exe) if venv_exe.exists() else None)
    if not exe:
        import pytest
        pytest.skip("countAssembly.py (metaomestats) not installed")
    stats = cerberus_metastats.getReadStats.func(data_dir / "five_genomes" / "RW1.fna",
                                            _config(EXE_COUNT_ASSEMBLY=exe), tmp_path)
    assert "Total length of sequence:\t308429 bp" in stats


# ---------- external commands: paths with spaces reach the tool as single arguments ----------

FAKE_TOOL = f"""#!{sys.executable}
import json, os, sys
from pathlib import Path
args = sys.argv[1:]
with open(os.environ["FAKE_TOOL_LOG"], "a") as log:
    log.write(json.dumps(args) + "\\n")
if "-d" in args: # FLASH: write its outputs to -d, named after -o
    out = Path(args[args.index("-d") + 1])
    prefix = args[args.index("-o") + 1]
    (out / f"{{prefix}}.extendedFrags.fastq").write_text("@m\\nACGT\\n+\\nIIII\\n")
    (out / f"{{prefix}}.notCombined.fastq").write_text("@n\\nTTTT\\n+\\nIIII\\n")
"""


@pytest.fixture
def spaced(tmp_path, monkeypatch):
    """A folder with spaces in its name, and a fake tool in it that logs its arguments."""
    folder = tmp_path / "my data"
    folder.mkdir()
    tool = folder / "fake tool"
    tool.write_text(FAKE_TOOL)
    tool.chmod(0o755)
    log = tmp_path / "args.log"
    monkeypatch.setenv("FAKE_TOOL_LOG", str(log))
    def calls():
        return [json.loads(line) for line in log.read_text().splitlines()]
    return folder, str(tool), calls


def _reads(path):
    path.write_text("@r\nACGT\n+\nIIII\n")
    return path


def test_trimSingleRead_paths_with_spaces(spaced):
    folder, tool, calls = spaced
    reads = _reads(folder / "sample 1.fastq")
    out = cerberus_trim.trimSingleRead.func(["s1", reads], _config(EXE_FASTP=tool, ADAPTERS=str(folder / "my adapters.fna")),
                                            folder / "trim out")
    assert out == folder / "trim out" / "trimmed_s1.fastq"
    args = calls()[0]
    assert args[args.index("-i") + 1] == str(reads)
    assert args[args.index("-o") + 1] == str(out)
    assert args[args.index("--adapter_fasta") + 1] == str(folder / "my adapters.fna")
    assert args[args.index("-h") + 1] == str(folder / "trim out" / "fastp.s1.html")


def test_trimSingleRead_nanopore_paths_with_spaces(spaced):
    folder, tool, calls = spaced
    reads = _reads(folder / "sample 1.fastq")
    cerberus_trim.trimSingleRead.func(["s1", reads], _config(EXE_PORECHOP=tool, NANOPORE=True), folder / "trim out")
    args = calls()[0]
    assert args[args.index("-i") + 1] == str(reads)
    assert "--adapter_fasta" not in args


def test_trimPairedRead_paths_with_spaces(spaced):
    folder, tool, calls = spaced
    r1, r2 = _reads(folder / "s 1_R1.fastq"), _reads(folder / "s 1_R2.fastq")
    out = cerberus_trim.trimPairedRead(["s", [r1, r2]], _config(EXE_FASTP=tool), folder / "trim out")
    args = calls()[0]
    assert (args[args.index("-i") + 1], args[args.index("-I") + 1]) == (str(r1), str(r2))
    assert (args[args.index("-o") + 1], args[args.index("-O") + 1]) == tuple(map(str, out))


def test_checkQuality_paths_with_spaces(spaced):
    folder, tool, calls = spaced
    r1, r2 = _reads(folder / "s 1_R1.fastq"), _reads(folder / "s 1_R2.fastq")
    cerberus_qc.checkQuality.func(r1, tool, str(folder / "qc out"))
    cerberus_qc.checkQuality.func([r1, r2], tool, str(folder / "qc out"))
    assert calls() == [["-o", str(folder / "qc out"), str(r1)],
                       ["-o", str(folder / "qc out"), str(r1), str(r2)]]


def test_mergePairedEnd_paths_with_spaces(spaced):
    folder, tool, calls = spaced
    r1, r2 = _reads(folder / "s 1_R1.fastq"), _reads(folder / "s 1_R2.fastq")
    out = folder / "merge out"
    merged = cerberus_merge.mergePairedEnd([r1, r2], dict(REPLACE=False, EXE_FLASH=tool), out)
    assert merged == out / "s 1_merged.fastq"
    args = calls()[0]
    assert args[:2] == [str(r1), str(r2)] and args[args.index("-d") + 1] == str(out)
    # FLASH's outputs, combined in name order
    assert merged.read_text() == "@m\nACGT\n+\nIIII\n@n\nTTTT\n+\nIIII\n"
    # a rerun must not add the previous merged file to itself
    cerberus_merge.mergePairedEnd([r1, r2], dict(REPLACE=True, EXE_FLASH=tool), out)
    assert merged.read_text() == "@m\nACGT\n+\nIIII\n@n\nTTTT\n+\nIIII\n"


def test_findORF_fgs_paths_with_spaces(spaced):
    folder, tool, calls = spaced
    contig = folder / "my genome.fna"
    contig.write_text(">c\nATG\n")
    config = dict(REPLACE=False, ILLUMINA=False, NANOPORE=False, PACBIO=False, CPUS=2, EXE_FGS=tool)
    cerberus_genecall.findORF_fgs.func(contig, config, folder / "orf out")
    args = calls()[0]
    assert args[args.index("-s") + 1] == str(contig)
    assert args[args.index("-o") + 1] == str(folder / "orf out" / "proteins")


def test_getReadStats_paths_with_spaces(spaced):
    folder, tool, calls = spaced
    contig = folder / "my genome.fna"
    contig.write_text(">c\nATG\n")
    cerberus_metastats.getReadStats.func(contig, _config(EXE_COUNT_ASSEMBLY=tool), folder / "stats out")
    assert calls() == [["-f", str(contig), "-i", "100"]]
