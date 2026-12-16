"""End-to-end tests: run bin/cerberus.py (with the HydraMPP scheduler) on small inputs.

A tiny custom HMM database ("TestDB") is built from
  * the 11 bundled COG proteins (data/COG_pc_Top10.faa), named COG1, COG4, ...
  * 5 RW1 genes predicted by pyrodigal, named RW1_g1..RW1_g5
so both --protein and --prodigal runs are guaranteed to find hits, without
needing any downloaded database.

Run only these with:  pytest -m e2e
Skip them with:       pytest -m "not e2e"
"""

import subprocess
import sys

import pandas as pd
import pyhmmer
import pyrodigal
import pytest

from cerberus_runner import REPO
from cerberus_x.cerberus_genecall import read_fasta

pytestmark = pytest.mark.e2e

RUNNER = REPO / "tests" / "cerberus_runner.py"
COG_FAA = REPO / "data" / "COG_pc_Top10.faa"
RW1_FNA = REPO / "data" / "five_genomes" / "RW1.fna"
COG_IDS = ["COG1", "COG4", "COG5", "COG6", "COG10", "COG22", "COG27", "COG191", "COG201", "COG210", "COG247"]


# ---------- fixtures ----------

def _build_hmm(alphabet, builder, background, name, protein):
    seq = pyhmmer.easel.TextSequence(name=name, sequence=protein).digitize(alphabet)
    hmm, _, _ = builder.build(seq, background)
    hmm.name = name
    return hmm


@pytest.fixture(scope="session")
def test_db(tmp_path_factory):
    """TestDB.hmm + TestDB.tsv (columns like the real lookup tables)."""
    db = tmp_path_factory.mktemp("testdb")
    alphabet = pyhmmer.easel.Alphabet.amino()
    builder = pyhmmer.plan7.Builder(alphabet)
    background = pyhmmer.plan7.Background(alphabet)

    hmms, rows = [], []
    for seq_id, protein in read_fasta(COG_FAA):
        hmms.append(_build_hmm(alphabet, builder, background, seq_id, protein))
        rows.append(f"Metabolism\tCOG test\t{seq_id}\t{seq_id} test function\t")

    records = list(read_fasta(RW1_FNA))
    finder = pyrodigal.GeneFinder(meta=False)
    finder.train(*(s for _, s in records))
    genes = finder.find_genes(records[0][1])
    for i, gene in enumerate(list(genes)[10:60:10], 1):  # 5 genes spread along RW1
        name = f"RW1_g{i}"
        hmms.append(_build_hmm(alphabet, builder, background, name, gene.translate().rstrip("*")))
        rows.append(f"Phage\t\t{name}\tRW1 test function {i}\t")  # empty L2 on purpose

    with open(db / "TestDB.hmm", "wb") as fh:
        for hmm in hmms:
            hmm.write(fh)
    (db / "TestDB.tsv").write_text("L1\tL2\tID\tFunction\tEC\n" + "\n".join(rows) + "\n")
    return db / "TestDB.hmm"


def run_cerberus(cwd, *args, test_db, cpus=2, timeout=600):
    """Run the CLI from `cwd` (HydraMPP writes tmp-hydra/ to the CWD)."""
    cmd = [sys.executable, str(RUNNER), *map(str, args),
           "--hmm", str(test_db), "--db-path", str(cwd / "db"), "--cpus", str(cpus)]
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)
    return proc


def assert_ok(proc):
    assert proc.returncode == 0, f"exit {proc.returncode}\n--- stdout ---\n{proc.stdout[-4000:]}\n--- stderr ---\n{proc.stderr[-4000:]}"


@pytest.fixture(scope="session")
def protein_run(tmp_path_factory, test_db):
    cwd = tmp_path_factory.mktemp("protein_run")
    proc = run_cerberus(cwd, "--protein", COG_FAA, "--dir-out", cwd / "out", test_db=test_db)
    return proc, cwd / "out"


@pytest.fixture(scope="session")
def prodigal_run(tmp_path_factory, test_db):
    cwd = tmp_path_factory.mktemp("prodigal_run")
    proc = run_cerberus(cwd, "--prodigal", RW1_FNA, "--dir-out", cwd / "out", test_db=test_db)
    return proc, cwd / "out"


def _summary(out, key):
    path = out / "final" / f"annotations-{key}" / "final_annotation_summary.tsv"
    return pd.read_csv(path, sep="\t", dtype=str).fillna("")


# ---------- --protein ----------

def test_protein_run_succeeds(protein_run):
    assert_ok(protein_run[0])


def test_protein_run_annotates_each_protein_with_its_own_hmm(protein_run):
    _, out = protein_run
    df = _summary(out, "Protein_COG_pc_Top10")
    best = dict(zip(df.target, df.best_hit))
    assert best == {cog: cog for cog in COG_IDS}
    assert set(df.HMM) == {"TestDB"}


def test_protein_run_final_outputs(protein_run):
    _, out = protein_run
    final = out / "final"
    assert (final / "fasta" / "Protein_COG_pc_Top10.faa").exists()
    assert (final / "top-5" / "Protein_COG_pc_Top10-top_5-TestDB.tsv").exists()
    assert (final / "rollup" / "rollup_Protein_COG_pc_Top10-TestDB.tsv").exists()
    counts = pd.read_csv(final / "counts" / "counts_TestDB.tsv", sep="\t")
    assert list(counts.columns) == ["ID", "COG_pc_Top10"]
    assert dict(zip(counts.ID, counts.COG_pc_Top10)) == {cog: 1 for cog in COG_IDS}


def test_protein_run_html_report(protein_run):
    _, out = protein_run
    report = out / "step_10-visualizeData"
    assert (report / "combined" / "stats.html").exists()
    assert (report / "Protein_COG_pc_Top10" / "sunburst_TestDB.html").exists()
    tree = (report / "Protein_COG_pc_Top10" / "sunburst-tree_TestDB.html").read_text()
    assert all(cog in tree for cog in COG_IDS)


# ---------- --prodigal ----------

def test_prodigal_run_succeeds(prodigal_run):
    assert_ok(prodigal_run[0])


def test_prodigal_run_finds_rw1_genes(prodigal_run):
    _, out = prodigal_run
    df = _summary(out, "prodigal_RW1")
    hits = set(df.best_hit) - {""}
    assert {f"RW1_g{i}" for i in range(1, 6)} <= hits
    assert (df["product"] == "Hypothetical").sum() > 200  # most RW1 genes are not in TestDB


def test_prodigal_run_metastats_without_remove_n(prodigal_run):
    _, out = prodigal_run
    if not (out / "step_06-metaomeQC" / "prodigal_RW1" / "read-stats.txt").exists():
        pytest.skip("countAssembly.py (metaomestats) not found by Cerberus")
    stats = (out / "step_10-visualizeData" / "prodigal_RW1" / "fasta_stats.txt").read_text()
    assert "Total length of sequence:\t308429 bp" in stats
    combined = pd.read_csv(out / "step_10-visualizeData" / "combined" / "stats.tsv", sep="\t", index_col=0)
    assert "N50" in combined.index


def test_prodigal_run_gff(prodigal_run):
    _, out = prodigal_run
    gff = (out / "final" / "gff" / "prodigal_RW1.gff").read_text()
    assert "RW1 test function 1" in gff


# ---------- known orchestration bugs ----------



def _random_proteins(path, n=5, seed=1):
    import random
    rng = random.Random(seed)
    path.write_text("".join(
        f">rand{i}\n{''.join(rng.choice('ACDEFGHIKLMNPQRSTVWY') for _ in range(200))}\n" for i in range(n)
    ))
    return path


def _rw1_proteins(path):
    records = list(read_fasta(RW1_FNA))
    finder = pyrodigal.GeneFinder(meta=False)
    finder.train(*(s for _, s in records))
    with open(path, "w") as fh:
        for seq_id, seq in records:
            finder.find_genes(seq).write_translations(fh, seq_id)
    return path


def test_fewer_than_four_cpus(tmp_path, test_db):
    proc = run_cerberus(tmp_path, "--protein", COG_FAA, "--dir-out", tmp_path / "out",
                        test_db=test_db, cpus=2)
    assert_ok(proc)


def test_chunker(tmp_path, test_db):
    # --chunker is in MB: pad the COG proteins with random decoys to get several chunks
    faa = tmp_path / "big.faa"
    _random_proteins(tmp_path / "rand.faa", n=12000)
    faa.write_text(COG_FAA.read_text() + (tmp_path / "rand.faa").read_text())
    proc = run_cerberus(tmp_path, "--protein", faa, "--chunker", "1",
                        "--dir-out", tmp_path / "out", test_db=test_db)
    assert_ok(proc)
    chunks = list((tmp_path / "out" / "chunks" / "Protein_big").iterdir())
    assert len(chunks) >= 2
    df = _summary(tmp_path / "out", "Protein_big")
    assert len(df) == 12000 + len(COG_IDS)
    hits = df[df.best_hit != ""]
    assert dict(zip(hits.target, hits.best_hit)) == {cog: cog for cog in COG_IDS}


def test_grouped(tmp_path, test_db):
    rand = _random_proteins(tmp_path / "rand.faa")
    proc = run_cerberus(tmp_path, "--protein", COG_FAA, rand, "--grouped",
                        "--dir-out", tmp_path / "out", test_db=test_db)
    assert_ok(proc)
    assert set(_summary(tmp_path / "out", "Protein_COG_pc_Top10").best_hit) == set(COG_IDS)
    assert set(_summary(tmp_path / "out", "Protein_rand")["product"]) == {"Hypothetical"}


def test_grouped_with_gene_calling(tmp_path, test_db):
    """FASTA samples pass through formatting before gene calling; each must be counted once."""
    proc = run_cerberus(tmp_path, "--prodigal", RW1_FNA, "--protein", COG_FAA, "--grouped",
                        "--dir-out", tmp_path / "out", test_db=test_db)
    assert_ok(proc)
    assert {f"RW1_g{i}" for i in range(1, 6)} <= set(_summary(tmp_path / "out", "prodigal_RW1").best_hit)
    assert set(_summary(tmp_path / "out", "Protein_COG_pc_Top10").best_hit) == set(COG_IDS)


def test_output_dir_containing_kegg(tmp_path, test_db):
    out = tmp_path / "results-KEGG"
    proc = run_cerberus(tmp_path, "--protein", COG_FAA, "--dir-out", out, test_db=test_db)
    assert_ok(proc)
    assert set(_summary(out, "Protein_COG_pc_Top10").best_hit) == set(COG_IDS)


def test_merged_counts_keep_samples_with_same_basename(tmp_path, test_db):
    faa = _rw1_proteins(tmp_path / "RW1.faa")
    proc = run_cerberus(tmp_path, "--protein", faa, "--prodigal", RW1_FNA,
                        "--dir-out", tmp_path / "out", test_db=test_db)
    assert_ok(proc)
    counts = pd.read_csv(tmp_path / "out" / "final" / "counts" / "counts_TestDB.tsv", sep="\t")
    assert len(counts.columns) == 3  # ID + one column per sample


def test_sample_without_hits(tmp_path, test_db):
    rand = _random_proteins(tmp_path / "rand.faa")
    proc = run_cerberus(tmp_path, "--protein", COG_FAA, rand,
                        "--dir-out", tmp_path / "out", test_db=test_db)
    assert_ok(proc)
    for top5 in (tmp_path / "out" / "final" / "top-5").glob("Protein_rand-*"):
        assert len(top5.read_text().splitlines()) == 1, f"{top5.name} has hits"  # header only
    assert set(_summary(tmp_path / "out", "Protein_rand")["product"]) == {"Hypothetical"}


def test_prodigal_final_fasta(prodigal_run):
    _, out = prodigal_run
    fasta = out / "final" / "fasta"
    assert (fasta / "prodigal_RW1.fna").read_text() == RW1_FNA.read_text()
    assert (fasta / "prodigal_RW1.ffn").stat().st_size > 0


def test_barcharts_written(protein_run):
    _, out = protein_run
    html = (out / "step_10-visualizeData" / "Protein_COG_pc_Top10" / "barchart_TestDB.html").read_text()
    assert html.count('id="barchart"') == 1
    assert all(cog in html for cog in COG_IDS)  # every annotated COG is in the drill-down data
    assert (out / "step_10-visualizeData" / "plotly.min.js").exists()
    sunburst = (out / "step_10-visualizeData" / "Protein_COG_pc_Top10" / "sunburst_TestDB.html").read_text()
    assert 'src="../plotly.min.js"' in sunburst
    assert sunburst.count('src="https://cdn.plot.ly') == 1  # only the fallback, no CDN script tag per figure


# ---------- --hmmer-tsv ----------

def _domtblout(test_db, faa, out):
    """hmmsearch --domtblout of TestDB against a protein file, written by pyhmmer."""
    alphabet = pyhmmer.easel.Alphabet.amino()
    with pyhmmer.plan7.HMMFile(test_db) as hmms, \
         pyhmmer.easel.SequenceFile(faa, digital=True, alphabet=alphabet) as seqs:
        targets = seqs.read_block()
        with open(out, "wb") as fh:
            for i, hits in enumerate(pyhmmer.hmmer.hmmsearch(hmms, targets, cpus=1)):
                hits.write(fh, format="domains", header=(i == 0))
    return out


@pytest.mark.parametrize("with_proteins", [True, False])
def test_hmmer_tsv(tmp_path, test_db, with_proteins):
    tbl = _domtblout(test_db, COG_FAA, tmp_path / "cogs.domtblout")
    if with_proteins:
        (tmp_path / "cogs.faa").write_text(COG_FAA.read_text())
    proc = run_cerberus(tmp_path, "--hmmer-tsv", tbl, "--dir-out", tmp_path / "out", test_db=test_db)
    assert_ok(proc)

    df = _summary(tmp_path / "out", "HMMER_cogs")
    assert dict(zip(df.target, df.best_hit)) == {cog: cog for cog in COG_IDS}
    counts = pd.read_csv(tmp_path / "out" / "final" / "counts" / "counts_TestDB.tsv", sep="\t")
    assert list(counts.columns) == ["ID", "cogs"]
    annotated_faa = tmp_path / "out" / "final" / "fasta" / "HMMER_cogs.faa"
    if with_proteins:
        assert annotated_faa.read_text().count(">") == len(COG_IDS)
        assert df["ORF_length-aa"].astype(int).min() > 0
    else:
        assert not annotated_faa.exists()
