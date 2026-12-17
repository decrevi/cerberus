from pathlib import Path

from cerberus_x import cerberus_pipeline as pipeline


DB = {"KOFam_all_KEGG": Path("k"), "KOFam_all_FOAM": Path("k"), "COG": Path("c"),
      "MyKEGG": Path("m"), "Custom_FOAM": Path("f")}


def test_foam_twin():
    assert pipeline.foam_twin("KOFam_all_KEGG", DB) == "KOFam_all_FOAM"
    assert pipeline.foam_twin("COG", DB) is None
    assert pipeline.foam_twin("MyKEGG", DB) is None  # 'KEGG' in the name is not enough


def test_is_foam_twin():
    assert pipeline.is_foam_twin("KOFam_all_FOAM", DB)
    assert not pipeline.is_foam_twin("Custom_FOAM", DB)  # no KEGG twin, so search it
    assert not pipeline.is_foam_twin("COG", DB)


def test_sample_names_strip_prefix():
    assert pipeline.sample_names(["prodigal_A", "FragGeneScan_B", "prodigalgv_C", "Protein_D", "phanotate_E"]) == {
        "prodigal_A": "A", "FragGeneScan_B": "B", "prodigalgv_C": "C", "Protein_D": "D", "phanotate_E": "E"}


def test_sample_names_keep_full_key_on_collision():
    assert pipeline.sample_names(["prodigal_X", "FragGeneScan_X", "prodigal_Y"]) == {
        "prodigal_X": "prodigal_X", "FragGeneScan_X": "FragGeneScan_X", "prodigal_Y": "Y"}


def test_concat_files(tmp_path):
    parts = []
    for i, text in enumerate(["b1\n", "a1\na2\n"]):
        parts.append(tmp_path / f"part.{1 - i:05d}.tsv")
        parts[-1].write_text(text)
    out = pipeline.concat_files(parts, tmp_path / "sub" / "out.tsv")
    assert out.read_text() == "a1\na2\nb1\n"  # sorted by chunk name
    assert not out.with_suffix(".tmp").exists()


def test_split_grouped_hits(tmp_path):
    part = tmp_path / "part.tsv"
    part.write_text("p1\tQ1\t1e-5\n" "p2\tQ2\t1e-5\n" "p3\tQ3\t1e-5\n")
    outfiles = {s: tmp_path / s / "hits.tsv" for s in ("A", "B", "C")}
    pipeline.split_grouped_hits([part], {"p1": "A", "p2": "B", "p3": "A"}, outfiles)
    assert outfiles["A"].read_text() == "p1\tQ1\t1e-5\np3\tQ3\t1e-5\n"
    assert outfiles["B"].read_text() == "p2\tQ2\t1e-5\n"
    assert outfiles["C"].read_text() == ""  # sample without hits still gets a file


def test_largest_first(tmp_path):
    sizes = {"small": 10, "large": 1000, "medium": 100}
    files = {}
    for key, size in sizes.items():
        files[key] = tmp_path / f"{key}.faa"
        files[key].write_text("M" * size)
    assert list(pipeline.largest_first(files)) == ["large", "medium", "small"]
