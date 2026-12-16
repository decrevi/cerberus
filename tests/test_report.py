import base64

from cerberus_x import cerberus_report


def test_stylesheet_loaded():
    assert cerberus_report.STYLESHEET.strip()


def test_write_plotly_js(tmp_path):
    """The report folder gets the plotly.js of the installed plotly package, once."""
    import plotly.offline
    js = cerberus_report.write_plotly_js(tmp_path)
    assert js == tmp_path / cerberus_report.PLOTLY_JS
    assert js.read_text() == plotly.offline.get_plotlyjs()
    js.write_text("kept")
    cerberus_report.write_plotly_js(tmp_path)
    assert js.read_text() == "kept"


def test_pages_load_plotly_from_report_folder():
    """Pages one folder below the report folder use its plotly.js, with the matching CDN version as fallback."""
    import plotly.offline
    assert f'src="../{cerberus_report.PLOTLY_JS}"' in cerberus_report.PLOTLY_SCRIPT
    assert f"plotly-{plotly.offline.get_plotlyjs_version()}.min.js" in cerberus_report.PLOTLY_SCRIPT
    assert cerberus_report.PLOTLY_SCRIPT in cerberus_report.htmlHeader


def test_icon_is_jpeg():
    assert base64.b64decode(cerberus_report.ICON)[:3] == b"\xff\xd8\xff"


# ---------- GFF / GTF / GenBank from the annotation summary ----------

SUMMARY_HEADER = "target\tproduct\tbest_hit\tHMM\tevalue\tscore\tEC\tgene\tORF_start\tORF_end\tORF_length-aa\thit_start\thit_end\thit_length-aa\n"


def test_write_datafiles_phanotate_style(tmp_path):
    """Phanotate GFF: phase '.', IDs 'ctg_CDS_[a..b]' while the proteins are 'ctg_CDS_a_b'."""
    (tmp_path / "ctg.fna").write_text(">ctg\n" + "ATG" * 40 + "\n")
    (tmp_path / "proteins.faa").write_text(">ctg_CDS_1_30\nMMMMMMMMM\n>ctg_CDS_40_90\nMMMMMMMMMMMMMMMM\n")
    (tmp_path / "proteins.gff").write_text(
        "##gff-version 3\n"
        "ctg\tNone\tCDS\t1\t30\t.\t+\t.\tID=ctg_CDS_[1..30];note=s;\n"
        "ctg\tNone\tCDS\t40\t90\t.\t-\t.\tID=ctg_CDS_[40..90];note=s;\n")
    summary = tmp_path / "summary.tsv"
    summary.write_text(SUMMARY_HEADER
        + "ctg_CDS_1_30\tAldolase, class II; test\tCOG0191\tCOG\t1e-50\t200.0\t4.1.2.13\t\t1\t30\t9\t1\t9\t9\n"
        + "ctg_CDS_40_90\tHypothetical\t\t\t\t\t\t\t40\t90\t16\t\t\t\n")
    out_gff, out_gbk = tmp_path / "out.gff", tmp_path / "out.gbk"

    cerberus_report.write_datafiles.func(tmp_path / "proteins.gff", tmp_path / "ctg.fna", tmp_path / "proteins.faa",
                                         summary, out_gff, out_gbk)

    features = [l.rstrip("\n").split("\t") for l in out_gff.read_text().split("##FASTA")[0].splitlines()
                if l and not l.startswith("#")]
    attrs = [dict(a.split("=", 1) for a in f[8].split(";")) for f in features]
    assert [a["ID"] for a in attrs] == ["ctg_CDS_1_30", "ctg_CDS_40_90"]
    assert attrs[0]["Name"] == "Aldolase%2C class II%3B test"  # GFF3 reserved characters escaped
    assert attrs[0]["Dbxref"] == "COG:COG0191" and attrs[0]["hit_length"] == "9"
    assert attrs[1]["Name"] == "Hypothetical" and "Dbxref" not in attrs[1]
    gtf = out_gff.with_suffix(".gtf").read_text()
    assert 'gene_id "ctg_CDS_1_30"; transcript_id "ctg_CDS_1_30"; product "Aldolase, class II; test";' in gtf
    gbk = out_gbk.read_text()
    assert "/codon_start=1" in gbk and "complement(40..90)" in gbk
    assert '/translation="MMMMMMMMM"' in gbk


def test_write_gff_summary(tmp_path):
    summary = tmp_path / "summary.tsv"
    summary.write_text(SUMMARY_HEADER + "ctg_1\tKinase\tK1\tKOFam_all_KEGG\t1e-9\t50\t\t\tN/A\tN/A\t10\t2\t9\t8\n")
    out = cerberus_report.write_gff_summary(summary, None, tmp_path / "out.gff")
    line = out.read_text().splitlines()[1].split("\t")
    attrs = dict(a.split("=", 1) for a in line[8].split(";"))
    assert (attrs["Dbxref"], attrs["hit_start"], attrs["hit_end"], attrs["hit_length"]) == ("KOFam_all_KEGG:K1", "2", "9", "8")
