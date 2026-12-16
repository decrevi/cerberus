import json
import re

from cerberus_x import cerberus_report, cerberus_visual

ROLLUP_HEADER = "L1\tL2\tL3\tID\tFunction\tEC\tCount\n"


def _rollup(tmp_path, rows):
    path = tmp_path / "rollup.tsv"
    path.write_text(ROLLUP_HEADER + "".join("\t".join(map(str, row)) + "\n" for row in rows))
    return path


def _child(node, name):
    return next(k for k in node["k"] if k["n"] == name)


def test_bar_tree_counts_per_branch(tmp_path):
    """A level name under two parents is counted separately in each branch."""
    tree = cerberus_visual.build_bar_tree(_rollup(tmp_path, [
        ("Metabolism", "Shared", "geneA", "K1", "func 1", "", 3),
        ("Metabolism", "Other", "geneB", "K2", "func 2", "", 1),
        ("Signaling", "Shared", "geneC", "K3", "func 3", "", 2),
    ]), "DB")
    assert tree["n"] == "DB" and tree["c"] == 6
    assert [k["n"] for k in tree["k"]] == ["Metabolism", "Signaling"]  # sorted by count
    assert _child(_child(tree, "Metabolism"), "Shared")["c"] == 3
    assert _child(_child(tree, "Signaling"), "Shared")["c"] == 2
    leaf = _child(_child(_child(tree, "Metabolism"), "Shared"), "geneA")["k"][0]
    assert leaf == {"n": "K1: func 1", "c": 3}  # leaves have no children list


def test_bar_tree_empty_levels(tmp_path):
    """Empty middle levels get a placeholder, trailing empty levels are skipped."""
    tree = cerberus_visual.build_bar_tree(_rollup(tmp_path, [
        ("Phage", "", "geneA", "K1", "func 1", "", 1),
        ("Phage", "", "", "K2", "", "", 1),
    ]), "DB")
    phage = _child(tree, "Phage")
    assert [k["n"] for k in phage["k"]] == ["(no L2)", "K2"]
    assert _child(_child(phage, "(no L2)"), "geneA")["k"][0]["n"] == "K1: func 1"


def test_graph_barcharts_skips_unreadable(tmp_path, capsys):
    good = _rollup(tmp_path, [("A", "B", "C", "K1", "f", "", 1)])
    trees = cerberus_visual.graphBarcharts.func({"good": good, "bad": tmp_path / "missing.tsv"})
    assert list(trees) == ["good"]
    assert "could not create bar charts for bad" in capsys.readouterr().out


def test_barchart_page(tmp_path):
    """One chart with the tree embedded as JSON, not one figure per level."""
    tree = cerberus_visual.build_bar_tree(_rollup(tmp_path, [
        ("Metabolism", "</script><b>", "geneA", "K1", "func 1", "", 2),
    ]), "DB")
    out = tmp_path / "barchart_DB.html"
    cerberus_report.write_barchart_html(out, tree, "prodigal_sample", "DB")
    html = out.read_text()
    assert html.count('id="barchart"') == 1
    assert "plotly-graph-div" not in html  # no pre-rendered figures
    assert cerberus_report.PLOTLY_SCRIPT in html
    data = re.search(r'<script id="bar-data" type="application/json">(.*?)</script>', html, re.S).group(1)
    assert json.loads(data) == tree  # '</script>' in a name can't end the data block early
    assert "for 'sample'" in html
