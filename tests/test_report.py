import base64

from cerberus_x import cerberus_report


def test_stylesheet_loaded():
    assert cerberus_report.STYLESHEET.strip()


def test_plotly_bundle_exists():
    assert cerberus_report.PLOTLY.exists()


def test_icon_is_jpeg():
    assert base64.b64decode(cerberus_report.ICON)[:3] == b"\xff\xd8\xff"
