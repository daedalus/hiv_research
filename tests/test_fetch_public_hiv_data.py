"""Network-free tests for the public HIV data fetchers in tools/."""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT / "tools") not in sys.path:
    sys.path.insert(0, str(ROOT / "tools"))

import fetch_hivdb as fh  # noqa: E402
import fetch_unaids as fu  # noqa: E402


class FakeResponse:
    """Minimal urlopen response: context manager with chunked read()."""

    def __init__(self, payload: bytes):
        self.payload = payload

    def read(self, size: int = -1) -> bytes:
        if size is None or size < 0:
            data, self.payload = self.payload, b""
            return data
        data, self.payload = self.payload[:size], self.payload[size:]
        return data

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def opener_for(payload: bytes):
    def opener(request, timeout=0):
        assert timeout > 0
        return FakeResponse(payload)
    return opener


PAGE_HTML = """
<a href="/public/documents/Estimates_2025_en.zip">old estimates</a>
<a href="/public/documents/GAM_2024_en.zip">gam</a>
<a href="/public/documents/Estimates_2026_en.zip">new estimates</a>
<a href="/public/documents/Estimates_2026_en.zip.sha256">checksum decoy</a>
<a href="/public/documents/NCPI_2023_en.zip">ncpi</a>
"""


def test_hivdb_url_names_class_and_filter():
    assert fh.dataset_url("PI") == fh.API + "?drug_class=PI&filtered=true"
    assert fh.dataset_url("NRTI", False) == fh.API + "?drug_class=NRTI&filtered=false"


def test_hivdb_names_keep_filtered_and_unfiltered_apart():
    assert fh.dataset_name("PI") != fh.dataset_name("PI", False)
    assert fh.dataset_name("PI").endswith("_filtered.tsv")
    assert fh.dataset_name("PI", False).endswith("_all.tsv")


def test_hivdb_dataset_header_is_required():
    assert fh.looks_like_dataset(b"SeqID\tFPV\tATV\n1\t2\t3\n")
    for payload in (b"", b'{"detail":"Not Found"}', b"<html>error</html>"):
        assert not fh.looks_like_dataset(payload)


def test_hivdb_fetch_writes_valid_payload(tmp_path):
    dest = tmp_path / "pi.tsv"
    fh.fetch("https://example.invalid/pi", str(dest),
             opener=opener_for(b"SeqID\tFPV\n1\t2\n"))
    assert dest.read_bytes() == b"SeqID\tFPV\n1\t2\n"


def test_hivdb_fetch_rejects_error_page_and_leaves_nothing(tmp_path):
    dest = tmp_path / "pi.tsv"
    with pytest.raises(SystemExit):
        fh.fetch("https://example.invalid/pi", str(dest),
                 opener=opener_for(b'{"error": "rate limited"}'))
    assert not dest.exists()
    assert list(tmp_path.iterdir()) == []


def test_unaids_parse_keeps_newest_year_per_dataset():
    links = fu.parse_dataset_links(PAGE_HTML)
    assert links["Estimates"] == (2026, "/public/documents/Estimates_2026_en.zip")
    assert links["GAM"][0] == 2024
    assert links["NCPI"][0] == 2023


def test_unaids_parse_is_order_independent():
    # falsification: newest link first must not change the choice
    reversed_html = "\n".join(reversed(PAGE_HTML.splitlines()))
    assert fu.parse_dataset_links(reversed_html) == fu.parse_dataset_links(PAGE_HTML)


def test_unaids_parse_ignores_non_download_links():
    html = ('<a href="/public/documents/readme.pdf">x</a>'
            '<a href="/other/Estimates_2026_en.zip">wrong path</a>')
    assert fu.parse_dataset_links(html) == {}


def test_unaids_select_maps_key_and_raises_clearly():
    links = {"Estimates": (2026, "/public/documents/Estimates_2026_en.zip")}
    year, url = fu.select_dataset(links, "estimates")
    assert year == 2026
    assert url == fu.BASE + "/public/documents/Estimates_2026_en.zip"
    with pytest.raises(SystemExit, match="available: Estimates"):
        fu.select_dataset(links, "gam")


def test_unaids_zip_magic():
    assert fu.is_zip(fu.ZIP_MAGIC + b"payload")
    assert not fu.is_zip(b"<!doctype html>")


def test_unaids_fetch_writes_zip(tmp_path):
    payload = fu.ZIP_MAGIC + b"payload"
    dest = tmp_path / "x.zip"
    fu.fetch("https://example.invalid/x.zip", str(dest), opener=opener_for(payload))
    assert dest.read_bytes() == payload


def test_unaids_fetch_rejects_html_and_leaves_nothing(tmp_path):
    dest = tmp_path / "Estimates_2026_en.zip"
    with pytest.raises(SystemExit):
        fu.fetch("https://example.invalid/x.zip", str(dest),
                 opener=opener_for(b"<html>403</html>"))
    assert not dest.exists()
    assert list(tmp_path.iterdir()) == []


def test_unaids_fetch_page_decodes():
    html = fu.fetch_page("https://example.invalid", opener=opener_for(b"<html>ok</html>"))
    assert html == "<html>ok</html>"
