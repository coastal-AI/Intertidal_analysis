"""Overpass times: the corrections file, the far-UTM filter and the catalogue page limit."""
import json

import pandas as pd
import pytest

from pyintertidal import overpass as ov


def write(path, obj):
    with open(path, "w", encoding="utf-8") as handle:
        json.dump(obj, handle)


def test_the_corrections_file_holds_urdaibai_and_its_provenance():
    with open(ov.CORRECTIONS, encoding="utf-8") as handle:
        table = json.load(handle)
    fix = table["products_urdaibai_10m/overpass_times.json"]["2019-02-16"]
    assert fix["was"] == "2019-02-16T22:26:01" and fix["time"] == "2019-02-16T11:11:29"
    assert "T30TWP" in fix["source"] and "T01MAV" in fix["source"]


def test_load_overpass_corrects_only_the_listed_file(tmp_path):
    site = tmp_path / "products_urdaibai_10m"
    site.mkdir()
    write(site / "overpass_times.json", {"2019-02-11": "2019-02-11T11:06:31", "2019-02-16": "2019-02-16T22:26:01"})
    times, changed = ov.load_overpass(str(site / "overpass_times.json"))
    assert times["2019-02-16"] == pd.Timestamp("2019-02-16T11:11:29")
    assert times["2019-02-11"] == pd.Timestamp("2019-02-11T11:06:31")
    assert changed == {"2019-02-16": (pd.Timestamp("2019-02-16T22:26:01"), pd.Timestamp("2019-02-16T11:11:29"))}
    other = tmp_path / "products_foz_10m"
    other.mkdir()
    write(other / "overpass_times.json", {"2019-02-16": "2019-02-16T22:26:01"})
    times, changed = ov.load_overpass(str(other / "overpass_times.json"))
    assert changed == {} and times["2019-02-16"] == pd.Timestamp("2019-02-16T22:26:01")


def test_a_correction_refuses_a_file_that_changed(tmp_path):
    site = tmp_path / "products_urdaibai_10m"
    site.mkdir()
    write(site / "overpass_times.json", {"2019-02-16": "2019-02-16T10:00:00"})
    with pytest.raises(ValueError, match="expects"):
        ov.load_overpass(str(site / "overpass_times.json"))


def test_far_tiles_are_recognised():
    assert ov.utm_zone(-2.7) == 30 and ov.utm_zone(-7.1) == 29 and ov.utm_zone(179.9) == 60
    assert ov._tile_zone("S2A_MSIL2A_20190216T222601_N0500_R072_T01MAV_20221128T090754") == 1
    assert ov._tile_zone("S2B_MSIL2A_20190216T111129_N0500_R137_T30TWP_20221129T174552") == 30
    assert ov._tile_zone("no tile here") is None


class FakeSession:
    """Pages of one product each, always with a next link (an endless catalogue)."""

    def __init__(self):
        self.bodies = []

    def post(self, url, json=None, timeout=None):
        self.bodies.append(json)
        page = len(self.bodies)
        title = f"S2A_MSIL2A_2024{1 + page % 12:02d}{1 + page % 28:02d}T110421_N0510_R137_T30TWP_X"

        class Response:
            def raise_for_status(self):
                pass

            def json(self):
                return {"features": [{"properties": {"title": title}}],
                        "links": [{"rel": "next", "href": "https://next", "body": {"token": page}}]}
        return Response()

    def close(self):
        pass


def test_a_search_that_hits_the_page_limit_raises(monkeypatch):
    session = FakeSession()
    monkeypatch.setattr(ov, "_session_with_retries", lambda: session)
    with pytest.raises(RuntimeError, match="shorter period"):
        ov.get_overpass_times({"west": -4, "south": 43, "east": -3.9, "north": 43.1}, ("2024-01-01", "2024-12-31"))
    assert len(session.bodies) == ov.MAX_PAGES and "collections" in session.bodies[0]
