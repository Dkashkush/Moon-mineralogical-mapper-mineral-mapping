import re

import numpy as np
import pytest

from lunacorder.archive import archive_urls
from lunacorder.calibration import detector_state
from lunacorder.expert import ExpertSystem
from lunacorder.identify import identify, resolve
from lunacorder.library import build_library, read_lunar_references
from lunacorder.m3 import M3Scene, fwhm_from_spacing, m3_global_wavelengths
from lunacorder.sites import APOLLO, PUBLISHED, PYROXENES, SITES, Site
from lunacorder.validate import (
    distance_km,
    false_alarm_rate,
    locate,
    site_summary,
    site_window,
    terrain_summary,
    threshold_sweep,
)
from synthetic import BANDS, absorbed, lab_spectra, write_scene

WL = m3_global_wavelengths()
GOOD = (WL >= 540) & (WL <= 2500)


@pytest.fixture(scope="module")
def resolved():
    lib = build_library(lab_spectra(), WL, fwhm_from_spacing(WL), required_range=(540, 2500))
    with pytest.warns(UserWarning):
        return resolve(ExpertSystem.builtin(), lib, WL, GOOD)


def test_distance_one_degree_of_latitude():
    assert distance_km(0, 0, 1, 0) == pytest.approx(2 * np.pi * 1737.4 / 360, rel=1e-6)
    assert distance_km(0, 179.9, 0, -179.9) == pytest.approx(distance_km(0, 0, 0, 0.2))


def test_apollo_sites_are_plausible():
    assert set(APOLLO) == {f"apollo{n}" for n in (11, 12, 14, 15, 16, 17)}
    for s in APOLLO.values():
        assert -10 < s.lat < 30 and -30 < s.lon < 35
        named = {*s.expect, *s.expect_any, *s.expect_absent, *([s.main_pyroxene] if s.main_pyroxene else [])}
        assert named <= {m.name for m in ExpertSystem.builtin().materials}
        assert not set(s.expect_absent) & {*s.expect, *s.expect_any}
        assert s.strips and all(detector_state(x) == "warm" and len(archive_urls(x)) == 6 for x in s.strips)


def test_published_places_name_their_source():
    known = {m.name for m in ExpertSystem.builtin().materials}
    assert not set(APOLLO) & set(PUBLISHED) and set(SITES) == {*APOLLO, *PUBLISHED}
    assert {m for s in PUBLISHED.values() for m in s.expect} == known - {"High-Ca pyroxene"}  # that one: Apollo 11, 17
    for s in PUBLISHED.values():
        assert s.source and set(s.expect) <= known and -180 <= s.lon <= 180
        assert s.strips and all(len(archive_urls(x)) == 6 for x in s.strips)
    assert not any(s.source for s in APOLLO.values())


def test_small_exposures_are_judged_by_pixel_count(resolved):
    pix = np.stack([absorbed(WL, BANDS["Olivine_SYN1_Fo90"], base=0.15)] * 9 + [absorbed(WL, [], base=0.15)] * 991)
    lat, lon = np.full((1, 1000), 10.0), np.full((1, 1000), 5.0)
    olivine = dict(name="x", lat=10.0, lon=5.0, setting="", expect=("Olivine",))
    res = identify(pix[None], resolved)
    checks = [site_summary(res, lon, lat, Site(**olivine, min_pixels=k))["checks"][0] for k in (None, 9, 10)]
    assert [c["pass"] for c in checks] == [False, True, False]  # 0.9 % of the area is not 5 %, but it is nine pixels
    assert checks[1]["pixels"] == 9
    far = Site(**{**olivine, "lat": 10.2}, radius_km=5.0)
    assert [site_summary(res, lon, lat, far, radius_km=r)["pixels"] for r in (None, 10)] == [0, 1000]


def test_locate_and_site_window(tmp_path):
    write_scene(tmp_path)
    scene = M3Scene.from_folder(tmp_path, "m3g20090607t025544_v01")
    lon, lat = scene.read_lonlat()
    target = Site("test", float(lat[25, 10]), float(lon[25, 10]), "synthetic")
    row, col, d = locate(scene, target.lat, target.lon, chunk=7)
    assert (row, col) == (25, 10) and d < 1e-6
    rows, info = site_window(scene, target, half_lines=5)
    assert rows == slice(20, 30) and info["row"] == 25
    with pytest.raises(ValueError, match="not covered"):
        site_window(scene, Site("far", -60, 100, "x"))


def test_false_alarm_rate_is_low_for_featureless_nulls(resolved):
    rng = np.random.default_rng(0)
    pix = np.array([absorbed(WL, BANDS[k], base=rng.uniform(0.1, 0.2)) + rng.normal(0, 0.002, len(WL))
                    for k in BANDS for _ in range(40)])
    rates = false_alarm_rate(pix[None], resolved, GOOD, n=200)
    assert max(rates.values()) < 0.02


def test_unclear_names_are_counted(resolved, tmp_path):
    """The report and the summary table say how many names have a runner-up that fits almost as well."""
    import csv

    from lunacorder.products import write_summary

    borderline, clear = (absorbed(WL, [(c, 110, 0.10), (2080, 210, 0.08)], base=0.15) for c in (961, 994))
    res = identify(np.stack([borderline, clear, absorbed(WL, [], base=0.15)])[None], resolved)
    assert res.group_margin[0, 0, 0] < 0.03 < res.group_margin[0, 0, 1]
    lon, lat = np.full((1, 3), 30.77), np.full((1, 3), 20.19)
    assert site_summary(res, lon, lat, APOLLO["apollo17"], radius_km=1)["percent_clear"] == pytest.approx(50.0)
    nothing = identify(absorbed(WL, [], base=0.15)[None, None], resolved)
    assert site_summary(nothing, lon[:, :1], lat[:, :1], APOLLO["apollo17"], radius_km=1)["percent_clear"] is None
    with open(write_summary(res, tmp_path / "s.csv")) as fh:
        rows = {r["material"]: r for r in csv.DictReader(fh)}
    named = [r for r in rows.values() if int(r["pixels_as_group_winner"])]
    assert sum(float(r["percent_name_clear"]) * int(r["pixels_as_group_winner"]) for r in named) == pytest.approx(100.0)
    assert rows["Olivine"]["percent_name_clear"] == ""


def test_threshold_sweep_agrees_with_the_map_at_the_limits_in_use():
    """Low-Ca pyroxene has a 2 um band of the same shape as spinel's, but must not be counted as spinel."""
    lib = build_library(read_lunar_references(), WL, fwhm_from_spacing(WL), required_range=(540, 2500))
    expert = ExpertSystem.builtin()
    r = resolve(expert, lib, WL, (WL >= 540) & (WL <= 2500))
    soil = absorbed(WL, [], base=0.15)
    res = identify(np.stack([(1 - f) * soil + f * s for s in lib.spectra for f in (0.1, 0.3, 1.0)])[None], r)
    spinel = res.material_names.index("Mg-spinel")
    looks_like_it = (res.fit[spinel] >= 0.95) & (res.depth[spinel] >= 0.03)
    assert (looks_like_it & ~res.detected[spinel]).any()  # the case this test is about
    for i, m in enumerate(expert.materials):
        sweep = threshold_sweep(res, m.name, m.min_depth, fits=(m.min_fit, 0.99))
        at_rule = next(q["percent"] for q in sweep if q["min_depth"] == m.min_depth and q["min_fit"] == m.min_fit)
        assert at_rule == pytest.approx(100 * res.detected[i].mean()) and at_rule > 0, m.name


def test_threshold_sweep_and_site_summary(resolved):
    pix = np.stack([absorbed(WL, BANDS["Augite_SYN3"], base=0.15), absorbed(WL, [], base=0.15)])
    res = identify(pix[None], resolved)
    sweep = threshold_sweep(res, "High-Ca pyroxene", rule_depth=0.055)
    assert sweep[0]["percent"] == pytest.approx(50.0)
    assert 0.055 in {r["min_depth"] for r in sweep}  # the rule in use is one of the rows
    lat = np.array([[20.19, 20.19]])
    lon = np.array([[30.77, 30.772]])
    summ = site_summary(res, lon, lat, APOLLO["apollo17"], radius_km=1)
    checks = {c["material"]: c for c in summ["checks"]}
    assert checks["High-Ca pyroxene"]["pass"] and checks["Mg-spinel"]["pass"]


def _pixels(resolved, *kinds):
    """One row of pixels, 100 of each kind (a BANDS name or None), all within ~1 km of Apollo 17."""
    rows = [absorbed(WL, BANDS[k] if k else [], base=0.15) for k in kinds for _ in range(100)]
    n = len(rows)
    return (identify(np.array(rows)[None], resolved),
            np.linspace(30.76, 30.78, n)[None], np.full((1, n), 20.1908))


def test_a_mineral_without_references_is_not_tested_rather_than_absent(resolved):
    """v0.1.2 reported PASS for "no spinel" although spinel had been skipped for lack of a reference."""
    res, lon, lat = _pixels(resolved, "Augite_SYN3")
    summ = site_summary(res, lon, lat, APOLLO["apollo17"], radius_km=5, untested=["Mg-spinel"])
    checks = {c["material"]: c for c in summ["checks"]}
    assert checks["Mg-spinel"]["pass"] is None and not checks["Mg-spinel"]["tested"]
    assert checks["Plagioclase"]["pass"] is True
    missing = Site("x", 20.1908, 30.77, "", expect=("Ilmenite",))  # not in the expert system at all
    assert site_summary(res, lon, lat, missing, radius_km=5)["checks"][0]["pass"] is None


def test_a_few_pixels_are_not_a_detection(resolved):
    res, lon, lat = _pixels(resolved, *["Augite_SYN3"] + [None] * 39)  # 2.5 % of the area
    check = site_summary(res, lon, lat, APOLLO["apollo17"], radius_km=5)["checks"][0]
    assert check["percent"] == pytest.approx(2.5) and check["pass"] is False
    assert site_summary(res, lon, lat, APOLLO["apollo17"], radius_km=5, min_present=2)["checks"][0]["pass"]


def test_either_pyroxene_and_main_pyroxene_checks(resolved):
    res, lon, lat = _pixels(resolved, "Enstatite_SYN2", "Enstatite_SYN2", "Augite_SYN3", None)
    either = Site("x", 20.1908, 30.77, "", expect_any=PYROXENES)
    check = site_summary(res, lon, lat, either, radius_km=5)["checks"][0]
    assert check["percent"] == pytest.approx(75.0) and check["pass"]
    for main, share, ok in (("Low-Ca pyroxene", 66.7, True), ("High-Ca pyroxene", 33.3, False)):
        check = site_summary(res, lon, lat, Site("x", 20.1908, 30.77, "", main_pyroxene=main), 5)["checks"][0]
        assert check["percent"] == pytest.approx(share, abs=0.1) and check["pass"] is ok


def test_plain_and_mountains_are_compared_by_elevation(resolved):
    res, _, _ = _pixels(resolved, "Augite_SYN3", "Enstatite_SYN2", None)
    height = np.repeat([-2600.0, -1200.0, -2000.0], 100)[None]  # valley floor, mountain, slope between them
    dist = np.concatenate([np.linspace(0, 4, 100), np.linspace(6, 12, 100), np.linspace(4, 6, 100)])[None]
    valid = np.ones((1, 300), bool)
    t = terrain_summary(res, height, dist, valid)
    assert t["site_elevation_m"] == pytest.approx(-2600)
    assert t["plain"]["pixels"] == 100 and t["plain"]["high_ca_share"] == pytest.approx(100)
    assert t["mountains"]["pixels"] == 100 and t["mountains"]["high_ca_share"] == pytest.approx(0)
    assert t["pass"] is True
    assert terrain_summary(res, np.zeros((1, 300)), dist, valid) is None  # no relief, nothing to compare

    # A tiny or empty difference must not count as a pass
    def verdict(plain_hcp, mountain_hcp, detected=100):
        kinds = [np.where(np.arange(100) < n, "Augite_SYN3", "Enstatite_SYN2") for n in (plain_hcp, mountain_hcp)]
        rows = [absorbed(WL, BANDS[k] if i < detected else [], base=0.15) for ks in kinds for i, k in enumerate(ks)]
        r = identify(np.array(rows)[None], resolved)
        return terrain_summary(r, height[:, :200], dist[:, :200], valid[:, :200])["pass"]

    assert verdict(80, 20) is True
    assert verdict(12, 0) is False
    assert verdict(100, 0, detected=3) is None


def test_elevation_is_read_in_metres(tmp_path):
    write_scene(tmp_path)  # synthetic LOC radius is 1737.4, i.e. in km
    scene = M3Scene.from_folder(tmp_path, "m3g20090607t025544_v01")
    np.testing.assert_allclose(scene.read_elevation(slice(0, 5)), 0.0, atol=0.1)


def test_validate_site_end_to_end(tmp_path, monkeypatch):
    import json

    from lunacorder import sites
    from lunacorder.pipeline import validate_site

    write_scene(tmp_path / "M3")
    scene = M3Scene.from_folder(tmp_path / "M3", "m3g20090607t025544_v01")
    lon, lat = scene.read_lonlat()
    # a fake site on the synthetic high-Ca pyroxene rows (20-29)
    here = dict(lat=float(lat[25, 10]), lon=float(lon[25, 10]), setting="test")
    monkeypatch.setitem(sites.SITES, "synthetic", Site("Synthetic HCP", **here, expect=("High-Ca pyroxene",),
                                                       expect_absent=("Mg-spinel",)))
    monkeypatch.setitem(sites.SITES, "paper", Site("Known olivine", **here, expect=("Olivine",), min_pixels=9,
                                                   radius_km=0.5, source="Someone et al. (2020)"))
    lib = build_library(lab_spectra(), WL, fwhm_from_spacing(WL), required_range=(540, 2500))
    with pytest.warns(UserWarning):
        report = validate_site(tmp_path / "M3", "m3g20090607t025544_v01", lib, "synthetic", tmp_path / "out",
                               half_lines=8, radius_km=0.5, ensemble=False)
    assert (tmp_path / "out" / "m3g20090607t025544_v01_synthetic_validation_map.png").stat().st_size > 10_000
    assert all(c["pass"] for c in report["near_site"]["checks"])
    assert max(report["false_alarm_rate"].values()) < 0.02
    text = (tmp_path / "out" / "m3g20090607t025544_v01_synthetic_validation.md").read_text(encoding="utf-8")
    assert "ground-truth correction: warm-detector factors" in text
    assert "> Positions may be off by 1-6 km" in text  # a June 2009 scene
    assert len(re.findall(r"\*\*\d+\.\d\*\*", text)) == len(report["threshold_sweep"])  # each rule in use is bold
    assert "| High-Ca pyroxene | present |" in text and "| Fe-bearing glass | not mapped |" in text
    json.loads((tmp_path / "out" / "m3g20090607t025544_v01_synthetic_validation.json").read_text(encoding="utf-8"))
    # a place known from a paper names its source, and a mineral that is not found fails
    with pytest.warns(UserWarning):
        report = validate_site(tmp_path / "M3", "m3g20090607t025544_v01", lib, "paper", tmp_path / "out",
                               half_lines=8, ensemble=False, figures=False)
    text = (tmp_path / "out" / "m3g20090607t025544_v01_paper_validation.md").read_text(encoding="utf-8")
    assert "## Against published detections" in text and "Source: Someone et al. (2020)." in text
    assert "9 pixels are enough" in text and [c["pass"] for c in report["near_site"]["checks"]] == [False]
    assert "| Olivine | present | 0 pixels (0.00 %) | FAIL |" in text
