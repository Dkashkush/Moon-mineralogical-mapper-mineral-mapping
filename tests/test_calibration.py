"""The M3 ground-truth correction: right factors, right period, applied once and recorded."""

import json

import numpy as np
import pytest

from lunacorder.calibration import detector_state, ground_truth_factors, ground_truth_table, scene_notes
from lunacorder.expert import ExpertSystem
from lunacorder.library import build_library
from lunacorder.m3 import fwhm_from_spacing, m3_global_wavelengths
from lunacorder.pipeline import map_scene
from synthetic import lab_spectra, write_scene

WL = m3_global_wavelengths()


def test_factor_table_matches_the_pds_files():
    t = ground_truth_table()
    assert all(len(v) == 85 for v in t.values())
    # values copied from M3G20111117_RFL_GRND_TRU_1.TAB (cold) and _2.TAB (warm)
    assert t["cold"][0] == t["warm"][0] == 0.998718739
    assert t["cold"].min() == 0.978180438 and t["warm"].min() == 0.971782792
    assert 900 < t["wavelength_nm"][t["cold"].argmin()] < 960
    assert 950 < t["wavelength_nm"][t["warm"].argmin()] < 990
    # the M3 team corrects nothing beyond ~1500 nm
    assert np.all(t["cold"][t["wavelength_nm"] > 1550] == 1.0)
    assert np.all(t["warm"][t["wavelength_nm"] > 1550] == 1.0)


@pytest.mark.parametrize("scene, state", [
    ("m3g20090607t025544_v01", "warm"),
    ("M3G20090107T011405_V01_RFL", "warm"),
    ("M3G20090203T080104", "cold"),
    ("M3G20090730T205153_V01", "cold"),
    ("M3G20090118T235959", "warm"), ("M3G20090119T000000", "cold"),  # either side of the first change
    ("M3G20090301T000000", None),  # between the two observing seasons
    ("m3t20090607t025544", "warm"),  # target mode has the same periods (but other factors)
    ("not a scene", None),
])
def test_detector_state_from_the_scene_date(scene, state):
    assert detector_state(scene) == state


@pytest.mark.parametrize("scene, cold, unsure_position", [
    ("M3G20090107T011405", False, False),
    ("M3G20090203T080104", True, False),
    ("M3G20090606T053022", False, True),  # both star trackers were lost by mid-May 2009
    ("M3G20090730T205153", True, True),
])
def test_scene_notes_warn_about_cold_strips_and_lost_star_trackers(scene, cold, unsure_position):
    notes = scene_notes(scene)
    assert any("Cold-detector strip" in n for n in notes) is cold
    assert any("star tracker" in n for n in notes) is unsure_position


def test_factors_are_only_for_global_mode():
    assert ground_truth_factors("warm", WL).shape == (85,)
    with pytest.raises(ValueError, match="global mode"):
        ground_truth_factors("warm", np.linspace(460, 2976, 256))
    with pytest.raises(ValueError, match="cold"):
        ground_truth_factors("tepid", WL)


@pytest.mark.parametrize("scene, choice, state", [
    ("m3g20090607t025544_v01", "auto", "warm"),
    ("m3g20090203t080104_v01", "auto", "cold"),
    ("m3g20090607t025544_v01", None, None),
    ("m3g20090607t025544_v01", "cold", "cold"),
])
def test_map_scene_applies_and_records_the_correction(tmp_path, scene, choice, state):
    write_scene(tmp_path / "M3", scene_id=scene, rows=12)
    lib = build_library(lab_spectra(), WL, fwhm_from_spacing(WL), required_range=(540, 2500))
    kwargs = dict(map_project=False, figures=False, ensemble=False, destripe=None)
    with pytest.warns(UserWarning):
        _, raw = map_scene(tmp_path / "M3", scene, lib, tmp_path / "raw", ground_truth=None, **kwargs)
        _, got = map_scene(tmp_path / "M3", scene, lib, tmp_path / "out", ground_truth=choice, **kwargs)
    ok = got["valid"]
    expected = ground_truth_table()[state] if state else np.ones(85)
    np.testing.assert_allclose(got["cube"][ok] / raw["cube"][ok], np.tile(expected, (ok.sum(), 1)), rtol=1e-6)
    assert got["ground_truth_correction"] == state
    run = json.loads((tmp_path / "out" / f"{scene}_run.json").read_text(encoding="utf-8"))
    assert run["ground_truth_correction"] == state and run["notes"] == scene_notes(scene)
    methods = (tmp_path / "out" / f"{scene}_methods.md").read_text(encoding="utf-8")
    assert (f"for {state}-detector periods" if state else "correction was not applied") in methods


def test_methods_text_says_how_the_winner_was_chosen(tmp_path):
    from lunacorder.methods_text import methods_paragraph

    lib = build_library(lab_spectra(), WL, fwhm_from_spacing(WL), required_range=(540, 2500))
    meta = {"bands_used_nm": [540.0, 2500.0], "scene": "x", "rows": [0, 1]}
    text = methods_paragraph(meta, ExpertSystem.builtin(), lib)
    assert "scene x (rows 0–1)." in text
    whole = methods_paragraph({**meta, "rows": [None, None]}, ExpertSystem.builtin(), lib)
    assert "scene x (the whole strip)." in whole
    assert "the detected material with the highest fit was assigned" in text
    assert "the 2 µm band of Low-Ca pyroxene and High-Ca pyroxene had to be present but did not affect" in text
    assert "left unclassified where the one that was not detected fitted better" in text
    only_low = methods_paragraph({**meta, "skipped_materials": {"High-Ca pyroxene": "no references"}},
                                 ExpertSystem.builtin(), lib)
    assert "left unclassified" not in only_low
