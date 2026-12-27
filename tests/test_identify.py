import csv
import json
from pathlib import Path
from types import SimpleNamespace
from xml.etree import ElementTree

import numpy as np
import pytest

from lunacorder.expert import ExpertSystem
from lunacorder.identify import _Feature, fit_feature, identify, resolve, rival_materials
from lunacorder.library import build_library, read_lunar_references
from lunacorder.m3 import fwhm_from_spacing, m3_global_wavelengths
from synthetic import BANDS, absorbed, lab_spectra, scene_truth, write_scene

WL = m3_global_wavelengths()
GOOD = (WL >= 540) & (WL <= 2500)


@pytest.fixture(scope="module")
def library():
    return build_library(lab_spectra(), WL, fwhm_from_spacing(WL), required_range=(540, 2500))


@pytest.fixture(scope="module")
def resolved(library):
    with pytest.warns(UserWarning, match="Fe-bearing glass"):
        return resolve(ExpertSystem.builtin(), library, WL, GOOD)


def test_builtin_expert_loads():
    ex = ExpertSystem.builtin()
    assert {m.name for m in ex.materials} >= {"Olivine", "Low-Ca pyroxene", "High-Ca pyroxene",
                                              "Plagioclase", "Mg-spinel"}


def test_resolve_skips_materials_without_references(resolved):
    assert "Fe-bearing glass" in resolved.skipped
    assert len(resolved.references) == len(BANDS)


def test_library_on_wrong_grid_is_rejected(library):
    with pytest.raises(ValueError, match="do not match"):
        resolve(ExpertSystem.builtin(), library, WL + 15.0, GOOD)


def test_fitted_depth_recovers_diluted_band(library, resolved):
    """A reference mixed 50:50 with a featureless spectrum should fit with ~half the band depth."""
    ref_i = library.find("^Enstatite")[0]
    ref = library.spectra[ref_i].astype(float)
    flat = absorbed(WL, [], base=0.25)
    mixed = 0.5 * ref + 0.5 * flat
    res = identify(np.stack([ref, mixed])[None], resolved)
    mi = [m.name for m in resolved.expert.materials].index("Low-Ca pyroxene")
    d_pure, d_mix = res.depth[mi, 0]
    assert res.fit[mi, 0, 0] > 0.99
    assert 0.4 < d_mix / d_pure < 0.6


def test_each_pure_material_is_identified(library, resolved):
    expected = {"Olivine_SYN1_Fo90": "Olivine", "Enstatite_SYN2": "Low-Ca pyroxene",
                "Augite_SYN3": "High-Ca pyroxene", "Anorthite_SYN4": "Plagioclase",
                "Spinel_SYN5": "Mg-spinel"}
    names = [m.name for m in resolved.expert.materials]
    cube = library.spectra[None].astype(float)
    res = identify(cube, resolved)
    for j, lib_name in enumerate(library.names):
        winner = res.group_class[0, 0, j]
        assert winner > 0, f"{lib_name} not detected"
        assert names[winner - 1] == expected[lib_name]


def test_featureless_and_missing_pixels_are_unclassified(resolved):
    flat = absorbed(WL, [], base=0.2)
    missing = np.full_like(flat, np.nan)
    res = identify(np.stack([flat, missing])[None], resolved)
    assert (res.group_class == 0).all()
    assert (res.fit_depth == 0).all()


def test_end_to_end_scene(tmp_path, library):
    from lunacorder.pipeline import map_scene

    folder = tmp_path / "M3_Project"
    _, truth, _ = write_scene(folder, noise=0.001)
    library.save(tmp_path / "lib.npz")
    with pytest.warns(UserWarning):
        result, extras = map_scene(folder, "m3g20090607t025544_v01", tmp_path / "lib.npz",
                                   tmp_path / "out", figures=True)

    material_names = result.material_names
    expected = {1: "Olivine", 2: "Low-Ca pyroxene", 3: "High-Ca pyroxene", 4: "Plagioclase", 5: "Mg-spinel"}
    cls = result.group_class[0]
    valid = extras["valid"]
    # The top rows have grazing incidence (88 deg) and must be masked
    assert not valid[:3].any()
    assert not valid[:, -4:].any()  # fill columns
    for k, name in expected.items():
        region = (truth == k) & valid
        predicted = np.array([material_names[c - 1] if c else "none" for c in cls[region]])
        accuracy = (predicted == name).mean()
        assert accuracy > 0.95, f"{name}: {accuracy:.2%}"
    region = (truth == 0) & valid
    if region.any():
        assert (cls[region] == 0).mean() > 0.95

    out = tmp_path / "out"
    for suffix in ["_fit_depth.img", "_groups.img", "_summary.csv", "_mineral_map.png",
                   "_spectra.png", "_groups_map.tif", "_run.json"]:
        assert (out / f"m3g20090607t025544_v01{suffix}").exists(), suffix
    meta = json.loads((out / "m3g20090607t025544_v01_run.json").read_text(encoding="utf-8"))
    assert meta["detections"]["Olivine"] > 0

    # Masked pixels are NODATA, not "analysed, nothing found" (class 0)
    from lunacorder.envi import EnviImage
    from lunacorder.products import NODATA

    groups = EnviImage.open(out / "m3g20090607t025544_v01_groups.img").read(mask_nodata=False)
    assert np.all(groups[~valid][:, 0] == NODATA)
    assert np.all(groups[valid][:, 0] != NODATA)

    for kind in ("samsid", "cem", "consensus"):
        stack = EnviImage.open(out / f"m3g20090607t025544_v01_{kind}.img").read(mask_nodata=False)
        assert np.all(stack[~valid] == NODATA) and np.all(stack[valid][:, 0] != NODATA), kind

    # SAM+SID on band-depth spectra: featureless pixels get no match, absorbing pixels do
    samsid = extras["ensemble"].samsid_material
    assert (samsid[(truth == 0) & valid] == 0).mean() > 0.95
    assert (samsid[(truth == 2) & valid] == 2).mean() > 0.8  # enstatite -> Low-Ca pyroxene (index 1 + 1)

    # The comparison file gives the rate inside and outside the mapped area, and never calls a detection "unconfirmed"
    rows = {r["material"]: r for r in csv.DictReader((out / "m3g20090607t025544_v01_crosscheck.csv").open())}
    lcp = rows["Low-Ca pyroxene"]
    assert float(lcp["samsid_agree_%"]) > 80 and float(lcp["samsid_elsewhere_%"]) < 5
    assert lcp["status"] == "SAM+SID agrees" and rows["Fe-bearing glass"]["status"] == ""
    assert {r["status"] for r in rows.values()} <= {"", "SAM+SID agrees", "no evidence either way"}
    # The groups file says for every pixel whether its name is clear
    names = EnviImage.open(out / "m3g20090607t025544_v01_groups.img").band_names
    assert names[3].endswith("name is clear (1 = yes)")
    np.testing.assert_array_equal(groups[valid][:, 3], result.group_clear[0][valid])


def test_reference_without_a_clear_band_is_not_used():
    from lunacorder.library import Spectrum

    lab = np.arange(350.0, 2600.0, 1.0)
    weak = Spectrum("Anorthite_WEAK", lab, absorbed(lab, [(1250, 150, 0.004)]), "synthetic")
    lib = build_library([*lab_spectra(), weak], WL, fwhm_from_spacing(WL), required_range=(540, 2500))
    with pytest.warns(UserWarning):
        res = resolve(ExpertSystem.builtin(), lib, WL, GOOD)
    plag = [m.name for m in res.expert.materials].index("Plagioclase")
    assert [r.name for r in res.references_for(plag)] == ["Anorthite_SYN4"]


def read_tif(path):
    """Pixels, position, coordinate system and colours of a GeoTIFF, read with rasterio or (in QGIS's Python) GDAL."""
    try:
        import rasterio
    except ImportError:
        ds = pytest.importorskip("osgeo.gdal").Open(str(path))
        first = ds.GetRasterBand(1)
        table = first.GetColorTable()
        colors = {i: table.GetColorEntry(i) for i in range(table.GetCount())} if table else None
        return SimpleNamespace(bands=ds.ReadAsArray().reshape(ds.RasterCount, ds.RasterYSize, ds.RasterXSize),
                               transform=ds.GetGeoTransform(), wkt=ds.GetProjection(), colors=colors,
                               nodata=first.GetNoDataValue(),
                               names=[ds.GetRasterBand(i + 1).GetDescription() for i in range(ds.RasterCount)])
    with rasterio.open(path) as ds:
        return SimpleNamespace(bands=ds.read(), transform=ds.transform.to_gdal(), wkt=ds.crs.to_wkt(),
                               colors=ds.colormap(1) if ds.dtypes[0] == "uint8" else None, nodata=ds.nodata,
                               names=list(ds.descriptions))


def test_geotiff_is_georeferenced(tmp_path, library):
    from lunacorder.pipeline import map_scene

    folder = tmp_path / "M3_Project"
    write_scene(folder)
    with pytest.warns(UserWarning):
        map_scene(folder, "m3g20090607t025544_v01", library, tmp_path / "out", figures=False)
    tif = read_tif(tmp_path / "out" / "m3g20090607t025544_v01_groups_map.tif")
    left, width, _, top, _, height = tif.transform
    right, bottom = left + width * tif.bands.shape[2], top + height * tif.bands.shape[1]
    assert -20.1 < left < -19.9 and -19.3 < right < -19.1
    assert 17.9 < bottom < 18.1 and 19.9 < top < 20.1
    assert "1737400" in tif.wkt and tif.names[3] == "mafic name is clear (1 = yes)"
    classes, clear, nodata = tif.bands[0], tif.bands[3], tif.nodata

    # The coloured map for GIS: names and colours in one band, paler and + 100 where the name is not clear
    expert = ExpertSystem.builtin()
    tif = read_tif(tmp_path / "out" / "m3g20090607t025544_v01_minerals_map.tif")
    values, palette = tif.bands[0], tif.colors
    assert (tif.bands.shape[0], tif.bands.dtype, tif.nodata) == (1, np.uint8, 255) and "1737400" in tif.wkt
    assert tif.transform == (left, width, 0.0, top, 0.0, height)
    assert (values[classes == nodata] == 255).all() and (values[classes == 0] == 0).all()
    named = classes > 0
    assert (values[named & (clear == 1)] == classes[named & (clear == 1)]).all()
    assert (values[named & (clear == 0)] == classes[named & (clear == 0)] + 100).all()
    assert set(np.unique(values[named])) & {1, 2, 3, 4, 5}
    style = ElementTree.parse(tmp_path / "out" / "m3g20090607t025544_v01_minerals_map.qml")
    entries = {int(e.get("value")): e for e in style.iter("paletteEntry")}
    assert sorted(entries) == [0, 1, 2, 3, 4, 5, 6, 101, 102, 103, 104, 105, 106]
    for i, m in enumerate(expert.materials, start=1):
        assert entries[i].get("label") == m.name and entries[i].get("color") == m.color
        assert "#%02x%02x%02x" % palette[i][:3] == m.color and sum(palette[i + 100][:3]) > sum(palette[i][:3])


def test_scene_truth_layout():
    truth, names = scene_truth()
    assert set(np.unique(truth)) == {-1, 0, 1, 2, 3, 4, 5}
    assert len(names) == 5


def test_absent_rule_is_robust_to_noise(resolved):
    """Regression: a noisy single-band minimum used to veto real olivine/spinel detections."""
    rng = np.random.default_rng(1)
    names = [m.name for m in resolved.expert.materials]
    for lib_name, material in [("Olivine_SYN1_Fo90", "Olivine"), ("Spinel_SYN5", "Mg-spinel")]:
        pixels = np.array([absorbed(WL, BANDS[lib_name], base=0.17) + rng.normal(0, 0.004, len(WL))
                           for _ in range(200)])
        res = identify(pixels[None], resolved)
        hit = res.group_class[0, 0] == names.index(material) + 1
        assert hit.mean() > 0.95, f"{material}: {hit.mean():.2%}"


def test_weak_pyroxene_is_not_called_spinel(resolved):
    """Regression from the first real M3 run: mature soil with a weak 1 um band and a 2 um band
    passed the absolute 1 um limit (0.03) and was labelled Mg-spinel."""
    names = [m.name for m in resolved.expert.materials]
    weak_px = absorbed(WL, [(930, 90, 0.05), (1980, 220, 0.06)], base=0.13)
    true_spinel = absorbed(WL, BANDS["Spinel_SYN5"], base=0.13)
    res = identify(np.stack([weak_px, true_spinel])[None], resolved)
    spinel = names.index("Mg-spinel") + 1
    assert res.group_class[0, 0, 0] != spinel
    assert res.group_class[0, 0, 1] == spinel


def _two_material_expert(**feature):
    """Two materials in one group, told apart only by the width of the same 1 um band."""
    band = {"name": "band", "left": [690, 760], "right": [1540, 1660], **feature}
    return ExpertSystem.from_dict({
        "name": "test", "wavelength_range_nm": [540, 2500], "groups": {"g": ""},
        "materials": [{"name": n, "group": "g", "references": [f"^{n}$"], "features": [dict(band)],
                       "min_fit": 0.5, "min_depth": 0.01} for n in ("Narrow", "Broad")]})


def test_highest_fit_wins_not_the_largest_fit_times_depth():
    """Tetracorder picks the best shape. Fit x depth favours narrow references: fitted to a broad
    band they overshoot its depth, which can outweigh their poorer fit."""
    from lunacorder.library import Spectrum

    lab = np.arange(350.0, 2600.0, 1.0)
    bands = {"Narrow": [(1050, 90, 0.3)], "Broad": [(1050, 130, 0.3)]}
    lib = build_library([Spectrum(n, lab, absorbed(lab, b), "synthetic") for n, b in bands.items()],
                        WL, fwhm_from_spacing(WL), required_range=(540, 2500))
    resolved = resolve(_two_material_expert(), lib, WL, GOOD)
    res = identify(absorbed(WL, [(1050, 130, 0.1)])[None, None], resolved)
    narrow, broad = res.fit_depth[:, 0, 0]
    assert narrow > broad  # the old rule would have chosen "Narrow"
    assert res.fit[1, 0, 0] > res.fit[0, 0, 0]
    assert res.group_class[0, 0, 0] == 2  # "Broad", the right answer
    assert res.group_score[0, 0, 0] == pytest.approx(broad)
    fits = res.fit[:, 0, 0]
    assert res.group_margin[0, 0, 0] == pytest.approx((fits[1] - fits[0]) / fits[1], abs=1e-5)


def test_weight_zero_band_must_be_present_but_does_not_choose_the_pyroxene(resolved):
    names = [m.name for m in resolved.expert.materials]
    lcp, hcp = names.index("Low-Ca pyroxene"), names.index("High-Ca pyroxene")
    pixels = np.stack([
        absorbed(WL, [(920, 90, 0.12), (2250, 220, 0.08)]),  # low-Ca 1 um band, 2 um band at the high-Ca position
        absorbed(WL, [(1010, 100, 0.12), (1900, 200, 0.08)]),  # the reverse
        absorbed(WL, [(920, 90, 0.12), (2000, 200, -0.03)]),  # no 2 um absorption at all
    ])
    res = identify(pixels[None], resolved)
    assert list(res.group_class[0, 0, :2]) == [lcp + 1, hcp + 1]
    assert res.depth[lcp, 0, 0] == pytest.approx(0.12, abs=0.015)  # depth is that of the 1 um band
    assert not res.detected[[lcp, hcp], 0, 2].any()


def test_default_weights_are_the_band_areas():
    from lunacorder.library import Spectrum

    lab = np.arange(350.0, 2600.0, 1.0)
    ex = ExpertSystem.from_dict({
        "name": "t", "wavelength_range_nm": [540, 2500], "groups": {"g": ""},
        "materials": [{"name": "M", "group": "g", "references": ["^M$"], "min_fit": 0.5, "min_depth": 0.01,
                       "features": [{"name": "a", "left": [690, 760], "right": [1290, 1450]},
                                    {"name": "b", "left": [1450, 1620], "right": [2380, 2500]}]}]})
    # equal depths, but the second band is twice as wide
    ref = Spectrum("M", lab, absorbed(lab, [(1000, 80, 0.2), (2000, 160, 0.2)], slope=0.0), "synthetic")
    lib = build_library([ref], WL, fwhm_from_spacing(WL), required_range=(540, 2500))
    w = resolve(ex, lib, WL, GOOD).references[0].weights
    assert w.sum() == pytest.approx(1.0)
    assert w[1] / w[0] == pytest.approx(2.0, rel=0.1)


def test_weights_must_be_given_for_all_features_or_none():
    cfg = {"name": "t", "wavelength_range_nm": [540, 2500], "groups": {"g": ""},
           "materials": [{"name": "M", "group": "g", "references": ["x"], "min_fit": 0.5, "min_depth": 0.01,
                          "features": [{"name": "a", "left": [690, 760], "right": [1290, 1450], "weight": 1},
                                       {"name": "b", "left": [1450, 1620], "right": [2380, 2500]}]}]}
    with pytest.raises(ValueError, match="weight"):
        ExpertSystem.from_dict(cfg)
    cfg["materials"][0]["features"][1]["weight"] = 0
    assert [f.weight for f in ExpertSystem.from_dict(cfg).materials[0].features] == [1.0, 0.0]
    cfg["materials"][0]["features"][0]["weight"] = 0
    with pytest.raises(ValueError, match="weight"):
        ExpertSystem.from_dict(cfg)


def test_ordinary_mature_soil_is_not_a_detection(resolved):
    """Ground-truth corrected mature highland soil has a 3.4 % band near 960 nm and, in warm-period
    data, a 2.5 % one near 2050 nm (M3 Archive SIS, Figure 2-24). It is everywhere, so it must not
    be mapped as a mineral."""
    rng = np.random.default_rng(2)
    soil = np.array([absorbed(WL, [(960, 110, 0.034), (2050, 220, 0.025)], base=0.15)
                     + rng.normal(0, 0.0007, len(WL)) for _ in range(300)])
    res = identify(soil[None], resolved)
    assert (res.group_class > 0).mean() < 0.01


def test_missing_pixels_have_infinite_not_nan_uncertainty(resolved):
    res = identify(np.full((1, 2, len(WL)), np.nan), resolved)
    assert not np.isnan(res.sigma).any() and not res.detected.any()


def test_only_the_two_pyroxenes_are_rivals():
    expert = ExpertSystem.builtin()
    names = [m.name for m in expert.materials]
    pairs = {names[i]: [names[j] for j in js] for i, js in enumerate(rival_materials(expert)) if js}
    assert pairs == {"Low-Ca pyroxene": ["High-Ca pyroxene"], "High-Ca pyroxene": ["Low-Ca pyroxene"]}


def test_a_better_fitting_pyroxene_below_its_depth_limit_blocks_the_other(library):
    """At Apollo 12 many pixels were called low-Ca only because high-Ca missed the depth limit by a hair."""
    import dataclasses

    def run(centre, high_ca_limit):
        limits = {"Low-Ca pyroxene": 0.055, "High-Ca pyroxene": high_ca_limit}
        expert = ExpertSystem.builtin()
        mats = [dataclasses.replace(m, min_fit=0.85, min_depth=limits[m.name]) if m.name in limits else m
                for m in expert.materials]
        with pytest.warns(UserWarning):
            r = resolve(dataclasses.replace(expert, materials=mats), library, WL, GOOD)
        res = identify(absorbed(WL, [(centre, 110, 0.10), (2080, 210, 0.08)], base=0.15)[None, None], r)
        k = int(res.group_class[0, 0, 0])
        low = res.material_names.index("Low-Ca pyroxene")
        return res.material_names[k - 1] if k else None, float(res.group_margin[0, 0, 0]), res.detected[low, 0, 0]

    name, margin, low_ca_passes = run(970, high_ca_limit=0.055)  # high-Ca fits better (0.94 against 0.86)
    assert low_ca_passes and name == "High-Ca pyroxene" and margin == pytest.approx(0.08, abs=0.01)
    name, margin, low_ca_passes = run(970, high_ca_limit=0.5)  # the same pixel, high-Ca now fails its limit
    assert low_ca_passes and name is None and margin == 0
    # where low-Ca fits better it is named either way, and the margin still counts the rival
    for limit in (0.055, 0.5):
        name, margin, _ = run(950, high_ca_limit=limit)
        assert name == "Low-Ca pyroxene" and margin == pytest.approx(0.07, abs=0.02)


def two_bands(d1, c1, s1, d2, c2=2150, s2=200):
    return absorbed(WL, [(c1, s1, d1), (c2, s2, d2)], base=0.15)


def test_ratio_of_the_two_bands_separates_olivine_from_pyroxene():
    """Olivine may show a trace of a 2 um band if its own band is strong; pyroxene must show a real one."""
    from lunacorder.library import read_lunar_references

    lunar = build_library(read_lunar_references(), WL, fwhm_from_spacing(WL), required_range=(540, 2500))
    lib = build_library(lab_spectra(), WL, fwhm_from_spacing(WL), required_range=(540, 2500))
    both = type(lib)(names=lib.names + lunar.names, wavelengths=WL, spectra=np.vstack([lib.spectra, lunar.spectra]),
                     fwhm=lib.fwhm, sources=lib.sources + lunar.sources)
    r = resolve(ExpertSystem.builtin(), both, WL, GOOD)
    soil = absorbed(WL, [], base=0.15)
    olivine = lunar.spectra[lunar.find("72415 dunite fine")[0]].astype(float)
    mixed = 0.8 * soil + 0.2 * olivine  # a fifth of the pixel is lunar dunite: a 20 % deep band ...
    false_band = absorbed(WL, [(2000, 250, 0.01)], base=1.0) / absorbed(WL, [], base=1.0)  # ... plus M3's false one
    augite = two_bands(0.12, 1000, 100, 0.05)
    no_second_band = two_bands(0.12, 1000, 100, 0.008)
    res = identify(np.stack([mixed, mixed * false_band, augite, no_second_band])[None], r)
    names = [res.material_names[k - 1] if k else None for k in res.group_class[0, 0]]
    assert names[:3] == ["Olivine", "Olivine", "High-Ca pyroxene"]
    assert "pyroxene" not in str(names[3])


def test_absent_limit_scales_with_the_diagnostic_band(library):
    """or_max_ratio raises an absolute limit for strong bands, max_ratio lowers it for weak ones."""
    import dataclasses

    def detected(d1, d2, **limits):
        expert = ExpertSystem.builtin()
        mats = [dataclasses.replace(m, absent=[dataclasses.replace(m.absent[0], **limits)])
                if m.name == "Olivine" else m for m in expert.materials]
        with pytest.warns(UserWarning):
            r = resolve(dataclasses.replace(expert, materials=mats), library, WL, GOOD)
        res = identify(two_bands(d1, 1060, 170, d2, 2000, 200)[None, None], r)
        return bool(res.detected[res.material_names.index("Olivine"), 0, 0])

    fixed = dict(max_depth=0.03, max_ratio=None, or_max_ratio=None)
    assert detected(0.3, 0.02, **fixed) and not detected(0.3, 0.05, **fixed)
    assert detected(0.3, 0.05, **{**fixed, "or_max_ratio": 0.2})
    assert not detected(0.3, 0.09, **{**fixed, "or_max_ratio": 0.2})
    assert detected(0.1, 0.028, **fixed) and not detected(0.1, 0.028, **{**fixed, "max_ratio": 0.15})


def test_a_material_with_a_tolerance_wins_if_it_fits_almost_as_well(library):
    """Glass is judged on two bands and pyroxene on one, so it may trail a little and still be named."""
    import dataclasses

    pixel = absorbed(WL, [(970, 110, 0.10), (2080, 210, 0.08)], base=0.15)[None, None]  # high-Ca fits 0.08 better

    def run(tolerance):
        expert = ExpertSystem.builtin()
        mats = [dataclasses.replace(m, min_fit=0.5, wins_within=tolerance, absent=[]) if m.name == "Olivine" else m
                for m in expert.materials]
        with pytest.warns(UserWarning):
            r = resolve(dataclasses.replace(expert, materials=mats), library, WL, GOOD)
        res = identify(pixel, r)
        gap = float(res.fit[res.material_names.index("High-Ca pyroxene"), 0, 0]
                    - res.fit[res.material_names.index("Olivine"), 0, 0])
        k = int(res.group_class[0, 0, 0])
        return res.material_names[k - 1], gap, float(res.group_margin[0, 0, 0]), bool(res.detected[0, 0, 0])

    name, gap, margin, olivine_passes = run(0.0)
    assert name == "High-Ca pyroxene" and olivine_passes and gap > 0
    name, _, smaller, _ = run(gap - 0.005)  # not quite enough: the margin shrinks
    assert name == "High-Ca pyroxene" and 0 < smaller < 0.01 < margin
    name, _, margin, _ = run(gap + 0.005)
    assert name == "Olivine" and 0 < margin < 0.01


def test_fit_equals_the_original_tetracorder_code():
    """Six real M3 pixels, fitted by Tetracorder's own Fortran (the data file says how) and by this package."""
    data = json.loads((Path(__file__).parent / "data" / "tetracorder_bandmp.json").read_text(encoding="utf-8"))
    wl, pixels = np.array(data["wavelengths_nm"]), np.array(list(data["pixels"].values()))
    compared = 0
    for f in data["features"]:
        ref = np.array(f["reference_minus_1"])
        feat = _Feature(f["band"], *(np.array(f[k]) for k in ("left", "right", "window")), ref, -ref.min(), 0.0)
        fit, depth, _ = fit_feature(wl, pixels, feat)
        their_fit, their_depth = np.array(f["fit"]), np.array(f["depth"])
        band = (depth > 0) & (their_depth > 0)  # Tetracorder also fits inverted bands, with a negative depth
        np.testing.assert_allclose(fit[band], their_fit[band], atol=1e-4)
        good = band & (their_fit > 0.9)
        # depth: ours is scaled through the continuum, theirs with a free offset, so only close
        np.testing.assert_allclose(depth[good], their_depth[good], rtol=0.2)
        compared += int(band.sum())
        assert good.any()
    assert compared >= 20


def test_a_shallow_olivine_band_is_named_but_not_clear(library):
    """Other orbits confirm olivine less often where its band is shallower than 5.5 %."""
    with pytest.warns(UserWarning):
        r = resolve(ExpertSystem.builtin(), library, WL, GOOD)
    bands = BANDS["Olivine_SYN1_Fo90"]
    pixels = np.stack([absorbed(WL, [(c, w, share * d) for c, w, d in bands], base=0.15) for share in (0.09, 0.3)])
    res = identify(pixels[None], r)
    olivine = res.material_names.index("Olivine")
    assert (res.group_class[0, 0] == olivine + 1).all() and (res.group_margin[0, 0] >= 0.03).all()
    assert 0.03 < res.depth[olivine, 0, 0] < 0.055 < res.depth[olivine, 0, 1]
    assert res.group_clear[0, 0].tolist() == [False, True]


def test_glass_on_bright_ground_is_named_but_not_clear():
    """Olivine and pyroxene on a fresh crater wall look like glass; volcanic glass lies in dark deposits."""
    lib = build_library(read_lunar_references(), WL, fwhm_from_spacing(WL), required_range=(540, 2500))
    r = resolve(ExpertSystem.builtin(), lib, WL, GOOD)
    glass = next(i for i, m in enumerate(r.expert.materials) if m.name == "Fe-bearing glass")
    ref = lib.spectra[r.references_for(glass)[0].library_index]
    at_158 = ref[np.argmin(np.abs(WL - 1580.0))]
    res = identify(np.stack([ref * level / at_158 for level in (0.09, 0.20)])[None], r)
    assert (res.group_class[0, 0] == glass + 1).all() and (res.group_margin[0, 0] >= 0.03).all()
    assert res.group_clear[0, 0].tolist() == [True, False]


def test_cross_checks_do_not_depend_on_the_block_size(tmp_path, library, monkeypatch):
    """Regression: SAM+SID, LSMA and CEM held a complete strip about ten times in memory. They now get it in blocks."""
    from lunacorder import ensemble
    from lunacorder.pipeline import map_scene

    write_scene(tmp_path / "scene")
    runs = []
    for size in (ensemble.BLOCK_PIXELS, 700):
        monkeypatch.setattr(ensemble, "BLOCK_PIXELS", size)
        with pytest.warns(UserWarning):
            _, extras = map_scene(tmp_path / "scene", "m3g20090607t025544_v01", library, tmp_path / str(size),
                                  figures=False, map_project=False)
        runs.append(extras["ensemble"])
    whole, blocks = runs
    for name in ("sam_spectrum", "sam_angle", "sid_value", "samsid_material", "lsma_fractions", "lsma_rmse",
                 "lsma_dominant", "cem_score", "cem_detect", "consensus"):
        a, b = getattr(whole, name), getattr(blocks, name)
        assert np.isfinite(a).any(), name
        np.testing.assert_allclose(a, b, atol=1e-6, err_msg=name)
