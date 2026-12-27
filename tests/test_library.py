"""The lunar references that come with the package."""

import warnings

import numpy as np
import pytest

from lunacorder.expert import ExpertSystem
from lunacorder.identify import identify, resolve
from lunacorder.library import build_library, read_lunar_references
from lunacorder.m3 import fwhm_from_spacing, m3_global_wavelengths
from lunacorder.pipeline import build_scene_library
from synthetic import write_scene

WL = m3_global_wavelengths()
GOOD = (WL >= 540) & (WL <= 2500)


@pytest.fixture(scope="module")
def bundled():
    return build_library(read_lunar_references(), WL, fwhm_from_spacing(WL), required_range=(540, 2500))


@pytest.fixture(scope="module")
def resolved(bundled):
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # a mineral without a usable reference would warn
        return resolve(ExpertSystem.builtin(), bundled, WL, GOOD)


def test_every_mineral_has_a_bundled_reference(resolved):
    spectra = read_lunar_references()
    assert len({s.name for s in spectra}) == len(spectra) == 40
    assert "Lunar 24 soil 24085,11 45-94 um [calu01]" in {s.name for s in spectra}  # a comma in the name survives
    assert all(s.name.endswith("]") and s.source == "RELAB" and s.wavelengths[0] == 400 for s in spectra)
    used = {m.name: len(resolved.references_for(i)) for i, m in enumerate(resolved.expert.materials)}
    assert used == {"Olivine": 5, "Low-Ca pyroxene": 12, "High-Ca pyroxene": 5, "Plagioclase": 7,
                    "Mg-spinel": 8, "Fe-bearing glass": 3}


def test_bundled_spectra_are_identified_as_their_own_mineral(bundled, resolved):
    res = identify(bundled.spectra[None].astype(float), resolved)
    kinds = {"Lunar olivine": "Olivine", "Lunar plagioclase": "Plagioclase", "Lunar glass": "Fe-bearing glass",
             "Mg-spinel": "Mg-spinel", "Lunar 24 soil": "High-Ca pyroxene", "76015": "Low-Ca pyroxene",
             "67701": "Low-Ca pyroxene", "60019": "Low-Ca pyroxene"}
    for i, name in enumerate(bundled.names):
        expected = next(v for k, v in kinds.items() if name.startswith(k))
        k = int(res.group_class[0, 0, i])
        assert k and res.material_names[k - 1] == expected, name


def test_scene_library_adds_the_lunar_references_once(tmp_path):
    write_scene(tmp_path, rows=4, cols=3)
    header, own = next(tmp_path.glob("*_rfl.hdr")), tmp_path / "mine.txt"
    own.write_text("\n".join(f"{w:.1f} {0.2 + 1e-5 * w:.4f}" for w in np.linspace(400, 2600, 300)), encoding="utf-8")
    names = build_scene_library(header, tmp_path / "a.npz", extra=[own]).names
    assert names[0] == "mine" and len(names) == 41 and sum(n.startswith("Mg-spinel") for n in names) == 8
    assert build_scene_library(header, tmp_path / "b.npz", extra=[own], lunar_references=False).names == ["mine"]
    assert len(build_scene_library(header, tmp_path / "c.npz").names) == 40  # they are enough on their own
    with pytest.raises(ValueError, match="No reference spectra"):
        build_scene_library(header, tmp_path / "d.npz", lunar_references=False)
