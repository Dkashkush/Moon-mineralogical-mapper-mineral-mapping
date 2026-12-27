"""M3 ground-truth correction for Level-2 reflectance.

The Level-2 files in the PDS archive are **not** ground-truth corrected. The M3 team switched
that last calibration step off and supplied the factors separately ("the data in this archive
have NOT been corrected to ground truth", L2_DS.CAT). Without them the weak 1 um band of
lunar soil is missing, because an earlier step (the statistical polisher) removes it: the
band is 2-3 % too shallow, as deep as the bands this package has to detect.

The M3 team derived two sets of factors, for periods when the detector ran *cold* or *warm*, by
matching mature highland soil to the laboratory spectrum of Apollo 16 soil 62231, and
considers the corrected data the best available reflectance below ~1500 nm. Two consequences:

* **Nothing is corrected above ~1500 nm.** There, warm-period data show a false broad 2 um band
  (about 2.5 % deep in mature highland soil) and cold-period data lack the real one (1.8 % in
  the laboratory). 2 um depths of weakly absorbing soil are therefore unreliable.
* Corrected data are tied to an Apollo 16 soil, so Apollo 16 is not a fully independent test.

Source: M3 Archive SIS (DPSIS), section 2.5.4.1, step 5, Table 2-7 and Figure 2-24.
"""

from __future__ import annotations

import csv
import re
from importlib import resources

import numpy as np

# Observation dates [first, last] (YYYYMMDD) of each detector state: M3 Archive SIS, Table 2-7
DETECTOR_PERIODS = {
    "cold": (("20090119", "20090214"), ("20090415", "20090427"), ("20090712", "20090816")),
    "warm": (("20081118", "20090118"), ("20090513", "20090516"), ("20090520", "20090709")),
}
# Chandrayaan-1 lost its second star tracker in mid-May 2009 (M3 Archive SIS, Table 2-2)
NO_STAR_TRACKERS_FROM = "20090513"


def _day(scene_id: str) -> str | None:
    match = re.search(r"m3[gt](\d{8})t", scene_id.lower())
    return match.group(1) if match else None


def detector_state(scene_id: str) -> str | None:
    """``"cold"`` or ``"warm"`` from the date in an M3 scene ID, or None outside the listed periods."""
    day = _day(scene_id)
    if day is None:
        return None
    for state, periods in DETECTOR_PERIODS.items():
        if any(first <= day <= last for first, last in periods):
            return state
    return None


def scene_notes(scene_id: str) -> list[str]:
    """Known limits of a scene's data that its maps should carry along."""
    notes = []
    if detector_state(scene_id) == "cold":
        notes.append("Cold-detector strip: part of the real 2 um band is missing and 1 um bands usually come out "
                     "1-2 points shallower than in warm strips, so pyroxene is often missed and the "
                     "low-Ca/high-Ca label is unreliable. Prefer a warm strip (before 19 Jan 2009, or "
                     "13 May - 9 Jul 2009) if one covers the area.")
    if (_day(scene_id) or "") >= NO_STAR_TRACKERS_FROM:
        notes.append("Positions may be off by 1-6 km: the spacecraft had no working star tracker from mid-May "
                     "2009. Compare the map with an LROC image before quoting coordinates.")
    return notes


def ground_truth_table() -> dict[str, np.ndarray]:
    """The M3 team's global-mode factors: ``wavelength_nm``, ``cold`` and ``warm`` (85 values each)."""
    text = resources.files("lunacorder.data").joinpath("m3g_ground_truth.csv").read_text(encoding="utf-8")
    rows = list(csv.DictReader(line for line in text.splitlines() if not line.startswith("#")))
    return {key: np.array([float(r[key]) for r in rows]) for key in ("wavelength_nm", "cold", "warm")}


def ground_truth_factors(state: str, wavelengths: np.ndarray, tolerance_nm: float = 2.0) -> np.ndarray:
    """Factor for each band (multiply reflectance by it) for a detector ``state``."""
    if state not in DETECTOR_PERIODS:
        raise ValueError(f"Detector state must be 'cold' or 'warm', not {state!r}")
    table = ground_truth_table()
    wl = np.asarray(wavelengths, float)
    if len(wl) != len(table["wavelength_nm"]) or np.max(np.abs(wl - table["wavelength_nm"])) > tolerance_nm:
        raise ValueError("The ground-truth factors are for M3 global mode (85 bands, 461-2976 nm); "
                         "this scene has other bands, so map it with ground_truth=None")
    return table[state]
