"""Run SAM + SID, LSMA and CEM next to feature fitting, and cross-check all of them.

Feature fitting (identify.py) is the primary product. The other methods are
independent lines of evidence, and a pixel is most trustworthy where they agree.
The ``consensus`` count (0-3) records, for the feature-fitting winner, how many of
SAM+SID, LSMA and CEM agree with it.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field, fields
from pathlib import Path

import numpy as np

from . import classic
from .identify import IdentificationResult, ResolvedExpert
from .library import SpectralLibrary

# These methods need about ten double-precision copies of their input, so a strip is handed over in blocks
BLOCK_PIXELS = 100_000


@dataclass
class EnsembleSettings:
    # SAM/SID compare band-depth spectra (1 - continuum-removed) with the mineral references.
    # On the first real test area no featureless null passed these limits (null SAM 1st
    # percentile 0.45 rad), and every SAM+SID match of a real pixel named the same mineral as
    # feature fitting. Mature-soil bands are weak, so few pixels pass: agreement is strong
    # evidence, disagreement is not evidence against a detection.
    sam_max_rad: float = 0.35
    sid_max: float = 1.0
    smooth_window: int | None = 7  # Savitzky-Golay window for SAM/SID input; None = off
    lsma: bool = True
    lsma_shade: bool = True
    lsma_max_rmse: float = 0.02
    cem_min_score: float = 0.5
    cem_min_z: float = 3.0


@dataclass
class EnsembleResult:
    material_names: list[str]
    endmember_names: list[str]
    sam_spectrum: np.ndarray  # (rows, cols) library row, -1 none
    sam_angle: np.ndarray
    sid_value: np.ndarray
    samsid_material: np.ndarray  # material index + 1 where SAM & SID agree, 0 otherwise
    lsma_fractions: np.ndarray | None  # (E(+shade), rows, cols)
    lsma_rmse: np.ndarray | None
    lsma_dominant: np.ndarray | None  # material index + 1 of largest non-shade fraction, 0 = bad fit
    cem_score: np.ndarray  # (M, rows, cols); NaN for materials without an endmember
    cem_detect: np.ndarray  # (M, rows, cols) bool
    consensus: np.ndarray  # (rows, cols) 0-3, only where feature fitting detected something
    settings: EnsembleSettings = field(default_factory=EnsembleSettings)


def row_materials(library: SpectralLibrary, resolved: ResolvedExpert) -> np.ndarray:
    """Material index for each library row (-1 if the row is not a reference of any material)."""
    rm = np.full(len(library), -1, int)
    for ref in resolved.references:
        rm[ref.library_index] = ref.material
    return rm


def choose_endmembers(resolved: ResolvedExpert, result: IdentificationResult) -> dict[int, int]:
    """One reference spectrum per *detected* material: the one that won most often.

    Materials that feature fitting never detected get no endmember. Falling back to an
    arbitrary reference let a nearly featureless lab glass absorb the whole scene in the
    first real-data test (mature lunar soil is itself nearly featureless).
    """
    chosen = {}
    for mi in range(len(result.material_names)):
        winners = result.best_reference[mi][result.detected[mi]]
        if winners.size and resolved.references_for(mi):
            chosen[mi] = int(np.bincount(winners).argmax())
    return chosen


def run_ensemble(cube: np.ndarray, wavelengths: np.ndarray, good: np.ndarray, library: SpectralLibrary,
                 resolved: ResolvedExpert, result: IdentificationResult,
                 settings: EnsembleSettings | None = None, progress: bool = True) -> EnsembleResult:
    s = settings or EnsembleSettings()
    shape = cube.shape[:-1]
    # Whole-spectrum methods need every band in every spectrum. Drop bands that most lab
    # spectra cannot cover (e.g. 2497 nm: ASD spectra stop at 2500 nm, the M3 band extends
    # past it), otherwise only the few spectra complete in *every* band would be compared.
    good = np.asarray(good, bool).copy()
    idx = np.flatnonzero(good)
    good[idx[np.isfinite(library.spectra[:, idx]).mean(axis=0) < 0.95]] = False
    wl = np.asarray(wavelengths, float)[good]
    flat = cube.reshape(-1, cube.shape[-1])
    n_pix = len(flat)
    blocks = [slice(i, min(i + BLOCK_PIXELS, n_pix)) for i in range(0, n_pix, BLOCK_PIXELS)]
    valid = np.concatenate([np.all(np.isfinite(flat[block][:, good]), axis=1) for block in blocks])
    lib = library.spectra[:, good].astype(np.float64)
    complete = np.all(np.isfinite(lib), axis=1)
    # Compare with the materials' reference spectra only: the question is "which mineral does
    # the whole spectrum point to?". With lunar soils in the library, mature-soil pixels always
    # match a soil (e.g. RELAB "Standard lunar mix"), which confirms nothing about minerals.
    is_ref = row_materials(library, resolved) >= 0
    lib_rows = np.flatnonzero(complete & is_ref) if (complete & is_ref).any() else np.flatnonzero(complete)
    n_mat = len(result.material_names)

    def pixels(rows):
        return flat[rows][:, good].astype(np.float64)

    def prep(a):
        """Identical pre-processing for pixels and references: smoothing, then hull removal."""
        return classic.hull_removed(wl, classic.smooth(a, s.smooth_window) if s.smooth_window else a)

    # One data-chosen endmember per material, for LSMA and CEM
    chosen = choose_endmembers(resolved, result)
    em_mats = [i for i in sorted(chosen) if np.all(np.isfinite(lib[chosen[i]]))]
    em = lib[[chosen[i] for i in em_mats]]
    em_names = [f"{result.material_names[i]} ({library.names[chosen[i]]})" for i in em_mats]

    # --- SAM + SID on band-depth spectra (1 - continuum-removed), and CEM -----------
    # On continuum-removed spectra every spectrum is close to 1, so angles are tiny for
    # everything (featureless noise matched the library *better* than real pixels on the
    # first real scene). Band-depth vectors keep only the absorptions, so a pixel without a
    # band points in a random direction and fails the thresholds.
    # CEM runs on the same spectra (CR - 1): brightness-independent, so a dark pixel of the
    # target scores like a bright one.
    if progress:
        print("SAM + SID and CEM ...", flush=True)
    lib_depth = 1.0 - prep(lib[lib_rows])
    rm = row_materials(library, resolved)[lib_rows]
    background = classic.background_rows(valid) if em_mats else np.zeros(0, int)
    background_cr = prep(pixels(background))
    at = np.full(n_pix, -1, np.int32)  # where the continuum of a pixel is already removed
    at[background] = np.arange(len(background))
    if em_mats:
        cem_bands, cem_weights = classic.cem_filter(background_cr - 1.0, prep(em) - 1.0)
    cem_score = np.full((n_mat, n_pix), np.nan, np.float32)
    cem_detect = np.zeros((n_mat, n_pix), bool)
    matches = []
    for block in blocks:
        known, todo = at[block] >= 0, valid[block] & (at[block] < 0)
        cr = np.full((block.stop - block.start, len(wl)), np.nan)
        cr[known] = background_cr[at[block][known]]
        cr[todo] = prep(pixels(np.flatnonzero(todo) + block.start))
        matches.append(classic.sam_sid(1.0 - cr, lib_depth, s.sam_max_rad, s.sid_max, row_material=rm))
        if em_mats:
            cem_score[em_mats, block] = ((cr[:, cem_bands] - 1.0) @ cem_weights).T
        if progress and len(blocks) > 2:
            print(f"  {block.stop:,}/{n_pix:,} pixels", flush=True)
    m = classic.MatchResult(*(np.concatenate([getattr(part, f.name) for part in matches])
                              for f in fields(classic.MatchResult)))
    sam_spectrum = np.where(m.sam_index >= 0, lib_rows[np.maximum(m.sam_index, 0)], -1)
    if em_mats:
        cem_detect[em_mats] = classic.cem_detections(cem_score[em_mats].T, s.cem_min_score, s.cem_min_z).T

    # --- LSMA ----------------------------------------------------------------------
    frac = rmse = dominant = None
    if s.lsma and em_mats:
        # Local background: the scene's median spectrum, i.e. the "average soil" a detection
        # has to stand out from (common practice in lunar unmixing).
        median = np.array([np.median(flat[valid, band].astype(np.float64)) for band in np.flatnonzero(good)])
        em_all = np.vstack([em, median[None, :]])
        em_names = [*em_names, "scene background (median spectrum)"]
        if progress:
            print(f"LSMA with {len(em_mats)} mineral endmember(s) + background"
                  f"{' + shade' if s.lsma_shade else ''} ...", flush=True)
        parts = []
        for block in blocks:
            parts.append(classic.lsma(pixels(block), em_all, shade=s.lsma_shade))
            if progress and len(blocks) > 2:
                print(f"  {block.stop:,}/{n_pix:,} pixels", flush=True)
        frac, rmse = (np.concatenate(x) for x in zip(*parts))
        non_shade = frac[:, : len(em_mats) + 1]
        with np.errstate(invalid="ignore"):
            dom = np.nanargmax(np.where(np.isfinite(non_shade), non_shade, -1), axis=1)
        mineral_dom = dom < len(em_mats)  # the background winning means "no distinct mineral"
        ok = np.isfinite(rmse) & (rmse <= s.lsma_max_rmse) & mineral_dom
        dominant = np.where(ok, np.asarray(em_mats)[np.minimum(dom, len(em_mats) - 1)] + 1, 0)

    # --- consensus with the feature-fitting winner (group 0) ----------------------
    winner = result.group_class[0].ravel()
    consensus = np.zeros(n_pix, np.int8)
    has = winner > 0
    consensus += (has & (m.agree_material == winner)).astype(np.int8)
    if dominant is not None:
        consensus += (has & (dominant == winner)).astype(np.int8)
    idx = np.flatnonzero(has)
    consensus[idx] += cem_detect[winner[idx] - 1, idx].astype(np.int8)

    def img(a):
        return None if a is None else a.reshape(a.shape[:-1] + shape) if a.ndim > 1 else a.reshape(shape)

    return EnsembleResult(
        material_names=result.material_names,
        endmember_names=em_names,
        sam_spectrum=sam_spectrum.reshape(shape),
        sam_angle=m.sam_angle.reshape(shape),
        sid_value=m.sid_value.reshape(shape),
        samsid_material=m.agree_material.reshape(shape),
        lsma_fractions=None if frac is None else np.moveaxis(frac, 0, -1).reshape((frac.shape[1], *shape)),
        lsma_rmse=img(rmse),
        lsma_dominant=img(dominant),
        cem_score=cem_score.reshape((n_mat, *shape)),
        cem_detect=cem_detect.reshape((n_mat, *shape)),
        consensus=consensus.reshape(shape),
        settings=s,
    )


def write_crosscheck(result: IdentificationResult, ens: EnsembleResult, path: str | Path) -> Path:
    """Per material: pixels found by each method and how often they agree with feature fitting.

    Low agreement says nothing against a detection. Where a mineral is certain, SAM+SID names it in
    10-42 % of the pixels, and LSMA and CEM in next to none (docs/VALIDATION.md). What carries some
    weight is SAM+SID naming the mineral much more often inside the mapped area than outside it.
    """
    path = Path(path)
    winner = result.group_class[0]
    mapped = np.isfinite(result.sigma).any(axis=0)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["material", "feature_fit_pixels", "samsid_pixels", "lsma_dominant_pixels", "cem_pixels",
                    "samsid_agree_%", "samsid_elsewhere_%", "lsma_agree_%", "cem_agree_%", "all_three_agree_%",
                    "status"])
        for i, name in enumerate(result.material_names):
            ff = winner == i + 1
            n = int(ff.sum())
            sam = ens.samsid_material == i + 1
            lsm = ens.lsma_dominant == i + 1 if ens.lsma_dominant is not None else np.zeros_like(ff)
            cm = ens.cem_detect[i]

            def pct(mask, n=n, ff=ff):
                return 100.0 * (ff & mask).sum() / n if n else float("nan")

            full = pct(ens.consensus == 3)
            other = mapped & ~ff
            elsewhere = 100.0 * float(sam[other].mean()) if other.any() else 0.0
            agrees = n and pct(sam) >= max(5.0, 5.0 * elsewhere)
            status = "" if not n else "SAM+SID agrees" if agrees else "no evidence either way"
            w.writerow([name, n, int(sam.sum()), int(lsm.sum()), int(cm.sum()), f"{pct(sam):.1f}",
                        f"{elsewhere:.1f}", f"{pct(lsm):.1f}", f"{pct(cm):.1f}", f"{full:.1f}", status])
    return path
