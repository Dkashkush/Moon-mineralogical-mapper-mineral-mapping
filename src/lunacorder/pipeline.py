"""High-level workflows: build a scene-matched library, then map a scene."""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

from . import __version__, products
from .calibration import detector_state, ground_truth_factors, scene_notes
from .envi import EnviImage
from .expert import ExpertSystem
from .identify import CLEAR_MARGIN, identify, resolve
from .library import (
    SpectralLibrary,
    build_library,
    read_lunar_references,
    read_mineral_list,
    read_relab_folder,
    read_two_column,
    read_usgs_splib07,
)
from .m3 import DEFAULT_RANGE_NM, M3Scene, fwhm_from_spacing, global_band_members
from .parameters import band_parameters


def build_scene_library(scene_header: str | Path, out: str | Path, usgs: str | Path | None = None,
                        relab: str | Path | None = None, extra: list[str | Path] | None = None,
                        usgs_include: list[str] | None = None, mineral_list: str | Path | None = None,
                        required_range: tuple[float, float] = DEFAULT_RANGE_NM,
                        lunar_references: bool = True) -> SpectralLibrary:
    """Convolve reference spectra to the exact bands of an M3 scene and save them.

    ``scene_header`` is the scene's ``*_rfl.hdr``; its wavelengths (and FWHM, if
    present) define the target bands, so the library can never be on a
    different grid than the image.

    ``lunar_references`` adds the returned-sample and Mg-spinel spectra that come with the
    package, unless the same RELAB spectrum was already read. They cover all six minerals, so
    ``usgs``, ``relab`` and ``extra`` are optional.
    """
    img = EnviImage.open(scene_header, scene_header) if str(scene_header).lower().endswith(".hdr") \
        else EnviImage.open(scene_header)
    wl = img.wavelengths
    if wl is None:
        raise ValueError(f"{scene_header} has no wavelength field")
    if wl.max() < 100:
        wl = wl * 1000.0
    fwhm = img.fwhm if img.fwhm is not None and len(img.fwhm) == len(wl) else fwhm_from_spacing(wl)
    members = global_band_members(img.header)
    if members is not None:
        print(f"Using exact band responses from the header ({sum(len(c) for c, _ in members)} native channels)")
    else:
        print("Header has no channel-binning table; using Gaussian responses from band FWHM")

    if mineral_list:
        usgs_include = [*(usgs_include or []), *read_mineral_list(mineral_list)]
    spectra = []
    if usgs:
        spectra += read_usgs_splib07(usgs, include=usgs_include)
    if relab:
        spectra += read_relab_folder(relab)
    for path in extra or []:
        spectra.append(read_two_column(path))
    if not spectra and (usgs or relab or extra or not lunar_references):
        raise ValueError("No reference spectra were read; check the library paths")
    if lunar_references:
        have = {s.name.rpartition("[")[2] for s in spectra}
        spectra += [s for s in read_lunar_references() if s.name.rpartition("[")[2] not in have]
    lib = build_library(spectra, wl, fwhm, required_range=required_range, members=members)
    lib.save(out)
    lib.to_envi_sli(Path(out).with_suffix(".sli"))
    print(f"Read {len(spectra)} spectra; kept {len(lib)} with coverage of {required_range} nm")
    return lib


def map_scene(folder: str | Path, scene_id: str, library: str | Path | SpectralLibrary,
              outdir: str | Path, expert: str | Path | ExpertSystem | None = None,
              rows: slice = slice(None), cols: slice = slice(None),
              max_incidence: float | None = 85.0, map_project: bool = True,
              figures: bool = True, resolution_m: float | None = None,
              max_emission: float | None = None, max_phase: float | None = None,
              ensemble: bool = True, ensemble_settings=None, destripe: str | None = "strip",
              ground_truth: str | None = "auto"):
    """Identify minerals in (a window of) an M3 scene and write all products.

    ``ensemble`` also runs SAM + SID, LSMA and CEM and cross-checks them against
    feature fitting (see :mod:`lunacorder.ensemble`).

    ``destripe`` removes along-track detector-column stripes: ``"strip"`` estimates the
    column gains from ~1,000 lines spread over the whole strip, ``"window"`` from the
    window being mapped, ``None`` disables it. Both are followed by a local correction for
    columns that drift along the strip (:func:`lunacorder.m3.remove_streaks`).

    ``ground_truth`` applies the M3 team's ground-truth correction, which the PDS files do not
    include (see :mod:`lunacorder.calibration`): ``"auto"`` picks the cold- or warm-detector
    factors from the scene's date, ``"cold"``/``"warm"`` force one, ``None`` skips it. The
    built-in thresholds assume it is on.
    """
    t0 = time.time()
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    scene = M3Scene.from_folder(folder, scene_id)
    lib = library if isinstance(library, SpectralLibrary) else SpectralLibrary.load(library)
    if expert is None:
        expert = ExpertSystem.builtin()
    elif not isinstance(expert, ExpertSystem):
        expert = ExpertSystem.from_yaml(expert)

    wl = scene.wavelengths
    good = scene.good_bands(expert.wavelength_range_nm)
    resolved = resolve(expert, lib, wl, good)
    print(resolved.summary())

    print(f"Reading reflectance rows {rows.start}:{rows.stop}, cols {cols.start}:{cols.stop} ...")
    cube = scene.read_reflectance(rows, cols)
    if destripe:
        from .m3 import column_gains, remove_streaks, scene_column_gains
        from .m3 import destripe as apply_destripe

        gains = scene_column_gains(scene, good, cols=cols) if destripe == "strip" else column_gains(cube, good)
        cube = remove_streaks(scene, apply_destripe(cube, gains, in_place=True), good, gains, rows, cols)
        print(f"Destriped ({destripe}): column gains {np.percentile(gains[:, good], 1):.3f}-"
              f"{np.percentile(gains[:, good], 99):.3f}")
    state = detector_state(scene_id) if ground_truth == "auto" else ground_truth
    if state is not None and len(wl) != 85:
        print(f"No ground-truth correction: the factors are for 85-band global mode, this scene has {len(wl)} bands")
        state = None
    elif state is None and ground_truth == "auto":
        print("No ground-truth correction: the scene's date is outside the M3 cold/warm periods")
    if state is not None:
        cube *= ground_truth_factors(state, wl).astype(cube.dtype)
        print(f"Ground-truth correction applied ({state}-detector factors)")
    notes = scene_notes(scene_id)
    for note in notes:
        print("  NOTE:", note)
    valid = np.all(np.isfinite(cube[..., good]), axis=-1)
    masks = {"incidence": max_incidence, "emission": max_emission, "phase": max_phase}
    if scene.obs is not None and any(v is not None for v in masks.values()):
        geom = scene.read_geometry(rows, cols)
        for key, limit in masks.items():
            if limit is not None:
                bad = ~(geom[key] <= limit)
                print(f"  {key} > {limit} deg: {int((bad & valid).sum()):,} pixels masked")
                valid &= ~bad
    cube[~valid] = np.nan
    print(f"Cube {cube.shape}, valid pixels: {valid.sum():,} ({100 * valid.mean():.1f}%)")

    result = identify(cube, resolved, progress=True)
    params = band_parameters(wl, cube, good)
    prefix = scene_id

    products.write_image_products(result, outdir, prefix, params, valid)
    products.write_summary(result, outdir / f"{prefix}_summary.csv", valid)
    ens = None
    if ensemble:
        from .ensemble import run_ensemble, write_crosscheck

        ens = run_ensemble(cube, wl, good, lib, resolved, result, ensemble_settings)
        products.write_ensemble_products(ens, outdir, prefix, valid)
        write_crosscheck(result, ens, outdir / f"{prefix}_crosscheck.csv")
    colors = [m.color for m in expert.materials]
    lon = lat = None
    if scene.loc is not None:
        lon, lat = scene.read_lonlat(rows, cols)
        if map_project:
            try:
                products.write_map_products(result, lon, lat, outdir, prefix, params, resolution_m,
                                            consensus=None if ens is None else ens.consensus, valid=valid,
                                            colors=colors)
            except ImportError:
                print("Neither rasterio nor GDAL is installed: skipping GeoTIFF output")
    if figures:
        products.plot_mineral_map(result, colors, outdir / f"{prefix}_mineral_map.png",
                                  background=params["R1580"], title=f"{scene_id} – {expert.name}")
        products.plot_detection_spectra(result, cube, wl, lib, resolved, outdir / f"{prefix}_spectra.png")
        _plot_parameters(params, outdir / f"{prefix}_ibd.png")
        if lon is not None:
            products.plot_projected_map(result, colors, lon, lat, outdir / f"{prefix}_mineral_map_projected.png",
                                        background=params["R1580"], title=f"{scene_id} – {expert.name}",
                                        resolution_m=resolution_m, valid=valid)

    meta = {
        "lunacorder_version": __version__,
        "scene": scene_id,
        "rows": [rows.start, rows.stop],
        "cols": [cols.start, cols.stop],
        "expert_system": expert.name,
        "bands_used_nm": [float(w) for w in wl[good]],
        "max_incidence_deg": max_incidence,
        "max_emission_deg": max_emission,
        "max_phase_deg": max_phase,
        "destripe": destripe,
        "ground_truth_correction": state,
        "notes": notes,
        "valid_pixels": int(valid.sum()),
        "ensemble": None if ens is None else {
            "settings": vars(ens.settings),
            "endmembers": ens.endmember_names,
            "consensus_pixels": {str(k): int((ens.consensus == k).sum()) for k in range(4)},
        },
        "references_used": {m.name: [r.name for r in resolved.references_for(i)]
                            for i, m in enumerate(expert.materials)},
        "skipped_materials": resolved.skipped,
        "detections": result.counts(),
        "runtime_s": round(time.time() - t0, 1),
    }
    (outdir / f"{prefix}_run.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    from .methods_text import methods_paragraph

    (outdir / f"{prefix}_methods.md").write_text(methods_paragraph(meta, expert, lib), encoding="utf-8")
    print(f"Done in {meta['runtime_s']} s. Products in {outdir}")
    return result, {"cube": cube, "valid": valid, "lon": lon, "lat": lat, "params": params,
                    "resolved": resolved, "library": lib, "ensemble": ens, "ground_truth_correction": state,
                    "notes": notes}


def _plot_parameters(params: dict, path: Path):
    import matplotlib.pyplot as plt

    from .parameters import ibd_composite, stretch

    fig, axes = plt.subplots(1, 4, figsize=(14, 6))
    axes[0].imshow(ibd_composite(params), interpolation="nearest")
    axes[0].set_title("R=IBD1000 G=IBD2000 B=R1580", fontsize=9)
    for ax, key in zip(axes[1:], ["IBD1000", "IBD2000", "IBD1250"]):
        ax.imshow(stretch(params[key]), cmap="magma", interpolation="nearest")
        ax.set_title(key, fontsize=9)
    for ax in axes:
        ax.set_xticks([])
        ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def validate_site(folder: str | Path, scene_id: str, library: str | Path | SpectralLibrary, site: str,
                  outdir: str | Path, half_lines: int | None = None, radius_km: float | None = None,
                  **map_kwargs) -> dict:
    """Map the area around a known site (:data:`lunacorder.sites.SITES`) and write a validation report.

    The report combines: detections near the site vs. what the returned samples or published
    detections say should and should not be there; where the site has relief, the plain vs. the mountains;
    the false-alarm rate on featureless nulls; and a threshold sweep for every material, so
    reviewers can see how robust the map is.
    """
    from .sites import SITES
    from .validate import distance_km, false_alarm_rate, site_summary, site_window, terrain_summary, threshold_sweep

    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    target = SITES[site]
    scene = M3Scene.from_folder(folder, scene_id)
    rows, where = site_window(scene, target, half_lines)
    print(f"{target.name}: row {where['row']}, col {where['col']} "
          f"({where['distance_km']:.2f} km from the point, pixel {where['pixel_km']:.2f} km)")
    result, extras = map_scene(folder, scene_id, library, outdir, rows=rows, **map_kwargs)
    resolved, good = extras["resolved"], scene.good_bands(extras["resolved"].expert.wavelength_range_nm)
    cols = map_kwargs.get("cols", slice(None))

    elevation = scene.read_elevation(rows, cols)
    terrain = None
    if target.plain_and_mountains:
        dist = distance_km(extras["lat"], extras["lon"], target.lat, target.lon)
        terrain = terrain_summary(result, elevation, dist, extras["valid"])
    if map_kwargs.get("figures", True):
        products.plot_site_map(result, [m.color for m in resolved.expert.materials], extras["lon"], extras["lat"],
                               extras["params"]["R1580"], elevation, target,
                               outdir / f"{scene_id}_{site}_validation_map.png",
                               title=f"{target.name}, M3 strip {scene_id.upper()[:18]}", valid=extras["valid"])
    report = {
        "scene": scene_id,
        "lunacorder_version": __version__,
        "expert_system": resolved.expert.name,
        "ground_truth_correction": extras["ground_truth_correction"],
        "notes": extras["notes"],
        "site": where,
        "rows": [rows.start, rows.stop],
        "near_site": site_summary(result, extras["lon"], extras["lat"], target, radius_km,
                                  untested=resolved.skipped),
        "plain_vs_mountains": terrain,
        "false_alarm_rate": false_alarm_rate(extras["cube"], resolved, good),
        "rules": {m.name: {"min_depth": m.min_depth, "min_fit": m.min_fit, "clear_depth": m.clear_depth,
                           "clear_max_reflectance": m.clear_max_reflectance}
                  for m in resolved.expert.materials},
        "threshold_sweep": {m.name: threshold_sweep(result, m.name, m.min_depth)
                            for i, m in enumerate(resolved.expert.materials) if resolved.references_for(i)},
        "not_mapped": resolved.skipped,
        "sample_notes": target.notes,
    }
    (outdir / f"{scene_id}_{site}_validation.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    (outdir / f"{scene_id}_{site}_validation.md").write_text(_validation_markdown(report, target), encoding="utf-8")
    print((outdir / f"{scene_id}_{site}_validation.md").read_text(encoding="utf-8"))
    return report


def _validation_markdown(report: dict, site) -> str:
    near, state = report["near_site"], report["ground_truth_correction"]
    lines = [f"# Validation at {site.name} ({site.setting})", "",
             f"Scene {report['scene']}, lunacorder {report['lunacorder_version']}, rules "
             f"'{report['expert_system']}', ground-truth correction: "
             + (f"{state}-detector factors." if state else "not applied."), "",
             f"Closest pixel {report['site']['distance_km']:.2f} km from the {'point' if site.source else 'LM'}; "
             f"{near['pixels']} pixels within {near['radius_km']} km.", ""]
    for note in report["notes"]:
        lines += [f"> {note}", ""]
    lines += [f"## Against {'published detections' if site.source else 'the returned samples'}", "",
              "| Material | Expected | Found within radius | Result |", "|---|---|---|---|"]
    for c in near["checks"]:
        found = f"{c['percent']:.1f} %" if c["tested"] else "-"
        if site.min_pixels is not None and c["tested"] and c["expected"] == "present":
            found = f"{c['pixels']} pixels ({c['percent']:.2f} %)"
        lines.append(f"| {c['material']} | {c['expected']} | {found} | {_verdict(c['pass'])} |")
    if any(not c["tested"] for c in near["checks"]):
        lines += ["", "NOT TESTED: the library has no usable reference for that mineral, so the map "
                      "could not have shown it."]
    if near["percent_clear"] is not None:
        deep = [f"{m} {100 * r['clear_depth']:g} %" for m, r in report["rules"].items() if r["clear_depth"]]
        dark = [f"{m} {r['clear_max_reflectance']:g}" for m, r in report["rules"].items()
                if r["clear_max_reflectance"] is not None]
        lines += ["", f"The mineral name is clear in {near['percent_clear']:.0f} % of the pixels that have one: the "
                      f"margin over the runner-up is at least {CLEAR_MARGIN}"
                      + (f", the band is deep enough ({', '.join(deep)})" if deep else "")
                      + (f", and the ground is dark enough (reflectance at 1.58 µm: {', '.join(dark)})" if dark else "")
                      + ". Treat the others as candidates."]
    if site.min_pixels is not None:
        lines += ["", f"The exposures here are small, so {site.min_pixels} pixels are enough for \"present\"."]
    if site.source:
        lines += ["", f"Source: {site.source}."]
    lines += ["", f"{'Notes' if site.source else 'Sample notes'}: {site.notes}", ""] if site.notes else [""]
    terrain = report["plain_vs_mountains"]
    if terrain:
        lines += ["## Mare plain against the mountains beside it", "",
                  "| Terrain | Pixels | High-Ca pyroxene | Low-Ca pyroxene | High-Ca share |", "|---|---|---|---|---|"]
        for key in ("plain", "mountains"):
            z = terrain[key]
            lines.append(f"| {key} | {z['pixels']} | {z['High-Ca pyroxene']:.1f} % | "
                         f"{z['Low-Ca pyroxene']:.1f} % | {z['high_ca_share']:.0f} % |")
        lines += ["", f"High-Ca share at least {terrain['min_difference']:.0f} points higher on the plain than on "
                      f"the mountains: {_verdict(terrain['pass'])}", ""]
    lines += ["## False-alarm rate (featureless nulls)", "",
              "| Material | False alarms |", "|---|---|"]
    lines += [f"| {m} | {'not mapped' if m in report['not_mapped'] else f'{100 * v:.2f} %'} |"
              for m, v in report["false_alarm_rate"].items()]
    lines += ["", "## Threshold sensitivity (percent of valid pixels detected)", "",
              "Bold: the rule in use. Each mineral is counted on its own, before the best match is chosen.", ""]
    for m, rows in report["threshold_sweep"].items():
        rule = report["rules"][m]
        fits = sorted({r["min_fit"] for r in rows})
        lines += [f"**{m}**", "", "| min depth \\ min fit | " + " | ".join(f"{f:.2f}" for f in fits) + " |",
                  "|---" * (len(fits) + 1) + "|"]
        for d in sorted({r["min_depth"] for r in rows}):
            vals = [next(r["percent"] for r in rows if r["min_depth"] == d and r["min_fit"] == f) for f in fits]
            used = [abs(d - rule["min_depth"]) < 1e-9 and abs(f - rule["min_fit"]) < 1e-9 for f in fits]
            lines.append(f"| {d:.3f} | " + " | ".join(f"**{v:.1f}**" if u else f"{v:.1f}"
                                                      for v, u in zip(vals, used)) + " |")
        lines.append("")
    return "\n".join(lines)


def _verdict(ok: bool | None) -> str:
    return "NOT TESTED" if ok is None else "PASS" if ok else "FAIL"
