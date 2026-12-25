"""Validation tools: how do we know a mineral map is right?

* :func:`locate` / :func:`site_window` – find the part of a scene covering a site.
* :func:`false_alarm_rate` – run the detector on *featureless* versions of real pixels
  (same brightness, continuum and noise, but no absorption bands). Any detection is a
  false alarm, so this measures the false-positive rate of the current thresholds.
* :func:`threshold_sweep` – how the detected fraction changes with fit/depth thresholds.
* :func:`site_summary` – detections within a radius of a ground-truth site, compared
  with what the returned samples say should (and should not) be there.
* :func:`terrain_summary` – the same pyroxenes on the plain around a site and on the
  mountains beside it. Both come from one strip, so calibration offsets largely cancel.
"""

from __future__ import annotations

import numpy as np
from scipy.signal import savgol_filter

from .continuum import upper_hull
from .identify import IdentificationResult, ResolvedExpert, identify
from .sites import PYROXENES, Site

MOON_RADIUS_KM = 1737.4


def distance_km(lat1, lon1, lat2, lon2) -> np.ndarray:
    """Great-circle distance on the Moon (haversine)."""
    p1, p2 = np.deg2rad(lat1), np.deg2rad(lat2)
    dlat = p2 - p1
    dlon = np.deg2rad((np.asarray(lon2) - np.asarray(lon1) + 180.0) % 360.0 - 180.0)
    a = np.sin(dlat / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dlon / 2) ** 2
    return 2 * MOON_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def locate(scene, lat: float, lon: float, chunk: int = 2000) -> tuple[int, int, float]:
    """(row, col, distance_km) of the scene pixel closest to (lat, lon)."""
    best = (-1, -1, np.inf)
    for r0 in range(0, scene.loc.lines, chunk):
        lo, la = scene.read_lonlat(slice(r0, min(r0 + chunk, scene.loc.lines)))
        d = distance_km(la, lo, lat, lon)
        i = np.nanargmin(d)
        if d.flat[i] < best[2]:
            r, c = np.unravel_index(i, d.shape)
            best = (r0 + int(r), int(c), float(d.flat[i]))
    return best


def site_window(scene, site: Site, half_lines: int | None = None) -> tuple[slice, dict]:
    """Row window centred on a site (default: the site's own size), plus a small description.

    Raises ValueError if the site is off-scene.
    """
    half_lines = site.half_lines if half_lines is None else half_lines
    row, col, dist = locate(scene, site.lat, site.lon)
    lo, la = scene.read_lonlat(slice(row, row + 1))
    pixel_km = float(np.nanmedian(distance_km(la[0, :-1], lo[0, :-1], la[0, 1:], lo[0, 1:])))
    if dist > 3 * max(pixel_km, 0.1):
        raise ValueError(f"{site.name} is not covered by this scene (closest pixel {dist:.1f} km away)")
    rows = slice(max(row - half_lines, 0), min(row + half_lines, scene.rfl.lines))
    return rows, {"site": site.name, "row": row, "col": col, "distance_km": dist, "pixel_km": pixel_km}


def featureless_nulls(cube: np.ndarray, wavelengths: np.ndarray, good: np.ndarray, n: int = 20000,
                      seed: int = 0) -> np.ndarray:
    """Band-free versions of randomly chosen real pixels, with their own noise level.

    Each null is the pixel's upper-hull continuum (its brightness and slope, no bands)
    plus that pixel's high-frequency residual (pixel minus a 5-band Savitzky-Golay fit),
    shuffled across bands so it keeps the noise amplitude but cannot form a band.
    """
    rng = np.random.default_rng(seed)
    flat = cube.reshape(-1, cube.shape[-1]).astype(np.float64)
    ok = np.flatnonzero(np.all(np.isfinite(flat[:, good]), axis=1))
    pick = rng.choice(ok, size=min(n, ok.size), replace=False)
    wl = np.asarray(wavelengths, float)[good]
    out = np.full((pick.size, flat.shape[1]), np.nan)
    for k, i in enumerate(pick):
        s = flat[i, good]
        cont = upper_hull(wl, s)
        resid = s - savgol_filter(s, 5, 2)
        out[k, good] = cont + rng.permutation(resid)
    return out


def false_alarm_rate(cube: np.ndarray, resolved: ResolvedExpert, good: np.ndarray, n: int = 20000,
                     seed: int = 0) -> dict[str, float]:
    """Fraction of featureless null spectra detected as each material (should be ~0)."""
    nulls = featureless_nulls(cube, resolved.wavelengths, good, n, seed)
    res = identify(nulls[None], resolved)
    return {name: float(res.detected[i].mean()) for i, name in enumerate(res.material_names)}


def threshold_sweep(result: IdentificationResult, material: str, rule_depth: float = 0.03,
                    fits=(0.80, 0.85, 0.90, 0.95)) -> list[dict]:
    """Percent of the valid pixels that would pass a mineral's rules for each (min_depth, min_fit) pair.

    Depths run from half to 1.25 times ``rule_depth``, the limit in use. All other rules (absent and
    present bands, noise) stay as they are, so at the limits in use this is the share detected.
    """
    i = result.material_names.index(material)
    f, d = result.fit[i], result.depth[i]
    valid = np.isfinite(result.sigma[i])
    passes_rest = valid if result.other_rules_met is None else valid & result.other_rules_met[i]
    rows = []
    for md in (round(k * rule_depth, 4) for k in (0.5, 0.75, 1.0, 1.25)):
        for mf in fits:
            det = passes_rest & (f >= mf) & (d >= md)
            rows.append({"min_depth": md, "min_fit": mf, "percent": 100.0 * det.sum() / max(valid.sum(), 1)})
    return rows


def site_summary(result: IdentificationResult, lon: np.ndarray, lat: np.ndarray, site: Site,
                 radius_km: float | None = None, untested=(), min_present: float = 5.0,
                 max_absent: float = 1.0) -> dict:
    """Detections within ``radius_km`` of a site (default: the site's own radius), checked against what
    is known to be there.

    A mineral counts as present if it wins at least ``min_present`` % of the pixels (a few noisy
    pixels are not a detection), or ``site.min_pixels`` pixels if the exposures are known to be
    small, and as absent below ``max_absent`` %. ``untested`` names minerals
    that were not mapped at all, e.g. because the library has no usable reference: their
    "absence" proves nothing, so their check has ``pass = None``.

    ``percent_clear`` is the share of the named pixels whose name is clear (None if no pixel is named).
    """
    radius_km = site.radius_km if radius_km is None else radius_km
    near = distance_km(lat, lon, site.lat, site.lon) <= radius_km
    n = int(near.sum())
    if site.min_pixels is not None:
        min_present = 100.0 * site.min_pixels / max(n, 1)
    winner = np.zeros((len(result.material_names), *near.shape), bool)
    for g in result.group_class:
        for i in range(len(winner)):
            winner[i] |= g == i + 1
    found = {name: 100.0 * float((winner[i] & near).sum()) / max(n, 1)
             for i, name in enumerate(result.material_names)}
    untested = set(untested) | (set((*site.expect, *site.expect_absent)) - set(found))
    checks = []

    def add(label, expected, percent, ok, names):
        tested = not all(m in untested for m in names)
        checks.append({"material": label, "expected": expected, "percent": percent if tested else float("nan"),
                       "pixels": round(sum(found.get(m, 0.0) for m in names) * n / 100.0),
                       "tested": tested, "pass": bool(ok) if tested else None})

    for m in site.expect:
        add(m, "present", found.get(m, 0.0), found.get(m, 0.0) >= min_present, [m])
    if site.expect_any:
        total = sum(found.get(m, 0.0) for m in site.expect_any)
        add(" or ".join(site.expect_any), "present", total, total >= min_present, site.expect_any)
    if site.main_pyroxene:
        rivals = [found.get(m, 0.0) for m in PYROXENES if m != site.main_pyroxene]
        mine = found.get(site.main_pyroxene, 0.0)
        share = 100.0 * mine / max(mine + sum(rivals), 1e-9)
        add(f"{site.main_pyroxene}, share of pyroxene pixels", "more than half", share, share > 50.0,
            [site.main_pyroxene])
    for m in site.expect_absent:
        add(m, "absent", found.get(m, 0.0), found.get(m, 0.0) < max_absent, [m])
    named = (result.group_class > 0) & near
    clear = 100.0 * float(result.group_clear[named].mean()) if named.any() else None
    return {"site": site.name, "radius_km": radius_km, "pixels": n, "percent_detected": found,
            "percent_clear": clear, "checks": checks}


def terrain_summary(result: IdentificationResult, elevation_m: np.ndarray, dist_km: np.ndarray,
                    valid: np.ndarray, plain_km: float = 5.0, plain_relief_m: float = 120.0,
                    mountain_km: float = 15.0, mountain_rise_m: float = 800.0, min_pixels: int = 100,
                    min_present: float = 5.0, min_difference: float = 20.0) -> dict | None:
    """Low-Ca and high-Ca pyroxene on the plain around the LM and on the mountains beside it.

    Plain: within ``plain_km`` and ``plain_relief_m`` of the LM's elevation. Mountains: within
    ``mountain_km`` and at least ``mountain_rise_m`` higher. Returns None without enough of both.

    Passes if high-Ca pyroxene's share of the pyroxene pixels is at least ``min_difference``
    percentage points higher on the plain (2 % against 0 % is not a difference worth calling a
    pass). ``pass`` is None if pyroxene covers less than ``min_present`` % of either terrain.
    """
    base = float(np.nanmedian(elevation_m[dist_km <= 1.5])) if (dist_km <= 1.5).any() else np.nan
    zones = {"plain": valid & (dist_km <= plain_km) & (np.abs(elevation_m - base) < plain_relief_m),
             "mountains": valid & (dist_km <= mountain_km) & (elevation_m > base + mountain_rise_m)}
    if any(int(z.sum()) < min_pixels for z in zones.values()):
        return None
    out = {"site_elevation_m": base}
    for key, zone in zones.items():
        pct = {m: 100.0 * float(np.any(result.group_class[:, zone] == result.material_names.index(m) + 1,
                                       axis=0).mean()) for m in PYROXENES}
        total = sum(pct.values())
        out[key] = {"pixels": int(zone.sum()), **pct,
                    "high_ca_share": 100.0 * pct["High-Ca pyroxene"] / total if total else float("nan")}
    enough = all(sum(out[k][m] for m in PYROXENES) >= min_present for k in zones)
    out["min_difference"] = min_difference
    out["pass"] = (bool(out["plain"]["high_ca_share"] - out["mountains"]["high_ca_share"] >= min_difference)
                   if enough else None)
    return out
