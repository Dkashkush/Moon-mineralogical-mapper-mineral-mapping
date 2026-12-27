"""Writing identification products: image stacks, map-projected GeoTIFFs, tables, figures.

Products mirror Tetracorder's outputs (per-material fit, depth and fit x depth
images plus per-group "best material" maps) and add uncertainty, confidence
margin and map-projected versions that open directly in QGIS/ArcGIS.
"""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from .envi import write_envi
from .identify import IdentificationResult

NODATA = -9999.0
NOT_CLEAR = 100  # in the coloured mineral map, added to a mineral's number where its name is not clear
NOT_MAPPED = 255  # no-data value of the coloured mineral map

# Moon 2015 (IAU) geographic CRS: sphere of radius 1737.4 km
MOON_GEOGCS_WKT = (
    'GEOGCS["Moon (2015) - Sphere / Ocentric",DATUM["Moon (2015) - Sphere",'
    'SPHEROID["Moon (2015) - Sphere",1737400,0]],PRIMEM["Reference Meridian",0],'
    'UNIT["degree",0.0174532925199433]]'
)


def _clean(a: np.ndarray) -> np.ndarray:
    a = np.asarray(a, dtype=np.float32).copy()
    a[~np.isfinite(a)] = NODATA
    return a


def mask_invalid(stack: np.ndarray, valid: np.ndarray | None) -> np.ndarray:
    """Set masked / no-data pixels to NaN (written as NODATA), so they are not mistaken for
    "analysed, nothing detected" (class 0, fit x depth 0)."""
    out = np.asarray(stack, dtype=np.float32).copy()
    if valid is not None:
        out[..., ~np.asarray(valid, bool)] = np.nan
    return out


def write_image_products(result: IdentificationResult, outdir: str | Path, prefix: str,
                         params: dict[str, np.ndarray] | None = None,
                         valid: np.ndarray | None = None) -> list[Path]:
    """Write ENVI stacks in the scene's own (unprojected) image geometry.

    Pixels outside ``valid`` (fill, masked geometry) are NODATA in every product.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    names = result.material_names
    written = []
    for kind, stack in [("fit_depth", result.fit_depth), ("fit", result.fit),
                        ("depth", result.depth), ("sigma", result.sigma)]:
        written.append(write_envi(outdir / f"{prefix}_{kind}.img",
                                  _clean(np.moveaxis(mask_invalid(stack, valid), 0, -1)),
                                  band_names=names, nodata=NODATA))
    group_bands, group_names = [], []
    for gi, g in enumerate(result.group_names):
        group_bands += [result.group_class[gi].astype(np.float32), result.group_score[gi], result.group_margin[gi],
                        result.group_clear[gi].astype(np.float32)]
        group_names += [f"{g} class", f"{g} fit x depth", f"{g} margin", f"{g} name is clear (1 = yes)"]
    written.append(write_envi(outdir / f"{prefix}_groups.img",
                              _clean(np.moveaxis(mask_invalid(np.stack(group_bands), valid), 0, -1)),
                              band_names=group_names, nodata=NODATA,
                              extra={"class names": "{none, " + ", ".join(names) + "}"}))
    if params:
        written.append(write_envi(outdir / f"{prefix}_parameters.img",
                                  _clean(np.dstack(list(params.values()))),
                                  band_names=list(params), nodata=NODATA))
    return written


def write_summary(result: IdentificationResult, path: str | Path, valid: np.ndarray | None = None) -> Path:
    """CSV with detections per material and their mean fit, depth and SNR.

    ``percent_name_clear`` is the share of a mineral's pixels on the map whose name is clear
    (:attr:`IdentificationResult.group_clear`); in the others the runner-up fits almost as well, or
    the band is so shallow that other orbits often do not confirm it.
    """
    path = Path(path)
    n_valid = int(valid.sum()) if valid is not None else int(np.prod(result.fit.shape[1:]))
    snr = result.snr()
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["material", "pixels_detected", "percent_of_valid", "pixels_as_group_winner",
                    "percent_name_clear", "mean_fit", "mean_depth", "median_snr"])
        for i, name in enumerate(result.material_names):
            det = result.detected[i]
            won = result.group_class == i + 1
            wins = int(won.sum())
            clear = f"{100.0 * result.group_clear[won].mean():.1f}" if wins else ""
            n = int(det.sum())
            w.writerow([
                name, n, f"{100.0 * n / max(n_valid, 1):.3f}", wins, clear,
                f"{result.fit[i][det].mean():.3f}" if n else "",
                f"{result.depth[i][det].mean():.4f}" if n else "",
                f"{np.median(snr[i][det]):.1f}" if n else "",
            ])
    return path


# ---------------------------------------------------------------------------
# Map projection (nearest-neighbour to an equirectangular grid)
# ---------------------------------------------------------------------------

def unwrap_longitude(lon: np.ndarray) -> np.ndarray:
    """Keep a strip that crosses the +/-180 deg meridian contiguous by switching to 0-360."""
    finite = lon[np.isfinite(lon)]
    if finite.size and finite.max() - finite.min() > 180:
        return np.where(lon < 0, lon + 360.0, lon)
    return lon


def grid_to_equirectangular(lon: np.ndarray, lat: np.ndarray, bands: np.ndarray,
                            resolution_m: float | None = None, radius_m: float = 1737400.0):
    """Resample image-geometry bands onto a regular lon/lat grid.

    M3 L2 data are delivered in sensor geometry with per-pixel coordinates in
    the LOC file. Each output cell takes the nearest input pixel within one
    cell width; cells with no nearby pixel are NODATA.

    Returns (grid (bands, rows, cols), transform tuple, lon_res_deg, lat_res_deg).
    """
    from scipy.spatial import cKDTree

    bands = np.asarray(bands)
    if bands.ndim == 2:
        bands = bands[None]
    lon = unwrap_longitude(lon)
    ok = np.isfinite(lon) & np.isfinite(lat)
    lat0 = np.deg2rad(np.nanmean(lat[ok]))
    m_per_deg = np.deg2rad(1.0) * radius_m
    if resolution_m is None:
        # Native spacing: median distance between along-track neighbours
        dy = np.abs(np.diff(lat, axis=0))
        dx = np.abs(np.diff(lon, axis=1)) * np.cos(lat0)
        resolution_m = float(np.nanmedian(np.concatenate([dy[np.isfinite(dy)], dx[np.isfinite(dx)]])) * m_per_deg)
    lat_res = resolution_m / m_per_deg
    lon_res = lat_res / max(np.cos(lat0), 1e-6)

    x, y = lon[ok], lat[ok]
    lon_min, lon_max, lat_min, lat_max = x.min(), x.max(), y.min(), y.max()
    ncols = int(np.ceil((lon_max - lon_min) / lon_res)) + 1
    nrows = int(np.ceil((lat_max - lat_min) / lat_res)) + 1
    gx = lon_min + (np.arange(ncols) + 0.5) * lon_res
    gy = lat_max - (np.arange(nrows) + 0.5) * lat_res

    tree = cKDTree(np.column_stack([x * np.cos(lat0), y]))
    out = np.full((bands.shape[0], nrows, ncols), NODATA, np.float32)
    flat_bands = bands.reshape(bands.shape[0], -1)[:, ok.ravel()]
    for r0 in range(0, nrows, 512):  # row blocks keep memory bounded
        rows = gy[r0:r0 + 512]
        qx, qy = np.meshgrid(gx * np.cos(lat0), rows)
        dist, idx = tree.query(np.column_stack([qx.ravel(), qy.ravel()]), distance_upper_bound=lat_res)
        hit = np.isfinite(dist)
        block = np.full((bands.shape[0], qx.size), NODATA, np.float32)
        block[:, hit] = flat_bands[:, idx[hit]]
        out[:, r0:r0 + len(rows)] = block.reshape(bands.shape[0], len(rows), ncols)
    transform = (lon_min, lon_res, 0.0, lat_max, 0.0, -lat_res)  # GDAL geotransform
    return out, transform, lon_res, lat_res


def write_geotiff(path: str | Path, grid: np.ndarray, transform: tuple, band_names: list[str]) -> Path:
    """Write a gridded stack as a GeoTIFF in the Moon 2015 geographic CRS (needs rasterio or GDAL)."""
    return _write_tif(path, grid.astype(np.float32), transform, band_names, NODATA)


def _write_tif(path: str | Path, grid: np.ndarray, transform: tuple, band_names: list[str], nodata: float,
               palette: dict[int, tuple] | None = None) -> Path:
    """Write ``grid`` (bands, rows, cols) with rasterio, or with GDAL's own module where that is missing (QGIS)."""
    path = Path(path)
    try:
        import rasterio
    except ImportError:
        return _write_tif_gdal(path, grid, transform, band_names, nodata, palette)
    from rasterio.crs import CRS
    from rasterio.transform import Affine

    a, b, c, d, e, f = transform
    with rasterio.open(
        path, "w", driver="GTiff", height=grid.shape[1], width=grid.shape[2], count=grid.shape[0],
        dtype=grid.dtype.name, crs=CRS.from_wkt(MOON_GEOGCS_WKT), transform=Affine(b, c, a, e, f, d),
        nodata=nodata, compress="deflate",
    ) as dst:
        dst.write(grid)
        for i, name in enumerate(band_names, start=1):
            dst.set_band_description(i, name)
        if palette:
            dst.write_colormap(1, palette)
    return path


def _write_tif_gdal(path: Path, grid: np.ndarray, transform: tuple, band_names: list[str], nodata: float,
                    palette: dict[int, tuple] | None = None) -> Path:
    from osgeo import gdal

    kind = {"uint8": gdal.GDT_Byte, "float32": gdal.GDT_Float32}[grid.dtype.name]
    ds = gdal.GetDriverByName("GTiff").Create(str(path), grid.shape[2], grid.shape[1], grid.shape[0], kind,
                                              ["COMPRESS=DEFLATE"])
    if ds is None:
        raise OSError(f"GDAL could not create {path}: {gdal.GetLastErrorMsg()}")
    ds.SetGeoTransform(transform)
    ds.SetProjection(MOON_GEOGCS_WKT)
    for i, name in enumerate(band_names, start=1):
        band = ds.GetRasterBand(i)
        band.SetNoDataValue(nodata)
        band.SetDescription(name)
        if palette and i == 1:  # the colour table has to come before the pixels
            table = gdal.ColorTable()
            for value, color in palette.items():
                table.SetColorEntry(int(value), color)
            band.SetColorTable(table)
        band.WriteArray(grid[i - 1])
    ds.FlushCache()
    del band, ds  # GDAL closes the file when the last reference is gone
    return path


def write_mineral_map(path: str | Path, classes: np.ndarray, clear: np.ndarray, transform: tuple,
                      names: list[str], colors: list[str]) -> list[Path]:
    """One coloured band of mineral names for GIS, from gridded classes and clear marks.

    Values: 0 = nothing detected, i = mineral i, 100 + i = mineral i but its name is not clear (a paler
    colour), 255 = not mapped. The colours are in the GeoTIFF; the names are in a style file with the same
    name, which QGIS loads by itself.
    """
    from xml.sax.saxutils import quoteattr

    values = np.where(classes > 0, classes + np.where(clear > 0, 0, NOT_CLEAR), 0)
    values = np.where(classes == NODATA, NOT_MAPPED, values).astype(np.uint8)
    rgb = [tuple(int(c.lstrip("#")[i:i + 2], 16) for i in (0, 2, 4)) for c in colors]
    legend = [(0, "Nothing detected", (224, 224, 224))]
    legend += [(i, name, c) for i, (name, c) in enumerate(zip(names, rgb), start=1)]
    legend += [(i + NOT_CLEAR, f"{name}, not clear", tuple(round(0.45 * v + 0.55 * 255) for v in c))
               for i, (name, c) in enumerate(zip(names, rgb), start=1)]

    path = _write_tif(path, values[None], transform, ["mineral"], NOT_MAPPED,
                      {value: (*c, 255) for value, _, c in legend})
    entries = "\n".join(
        f'        <paletteEntry value="{value}" label={quoteattr(label)} color="#{c[0]:02x}{c[1]:02x}{c[2]:02x}" '
        f'alpha="{255 if value else 90}"/>' for value, label, c in legend)
    style = path.with_suffix(".qml")
    style.write_text(f"""<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'>
<qgis version="3.34">
  <pipe>
    <rasterrenderer type="paletted" band="1" opacity="1" alphaBand="-1">
      <colorPalette>
{entries}
      </colorPalette>
    </rasterrenderer>
  </pipe>
</qgis>
""", encoding="utf-8")
    return [path, style]


def write_map_products(result: IdentificationResult, lon: np.ndarray, lat: np.ndarray,
                       outdir: str | Path, prefix: str, params: dict[str, np.ndarray] | None = None,
                       resolution_m: float | None = None, consensus: np.ndarray | None = None,
                       valid: np.ndarray | None = None, colors: list[str] | None = None) -> list[Path]:
    """Map-project the key products to GeoTIFF (masked pixels become NODATA).

    With ``colors`` (one per material), also :func:`write_mineral_map` for every group.
    """
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    stacks = {
        "groups": (np.concatenate([result.group_class.astype(np.float32), result.group_score,
                                   result.group_margin, result.group_clear.astype(np.float32)]),
                   [f"{g} class" for g in result.group_names]
                   + [f"{g} fit x depth" for g in result.group_names]
                   + [f"{g} margin" for g in result.group_names]
                   + [f"{g} name is clear (1 = yes)" for g in result.group_names]),
        "fit_depth": (result.fit_depth, result.material_names),
        "sigma": (np.where(np.isfinite(result.sigma), result.sigma, np.nan), result.material_names),
    }
    if params:
        stacks["parameters"] = (np.stack(list(params.values())), list(params))
    if consensus is not None:
        stacks["consensus"] = (consensus.astype(np.float32), ["methods agreeing with feature fit (0-3)"])
    written = []
    for kind, (stack, names) in stacks.items():
        grid, transform, *_ = grid_to_equirectangular(lon, lat, mask_invalid(stack, valid), resolution_m)
        grid[~np.isfinite(grid)] = NODATA
        written.append(write_geotiff(outdir / f"{prefix}_{kind}_map.tif", grid, transform, names))
        if kind == "groups" and colors:
            n = len(result.group_names)
            for gi, g in enumerate(result.group_names):
                name = f"{prefix}_minerals_map.tif" if n == 1 else f"{prefix}_{g}_minerals_map.tif"
                written += write_mineral_map(outdir / name, grid[gi], grid[3 * n + gi], transform,
                                             result.material_names, colors)
    return written


def write_ensemble_products(ens, outdir: str | Path, prefix: str, valid: np.ndarray | None = None) -> list[Path]:
    """ENVI stacks (image geometry) for SAM/SID, LSMA, CEM and the consensus count.

    Pixels outside ``valid`` are NODATA, as in :func:`write_image_products`.
    """
    outdir = Path(outdir)

    def write(kind: str, bands, names: list[str], **kwargs) -> Path:
        stack = np.stack([np.asarray(b, dtype=np.float32) for b in bands])
        return write_envi(outdir / f"{prefix}_{kind}.img", _clean(np.moveaxis(mask_invalid(stack, valid), 0, -1)),
                          band_names=names, nodata=NODATA, **kwargs)

    written = [
        write("samsid", [ens.samsid_material, ens.sam_spectrum, ens.sam_angle, ens.sid_value],
              ["SAM+SID agreed material", "SAM best library row", "SAM angle (rad)", "SID"],
              extra={"class names": "{none, " + ", ".join(ens.material_names) + "}"}),
        write("cem", ens.cem_score, ens.material_names),
        write("consensus", [ens.consensus], ["methods agreeing with feature fit (0-3)"]),
    ]
    if ens.lsma_fractions is not None:
        names = [*ens.endmember_names, "shade"] if ens.settings.lsma_shade else list(ens.endmember_names)
        written.append(write("lsma", [*ens.lsma_fractions, ens.lsma_rmse], [*names, "RMSE"]))
    return written


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------

def plot_mineral_map(result: IdentificationResult, colors: list[str], path: str | Path,
                     background: np.ndarray | None = None, group: int = 0, title: str = "",
                     extent=None):
    """Class map for one group, drawn over a grey albedo background, with a legend."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgb
    from matplotlib.patches import Patch

    cls = result.group_class[group]
    rgb = np.ones((*cls.shape, 3)) * 0.15
    if background is not None:
        from .parameters import stretch
        bg = stretch(background)
        rgb = np.dstack([bg, bg, bg]) * 0.8
    handles = []
    for i, (name, col) in enumerate(zip(result.material_names, colors)):
        mask = cls == i + 1
        if mask.any():
            rgb[mask] = to_rgb(col)
            handles.append(Patch(color=col, label=f"{name} ({mask.sum():,} px)"))
    aspect = "auto" if extent is not None else "equal"
    fig, ax = plt.subplots(figsize=(7, 9))
    ax.imshow(rgb, extent=extent, aspect=aspect, interpolation="nearest")
    if extent is not None:
        ax.set_xlabel("Longitude (°E)")
        ax.set_ylabel("Latitude (°N)")
    ax.set_title(title or f"Best-matching material – {result.group_names[group]}")
    if handles:
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_detection_spectra(result: IdentificationResult, cube: np.ndarray, wavelengths: np.ndarray,
                           library, resolved, path: str | Path, top_n: int = 25):
    """For each detected material: mean continuum-removed spectrum of its strongest
    pixels vs. the fitted reference, per diagnostic feature. The figure reviewers ask for."""
    import matplotlib.pyplot as plt

    from .continuum import local_continuum_removed

    detected = [i for i in range(len(result.material_names)) if result.detected[i].any()]
    if not detected:
        return None
    ncols = max(len(r.features) for mi in detected for r in resolved.references_for(mi))
    fig, axes = plt.subplots(len(detected), ncols, figsize=(4.2 * ncols, 3 * len(detected)), squeeze=False)
    flat_cube = cube.reshape(-1, cube.shape[-1]).astype(np.float64)
    for row, mi in enumerate(detected):
        fd = result.fit_depth[mi].ravel()
        top = np.argsort(fd)[::-1][:top_n]
        top = top[fd[top] > 0]
        best_lib = np.bincount(result.best_reference[mi].ravel()[top]).argmax()
        ref = next(r for r in resolved.references_for(mi) if r.library_index == best_lib)
        for col in range(ncols):
            ax = axes[row, col]
            if col >= len(ref.features):
                ax.axis("off")
                continue
            feat = ref.features[col]
            obs = local_continuum_removed(wavelengths, flat_cube[top], feat.left, feat.right, feat.window)
            mean = np.nanmean(obs, axis=0)
            y = mean - 1
            b = float(y @ feat.ref_cr_minus_1 / (feat.ref_cr_minus_1 @ feat.ref_cr_minus_1))
            wl = wavelengths[feat.window]
            ax.plot(wl, obs.T, color="0.8", lw=0.5)
            ax.plot(wl, mean, "k", lw=2, label=f"M3 mean of {len(top)} px")
            ax.plot(wl, 1 + b * feat.ref_cr_minus_1, "--", color="C3", lw=2, label="fitted reference")
            ax.set_title(f"{result.material_names[mi]} – {feat.name}", fontsize=9)
            ax.set_xlabel("Wavelength (nm)", fontsize=8)
            ax.tick_params(labelsize=7)
            if col == 0:
                ax.set_ylabel("Continuum-removed", fontsize=8)
                ax.legend(fontsize=7, title=library.names[best_lib][:40], title_fontsize=6)
    fig.tight_layout()
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_site_map(result: IdentificationResult, colors: list[str], lon: np.ndarray, lat: np.ndarray,
                  brightness: np.ndarray, elevation_m: np.ndarray, site, path: str | Path, title: str = "",
                  valid: np.ndarray | None = None, mountain_rise_m: float = 800.0, radius_km: float = 1737.4):
    """Ground-truth figure: brightness and height next to the minerals found, in km from the site.

    A line marks terrain ``mountain_rise_m`` above the site, the "mountains" of
    :func:`lunacorder.validate.terrain_summary`.
    """
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, to_rgb
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from scipy.ndimage import gaussian_filter

    from .parameters import stretch

    ink, soft = "#191919", "#666666"
    layers = mask_invalid(np.stack([result.group_class[0].astype(np.float32), brightness, elevation_m]), valid)
    grid, transform, lon_res, lat_res = grid_to_equirectangular(lon, lat, layers)
    grid = np.where(grid == NODATA, np.nan, grid)
    cls, bright, height = grid
    km = np.pi * radius_km / 180.0
    left = (transform[0] - site.lon + 180.0) % 360.0 - 180.0
    kx = km * np.cos(np.deg2rad(site.lat))
    ny, nx = cls.shape
    top = (transform[3] - site.lat) * km
    extent = [left * kx, (left + nx * lon_res) * kx, top - ny * lat_res * km, top]
    x = extent[0] + (np.arange(nx) + 0.5) * lon_res * kx
    y = extent[3] - (np.arange(ny) + 0.5) * lat_res * km
    near = np.hypot(*np.meshgrid(x, y)) <= 1.5
    height = height - np.nanmedian(height[near])

    # Mineral panel: colours over a pale version of the brightness image
    pale = 0.74 + 0.24 * stretch(bright)
    rgb = np.dstack([pale] * 3)
    handles = []
    for i, (name, col) in enumerate(zip(result.material_names, colors)):
        if (cls == i + 1).any():
            rgb[cls == i + 1] = to_rgb(col)
            handles.append(Patch(color=col, label=name))
    rgb[~np.isfinite(cls)] = 1.0
    handles.append(Patch(color="0.88", label="No mineral detected"))

    aspect = (extent[3] - extent[2]) / (extent[1] - extent[0])
    legend_rows = -(-(len(handles) + 1) // 4)
    fig = plt.figure(figsize=(12, max(12 * 0.62 * aspect, 3.2) + 0.75 + 0.35 * legend_rows), facecolor="white",
                     layout="constrained")
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 2.05])
    ax_b, ax_h, ax_m = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])
    ax_b.tick_params(labelbottom=False)
    teal = LinearSegmentedColormap.from_list("height", ["#e6f7f3", "#00b894", "#003d33"])
    im = ax_b.imshow(bright, cmap="gray", extent=extent, interpolation="nearest",
                     vmin=np.nanpercentile(bright, 1), vmax=np.nanpercentile(bright, 99))
    ax_b.set_title("Reflectance at 1.58 µm", loc="left")
    hm = ax_h.imshow(height, cmap=teal, extent=extent, interpolation="nearest",
                     vmin=np.nanpercentile(height, 1), vmax=np.nanpercentile(height, 99))
    ax_h.set_title("Height above the site (m)", loc="left")
    where = "point" if site.source else "landing site"
    ax_m.imshow(rgb, extent=extent, interpolation="nearest")
    for ax, mappable in ((ax_b, im), (ax_h, hm)):
        bar = fig.colorbar(mappable, ax=ax, shrink=0.9, pad=0.02, aspect=18)
        bar.outline.set_visible(False)
        bar.ax.tick_params(labelsize=8, colors=soft, length=2)
    finite = np.isfinite(height)
    weight = np.maximum(gaussian_filter(finite.astype(float), 2), 1e-6)
    smooth = gaussian_filter(np.where(finite, height, 0.0), 2) / weight
    if (smooth[finite] > mountain_rise_m).any():
        for ax in (ax_h, ax_m):
            ax.contour(x, y, np.where(finite, smooth, np.nan), levels=[mountain_rise_m], colors=ink, linewidths=0.9)
        handles.append(Line2D([], [], color=ink, lw=0.9, label=f"{mountain_rise_m:.0f} m above the site"))
    for ax in (ax_b, ax_h, ax_m):
        ax.plot(0, 0, "o", ms=7, mfc=ink, mec="white", mew=1.6, zorder=5)
        ax.set(xlim=extent[:2], ylim=extent[2:], aspect="equal")
        ax.tick_params(labelsize=8, colors=soft, length=2)
        for spine in ax.spines.values():
            spine.set_color("#c2c2c2")
    if not site.source:  # elsewhere the minerals lie right at the point, and the title names it
        ax_m.annotate(site.name, (0, 0), xytext=(8, 7), textcoords="offset points", fontsize=10, fontweight="bold",
                      color=ink, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85), zorder=6)
    ax_m.set_xlabel(f"km east of the {where}", color=soft, fontsize=9)
    ax_m.set_ylabel(f"km north of the {where}", color=soft, fontsize=9)
    # Legend above the map in rows of four, kept out of the layout so that it cannot squeeze the maps
    ncols, rows = 4, -(-len(handles) // 4)
    by_row = [handles[r * ncols + c] for c in range(ncols) for r in range(rows) if r * ncols + c < len(handles)]
    ax_m.set_title("Minerals found", loc="left", pad=11 + 15 * rows)
    legend = ax_m.legend(handles=by_row, loc="lower left", bbox_to_anchor=(0, 1.005), ncols=ncols, frameon=False,
                         fontsize=9.5, borderaxespad=0.2, borderpad=0, handlelength=1.4, columnspacing=1.6)
    legend.set_in_layout(False)
    fig.get_layout_engine().set(h_pad=0.08, w_pad=0.06)
    if title:
        fig.suptitle(title, x=0.01, ha="left", fontsize=12, color=ink)
    fig.savefig(path, dpi=200)
    plt.close(fig)
    return path


def plot_projected_map(result: IdentificationResult, colors: list[str], lon: np.ndarray, lat: np.ndarray,
                       path: str | Path, background: np.ndarray | None = None, title: str = "",
                       resolution_m: float | None = None, radius_km: float = 1737.4,
                       valid: np.ndarray | None = None):
    """Publication figure on a lon/lat grid: mineral classes over albedo, lat/lon axes, scale bar
    (Moon radius 1737.4 km), north arrow and a legend with each mineral's share of the area."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgb
    from matplotlib.patches import Patch
    from matplotlib.patheffects import withStroke
    from matplotlib.transforms import offset_copy

    from .parameters import stretch

    layers = [result.group_class[0].astype(np.float32)]
    if background is not None:
        layers.append(background.astype(np.float32))
    stack = mask_invalid(np.stack(layers), valid)
    grid, transform, lon_res, lat_res = grid_to_equirectangular(lon, lat, stack, resolution_m)
    cls = grid[0]
    mapped = max(int((cls != NODATA).sum()), 1)
    rgb = np.ones((*cls.shape, 3))
    if background is not None:
        bg = np.where(grid[1] == NODATA, np.nan, grid[1])
        g = stretch(bg) * 0.8
        rgb = np.dstack([g, g, g])
        rgb[~np.isfinite(bg)] = 1.0
    handles = []
    for i, (name, col) in enumerate(zip(result.material_names, colors)):
        mask = cls == i + 1
        if mask.any():
            rgb[mask] = to_rgb(col)
            handles.append(Patch(color=col, label=f"{name} ({100 * mask.sum() / mapped:.1f} % of the area)"))
    x0, lat_top = transform[0], transform[3]
    extent = [x0, x0 + lon_res * cls.shape[1], lat_top - lat_res * cls.shape[0], lat_top]
    lat_mid = 0.5 * (extent[2] + extent[3])

    fig, ax = plt.subplots(figsize=(7, 10))
    ax.imshow(rgb, extent=extent, interpolation="nearest",
              aspect=1.0 / max(np.cos(np.deg2rad(lat_mid)), 1e-3))
    ax.set_xlabel("Longitude (°E)")
    ax.set_ylabel("Latitude (°N)")
    ax.grid(color="0.5", lw=0.3, alpha=0.6)
    ax.set_title(title or "Best-matching material", loc="left", fontsize=11)
    halo = [withStroke(linewidth=3, foreground="white")]  # readable on dark and bright ground

    # Scale bar: ~20 % of the map width, rounded to a nice number of km
    km_per_deg_lon = np.pi * radius_km / 180.0 * np.cos(np.deg2rad(lat_mid))
    width_km = (extent[1] - extent[0]) * km_per_deg_lon
    nice = [1, 2, 5, 10, 20, 25, 50, 100, 200, 500]
    bar_km = max([n for n in nice if n <= 0.25 * width_km] or [nice[0]])
    bar_deg = bar_km / km_per_deg_lon
    bx = extent[0] + 0.05 * (extent[1] - extent[0])
    low = offset_copy(ax.get_xaxis_transform(), fig, y=9, units="points")  # x in degrees, y just above the frame
    ax.plot([bx, bx + bar_deg], [0, 0], transform=low, color="k", lw=4, solid_capstyle="butt",
            path_effects=[withStroke(linewidth=7, foreground="white")])
    ax.annotate(f"{bar_km} km", (bx + bar_deg / 2, 0), xycoords=low, xytext=(0, 5), textcoords="offset points",
                ha="center", va="bottom", fontsize=9, path_effects=halo)

    # North arrow in the upper right corner, its size in points (map is north-up by construction)
    def corner(down):
        return offset_copy(ax.transAxes, fig, x=-14, y=-down, units="points")

    ax.annotate("", xy=(1, 1), xycoords=corner(5), xytext=(1, 1), textcoords=corner(28),
                arrowprops=dict(arrowstyle="-|>", color="k", lw=1.6, path_effects=halo))
    ax.text(1, 1, "N", transform=corner(28), ha="center", va="top", fontsize=10, fontweight="bold", path_effects=halo)
    if handles:
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return path
