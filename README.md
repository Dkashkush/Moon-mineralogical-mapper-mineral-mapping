# lunacorder

**Tetracorder-style mineral identification for Chandrayaan-1 Moon Mineralogy Mapper (M3) data, in pure Python.**

`lunacorder` turns an M3 Level-2 reflectance scene into mineral maps the way USGS
[Tetracorder](https://github.com/PSI-edu/spectroscopy-tetracorder) does. It
fits the diagnostic absorption features of reference minerals to every pixel and maps
**fit**, **band depth** and **fit × depth** per mineral, plus a best-match map per
group. It adds two things Tetracorder lacks: **per-pixel depth uncertainty** and
**map-projected GeoTIFFs** that open directly in QGIS or ArcGIS.

| | Tetracorder | lunacorder |
|---|---|---|
| Language / install | Fortran + davinci, Linux only | `pip install`, runs anywhere incl. Google Colab |
| Rules (expert system) | command files | readable YAML ([`lunar_m3.yaml`](src/lunacorder/data/lunar_m3.yaml)) |
| Outputs | fit, depth, fit×depth, group maps | same, plus 1σ depth uncertainty, ambiguity margin, GeoTIFF |
| Library | specpr | USGS splib07a ASCII, RELAB `.tab`, any 2-column text |

![Mineral map of the Apollo 17 landing site](docs/figures/apollo17_M3G20090107T011405.png)

*The Apollo 17 landing site. High-Ca pyroxene (orange) lies on the basalt floor of the valley and low-Ca
pyroxene (blue) on the mountains around it, which is what the returned samples show.*

## Checked against the Apollo samples

| Site | The samples say | Map within 3 km of the lunar module |
|---|---|---|
| Apollo 11 | high-Ca pyroxene | high-Ca 93 %, low-Ca 1 % |
| Apollo 12 | either pyroxene | high-Ca 100 % in one strip; in the other 20 % high-Ca and 17 % low-Ca, mostly unclear |
| Apollo 14 | low-Ca pyroxene | low-Ca 99 % and 91 %, no high-Ca |
| Apollo 15 | either on the plain, low-Ca on the mountains | plain mostly high-Ca, mountains mostly low-Ca |
| Apollo 16 | no high-Ca pyroxene, no olivine | nothing detected |
| Apollo 17 | high-Ca pyroxene on the valley floor | high-Ca 55 % and 81 %, low-Ca 4 % and 0 % |

Strips taken while M3's detector was warm. Two figures are two strips. Apollo 17 was used to set the rules,
and Apollo 11, 12, 14 and 15 were not. Strips from the cold periods are not reliable for telling the two
pyroxenes apart. The full results, including the failures, are in [`docs/VALIDATION.md`](docs/VALIDATION.md).

**Which names can be trusted?** Every named pixel has a margin: how much better the winning mineral fits than the
runner-up. Where it was 0.03 or more, a second orbit over the same ground gave the same pyroxene in 93–98 % of
the cells. Below that, the map says "pyroxene" but not reliably which one.

## Status

Version 0.2, under active development. The two pyroxenes have been checked at all six Apollo landing
sites. Olivine, plagioclase, glass and Mg-spinel have only been checked for being *absent* there, so
treat detections of those minerals as candidates and look at their spectra.

## What it produces

For a scene `m3g20090607t025544_v01` the `map` command writes:

| File | Content |
|---|---|
| `*_groups.img` / `*_groups_map.tif` | best-matching material per pixel, its fit × depth, and the margin (trust the name from 0.03 up) |
| `*_fit_depth.img` / `*_fit_depth_map.tif` | Tetracorder fit × depth image for every material |
| `*_fit.img`, `*_depth.img`, `*_sigma.img` | shape fit, fitted band depth and 1σ depth uncertainty per material |
| `*_parameters.img` / `*_parameters_map.tif` | IBD1000, IBD2000, IBD1250, R1580 |
| `*_mineral_map.png` | quick-look class map |
| `*_spectra.png` | M3 spectra of the strongest detections vs. fitted reference, per feature |
| `*_ibd.png` | standard M3 IBD colour composite |
| `*_samsid.img`, `*_lsma.img`, `*_cem.img` | SAM + SID matches, LSMA fractions + RMSE, CEM scores (independent cross-checks) |
| `*_consensus.img` / `*_consensus_map.tif` | how many of SAM+SID, LSMA and CEM agree with feature fitting (0–3) |
| `*_crosscheck.csv` | agreement between methods per mineral (CONFIRMED / PARTLY / UNCONFIRMED) |
| `*_mineral_map_projected.png` | publication map: lat/lon grid, scale bar, north arrow, legend |
| `*_summary.csv`, `*_run.json` | detections per mineral and how many names are clear; every setting, band and reference used |
| `*_methods.md` | draft methods paragraph written from the settings actually used |

`.img` files stay in the sensor's image geometry. `*_map.tif` files are resampled to an
equirectangular grid in the Moon 2015 geographic CRS (R = 1737.4 km).

## Quick start

```bash
pip install "lunacorder[geo] @ git+https://github.com/Dkashkush/Moon-mineralogical-mapper-mineral-mapping"

# 1. Convolve lab spectra to *your scene's own* band centres
lunacorder build-library \
    --scene-header M3_Project/m3g20090607t025544_v01_rfl.hdr \
    --usgs ASCIIdata_splib07a.zip --relab Relab_lunar_mineral_spectra.zip \
    --out m3_library.npz

# (optional) cut a small, shareable test area: ~18 MB for 150 lines
lunacorder subset --folder M3_Project --scene m3g20090607t025544_v01 --rows 3000:3150 --out test_area/

# 2. Map a window of the scene (rows are along-track lines)
lunacorder map --folder M3_Project --scene m3g20090607t025544_v01 \
    --library m3_library.npz --rows 3000:4500 --out results/

# 3. Check a strip that covers an Apollo landing site against the returned samples
lunacorder validate --folder M3_Apollo17 --scene M3G20090107T011405_V01 \
    --library apollo17_library.npz --site apollo17 --out validation/
```

To run on Google Colab, open [`notebooks/lunacorder_colab.ipynb`](notebooks/lunacorder_colab.ipynb).
Its first cell clones the code and imports it directly (about 10–20 s) rather than pip-installing it:

```python
!git clone -q --depth 1 https://github.com/Dkashkush/Moon-mineralogical-mapper-mineral-mapping /content/lunacorder
import sys; sys.path.insert(0, '/content/lunacorder/src')
!pip install -q rasterio   # only needed for GeoTIFF output
```

### Data you need

* **M3 L2 scene**: find one in the [PDS Orbital Data Explorer](https://ode.rsl.wustl.edu/moon/), then
  `lunacorder download --strip M3G20090107T011405 --folder M3_Project` gets its files from NASA's archive (about
  1.5 GB). By hand, you need `*_rfl.img/.hdr` (reflectance, Level 2), plus `*_loc.img/.hdr` (coordinates) and
  `*_obs.img/.hdr` (geometry) from the Level 1B product of the same scene. The L1B version number
  may differ (e.g. `_V03_LOC` next to `_V01_RFL`); it is matched automatically.
* **Reference spectra:** [USGS splib07a](https://doi.org/10.5066/F7RR1WDJ) ASCII data, and
  optionally [RELAB](https://sites.brown.edu/relab/) lunar sample spectra.

## How it works

1. **Read** the scene through memory maps. Data type, fill value, interleave, wavelengths,
   bad-band list and LOC/OBS band order all come from the headers, never from assumptions.
2. **Calibrate.** Remove detector stripes and apply the M3 team's ground-truth correction, which the
   archived files do not include.
3. **Convolve** every lab spectrum to the scene's bands using the exact global-mode
   response. The L2 header records which native ~12 nm channels were summed into each
   band, and the code uses that record.
4. **Identify.** For each material's diagnostic features:
   * remove a local continuum,
   * fit the reference feature by least squares,
   * compute fit (shape correlation), band depth and 1σ uncertainty,
   * check absent-feature rules (for example, olivine must *not* show a 2 µm band),
   * in each group, keep the passing material with the highest fit, unless the other pyroxene fits better
     and only just misses a limit. Then the pixel stays unnamed.
5. **Cross-check** with SAM + SID, LSMA and CEM, and count per pixel how many agree.
6. **Write** image-geometry stacks, map-projected GeoTIFFs, figures, a JSON run log and a
   draft methods paragraph.

Errors found in this project's earlier notebooks, and how they were fixed, are listed in
[`docs/CORRECTIONS.md`](docs/CORRECTIONS.md).

The full method, equations and references are in [`docs/METHOD.md`](docs/METHOD.md).

### Minerals in the built-in lunar expert system

Olivine · low-Ca pyroxene · high-Ca pyroxene · crystalline plagioclase (1.25 µm) ·
Mg-spinel · Fe-bearing volcanic glass (when a glass reference such as RELAB 74220 is in the
library). Ilmenite and other opaque phases have no diagnostic NIR bands and cannot be
identified by feature fitting.

## Validation

Every test runs in CI (`pytest`). Header parsing, data types, band naming and the
channel-binning table are checked against the **real PDS headers** of scene
`m3g20090607t025544_v01` (`tests/data/real_headers`). On a synthetic M3-format scene (85 global-mode bands, BIL
float32, −999 fill, PDS header quirks) built from known absorption bands:

| Gaussian noise (σ, reflectance ≈ 0.12–0.22) | Olivine | LCP | HCP | Plagioclase | Mg-spinel | False positives (featureless) |
|---|---|---|---|---|---|---|
| 0.002 | 100 % | 100 % | 100 % | 100 % | 100 % | 0 % |
| 0.004 | 100 % | 100 % | 100 % | 88 % | 100 % | 0 % |
| 0.008 | 98 % | 96 % | 96 % | 4 % | 97 % | 0 % |

These synthetic bands are 12–40 % deep, far deeper than in lunar soil, so the table tests the arithmetic and
not the detection of weak bands on the Moon. Plagioclase, the weakest, drops out first as noise increases:
the tool reports nothing rather than guessing.

`lunacorder validate --site apollo17 ...` maps the area around an Apollo landing site and reports:
1. detections near the site against the minerals in the returned samples;
2. where there is relief, the plain against the mountains beside it;
3. false alarms on featureless versions of the real pixels (0.00 % for every mineral at all six sites);
4. how the detected area changes with the limits in use.

[`docs/VALIDATION.md`](docs/VALIDATION.md) has the results for 21 strips over the six sites.

Still to do on real data:
* compare with published detections where the other minerals *are* present: Mg-spinel at Moscoviense
  (Pieters et al., 2011), olivine around Copernicus and Aristarchus, and pure anorthosite in the Orientale
  rings;
* run Tetracorder itself on the same scene and compare.

## Development

```bash
pip install -e ".[dev]"
pytest
ruff check src tests
```

## License

MIT
