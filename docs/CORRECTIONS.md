# Corrections to the earlier notebooks and conversation summaries

The project began as Colab notebooks (`M3_Mineral_Mapping_*.ipynb`, `Step1/Step2*.py`)
and two conversation summaries (`M3_Mineral_Mapping_Conversation*.pdf`). This file lists
every statement or code behaviour from those sources that turned out to be wrong, what is
actually true, and how `lunacorder` handles it. Items marked **verified** were checked
against the real PDS headers of scene `m3g20090607t025544_v01` (kept in
`tests/data/real_headers/` and tested in CI).

## Data format

| Earlier claim or code | What is true | Handling |
|---|---|---|
| L2 reflectance is int16, divide by 30000 (`step0_read_m3.py`, FINAL notebook text) | **Verified:** float32 (`data type = 4`) | data type read from header; integer reflectance is refused rather than scaled by a guessed factor |
| Fill value −32768 | **Verified:** `data ignore value = -999.0` | read from header |
| LOC band 0 = latitude | **Verified:** `band names = {Longitude, Latitude, Radius}` | selected by band name |
| LOC is float32 | **Verified:** float64 (`data type = 5`) | data type read from header |
| OBS band 0 = incidence, 1 = emission, 2 = phase (FINAL notebook) | **Verified:** 1 = To-Sun Zenith (incidence), 3 = To-M3 Zenith (emission), 4 = Phase. The wrong indices masked 100 % of pixels | selected by band name |
| Header named `*_loc.img.hdr` | PDS uses several patterns (`*_loc.hdr`, `*_loc_img.hdr`, upper case) | all tried, case-insensitive |

## Wavelengths and band response

| Earlier claim | What is true | Handling |
|---|---|---|
| 85 global bands end at 2267.74 nm; an "86th band" is a bug | **Verified:** the 85 bands run 460.99–2976.20 nm. The hard-coded list ending at 2268 nm put the library on the wrong grid, which caused the spectral mismatch seen in the validation plots | wavelengths always read from the scene header, and identification refuses a library whose wavelengths differ by > 2 nm |
| "83 usable bands, 540–2268 nm" | **Verified:** bbl removes bands 1–2. Excluding thermally affected bands beyond 2500 nm leaves **71 bands, 541–2497 nm** | `good_bands()` = bbl ∩ 540–2500 nm |
| IBD2 upper shoulder moved to 2248 nm "because M3 ends at 2268 nm" | premise false (see above) | IBD2000 continuum uses 1530–1590 and 2450–2500 nm |
| FWHM polynomial "fitted to Green et al. (2011) Table A1", 20.6–45.8 nm | **Verified contradiction:** the header lists 256 native channels of FWHM 12.2–12.8 nm; each global band is the average of 2 or 4 of them (`global channel number`). The polynomial does not describe this | band response built from the header's native channels |
| Single Gaussian with FWHM 20 / 40 nm | an approximation of the above | used only as a fallback when the header lacks the channel table |

## Methods

| Earlier behaviour | Problem | Handling |
|---|---|---|
| LSMA on continuum-removed spectra | linear mixing is only defined for reflectance | LSMA on reflectance with a shade endmember; fractions reported as apparent |
| Endmembers = average of several continuum-removed library spectra | averaging different compositions smears band positions | SAM/SID compare individual spectra; LSMA/CEM use the spectrum feature fitting selected most often |
| Endmember = library spectrum with the highest mean reflectance ("freshest") | brightness depends on grain size and measurement, not freshness | data-driven choice (above) |
| CEM scores min-max rescaled; top 1 % = detections | always flags 1 % of pixels, even when the target is absent | CEM on continuum-removed spectra; detection needs score ≥ 0.5 and robust z ≥ 3 (tested with an absent target) |
| SAM/SID full matrix for the whole scene | ~13 GB for 5.4 M pixels × 600 spectra | processed in chunks |
| SAM/SID/LSMA classes treated as detections | they always return some spectrum, even for featureless pixels | used only as cross-checks of feature fitting (consensus 0–3) |
| "BD1900 = H₂O/OH" | lunar OH/H₂O is identified at ~2.8–3.0 µm (Pieters et al., 2009); 1.9 µm on the Moon is dominated by pyroxene | not produced |
| "R730/R1580 separates olivine from pyroxene" | no support found for this ratio | not produced; IBD1000/IBD2000 and feature fitting are used |
| Photometric masks: emission > 30°, phase > 90° | reasonable options, but with the wrong OBS indices they masked everything | available as `max_emission` / `max_phase` (off by default); incidence > 85° masked by default |
| Savitzky–Golay (7 bands) before all analysis | on M3's 20/40 nm spacing, 7 bands spans 140–280 nm, which can flatten narrow features | applied only to the SAM/SID/CEM input, identically to pixels and references; feature fitting uses unsmoothed data |

## Found on the first real-data run (lines 3000–3149 of m3g20090607t025544_v01)

| Problem | Evidence | Handling |
|---|---|---|
| 613 of 2,196 library rows were USGS `errorbars_for_*` files | library listing | skipped by the reader; dropped automatically when older libraries are loaded |
| Along-track detector stripes produced false band depths | IBD maps striped | cross-track destriping (METHOD §1) |
| Weakly pyroxene-bearing soil labelled Mg-spinel | 84 pixels; their 1 µm band (0.013) was as deep as in LCP pixels | relative absent-band rule (`max_ratio` 0.25), spinel `min_fit` 0.90 |
| An undetected material's first reference became an LSMA/CEM endmember | a featureless lab glass "explained" every pixel | endmembers only for detected materials, plus a scene-median background endmember |

## Found in the full code and literature review (v0.1.2)

Checked against the real test area (lines 3000–3149 of m3g20090607t025544_v01) where possible.

| Problem | Evidence | Handling |
|---|---|---|
| SAM/SID thresholds never rejected anything | on continuum-removed spectra, all real pixels were ≤ 0.023 rad and SID ≤ 0.0002, far inside 0.10 / 0.04; featureless nulls matched *better* (0.002 rad) than real pixels | SAM/SID on band-depth spectra (1 − CR); limits 0.35 rad / 1.0; no null passes |
| SAM/SID used only 14 % of the library | band 2497 nm is empty for 86 % of lab spectra (ASD stops at 2500 nm), and only complete rows were compared, so all ASD spectra were silently skipped | bands missing from > 5 % of the library are dropped for the whole-spectrum methods (1,742 of 1,843 spectra now usable) |
| Pixels smoothed, library not | SAM/SID compared smoothed pixels with unsmoothed references (its own docstring requires identical processing); CEM got smoothed pixels but unsmoothed targets | identical smoothing and continuum removal for pixels, references and CEM targets |
| SAM/SID matched lunar soils, not minerals | with RELAB soils in the library, mature-soil pixels matched "Standard lunar mix" etc., which confirms nothing about a mineral | SAM/SID compare with the materials' reference spectra only |
| Masked pixels written as "nothing detected" | fill and high-incidence pixels had class 0 and fit × depth 0, indistinguishable from analysed pixels with no detection in the maps and GeoTIFFs | written as NODATA (−9999) |
| Nearly band-free references used | e.g. Anorthite GDS28 (1.25 µm depth 0.25 %), Bytownite HS105.1B (0.19 %), Cr-diopside with a 0.28 % 2 µm band | references need each feature ≥ 2 % deep (`min_reference_depth`) |
| RELAB 74001 used as a glass reference | 74001's black beads are the crystallised (olivine + ilmenite) equivalent of the 74220 orange glass | removed from the glass references |
| ÷30000 fallback for integer reflectance | kept a scale factor this project had already shown to be wrong | integer reflectance is refused with an explanation |
| Apollo 16 treated as independent ground truth | the M3 ground-truth correction was derived from Apollo 16 soil 62231 | flagged in `sites.py` and METHOD §1. *This review also claimed that the L2 files already include the correction. They do not; see below* |
| Methods paragraph omitted destriping | destriping (on by default) changes the data but was not reported | added to `*_methods.md` |
| Cross-check labels GOOD/REVIEW/POOR | "POOR" suggested a wrong detection, but weak soil bands are simply hard to confirm by whole-spectrum methods | CONFIRMED / PARTLY / UNCONFIRMED |

Unchanged on the real test area: 20.2 % low-Ca pyroxene detections, 0.00 % false alarms for
every material on featureless nulls.

## Found by checking against the Apollo samples (v0.2.0)

Version 0.1.2 found no high-Ca pyroxene on the Apollo 17 valley floor, which is made of high-Ca basalt.
[VALIDATION.md](VALIDATION.md) has the results at all six landing sites and the effect of each change.

| Problem in v0.1.2 | Evidence | Handling |
|---|---|---|
| The 2 µm band helped to choose between the pyroxenes | M3's calibration leaves a false 2 µm band in warm strips and removes part of the real one in cold strips; with the 1 µm band alone, high-Ca pyroxene on the valley floor rose from 0 to 32 and 43 % in two strips | the 2 µm band must be present but has weight 0 |
| The ground-truth correction was missing | METHOD §1 and `sites.py` said the L2 files include it. The archive's own documentation says they do not (M3 Archive SIS, section 2.5.4.1) | applied by default, chosen by date (`--ground-truth`) |
| Best match chosen by fit × depth | Tetracorder uses the highest fit; fit × depth is only one of its products | highest fit, for references and for materials |
| Features weighted by reference depth | Tetracorder weights them by band area | band area, unless the rules set weights |
| The worse-fitting pyroxene could be named | the limits were applied before the fits were compared, as in Tetracorder. In the June strip at Apollo 12, 44 % of the pixels were called low-Ca; in 62 % of those, high-Ca fitted better but its band was just under the depth limit | such pixels are left unnamed. Two orbits over Apollo 12 now give the same name in 84 % of the cells instead of 54 % |
| The margin ignored a mineral that had just missed a limit | it read 1.0, "no doubt at all", in just those pixels | the other pyroxene always counts; names are called clear from 0.03 up |
| Limits of 3 % depth and 0.85 fit for the 1 µm minerals | average mature highland soil already has a 3.4 % deep 1 µm band once corrected | 5.5 % and 0.90 |
| Pigeonite used as a low-Ca reference | its band (953–1030 nm) overlaps both groups; it labelled the whole valley floor low-Ca | removed |
| Only terrestrial pyroxenes as references | returned lunar samples in the same library match the soil better | samples 24085, 76015, 67701 and 60019 added |
| "No Mg-spinel: PASS" in the validation report | spinel had been skipped for lack of a reference, so it could not have been found | reported as NOT TESTED |
| A handful of pixels counted as "present" | any detection above 0 % passed | present needs at least 5 % of the pixels, absent less than 1 % |
| Streaks left after destriping | single columns off by up to 4 points of band depth, because their response drifts along the strip | second, local destriping step (METHOD §1) |
| Edge columns of the first test area blamed on the detector | 30 % low-Ca pyroxene in columns 270–303 against 9 % elsewhere had been called an artefact. With both destriping steps the patch is still there, and the ground gets darker as the band gets deeper, which destriping cannot cause | probably real; only one strip covers it, so not confirmed |

## Found by testing where the other minerals occur (v0.3.0)

Olivine, plagioclase, Mg-spinel and glass had only been checked for being absent. [VALIDATION.md](VALIDATION.md) has the tests, and
[TEST_PLAN.md](TEST_PLAN.md) what was expected beforehand.

| Problem in v0.2.0 | Evidence | Handling |
|---|---|---|
| Lunar olivine named glass or pyroxene | returned olivine from 72415 and 15555, in the laboratory and mixed into real M3 pixels | the 2 µm band is compared with the 1 µm band |
| No Mg-spinel reference in any library | the mineral was skipped with a warning | 40 lunar references come with the package; no other library is needed |
| Weak olivine missed | bands of 3–5 % at the Moscoviense craters | depth limit 3 % |
| Glass and pyroxene in a patchwork on one deposit | Aristarchus Plateau: 24 and 37 % glass, the rest high-Ca pyroxene | a tolerance of 0.04 in fit for glass, as Tetracorder has between classes |
| Noisy single pixels named Mg-spinel | cold strips at the Apollo sites | minimum fit 0.95 |
| Olivine named plagioclase | olivine from 15555 mixed into a cold strip | the 1.25 µm band must be more than a shoulder of a 1 µm band |
| "Mg-spinel 38 %" in the sensitivity table of the Apollo 17 report | the table left out the band rules | it now follows every rule |
| Correct detections called "UNCONFIRMED" | where minerals are certain, the other three methods agree in 0.1 to 0.4 of 3 cases | the label is gone; the file compares SAM+SID inside and outside the mapped area |
| An interrupted download could not be continued | the archive sometimes sends nothing for a request that starts far inside a large file | after two failures the file is read from its beginning |

Two mistakes of the test itself are recorded in the plan: a strip said to be off by "about 20 km" is off by 37 km, and the point used for
Sulpicius Gallus was the crater, not the deposit.

## References to re-check

Several reference entries in the conversation summaries pair an author and year with the
wrong title or subject. For example, the summaries give Besse et al. (2013, Icarus 222) a
Marius Hills title, and Mustard et al. (2011, JGR 116, E00G12) a "highland crust" title,
but as far as I know those papers are about M3 photometric correction and Aristarchus crater respectively.
Check every reference against the publisher's record before citing it; do not copy the
reference lists from those summaries.
