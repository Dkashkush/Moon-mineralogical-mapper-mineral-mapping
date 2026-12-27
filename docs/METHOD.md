# Method

This document describes exactly what `lunacorder` computes, so it can be cited and
reproduced. Every run also writes a `*_run.json` recording the bands, thresholds and
reference spectra that were actually used.

## 1. Input data

M3 Level-2 global-mode reflectance (Green et al., 2011; Clark et al., 2011; Besse et
al., 2013), 85 bands from 461 to 2976 nm. Data type, fill value (`data ignore value`,
−999 in current PDS products), interleave and wavelengths are read from each ENVI header.

* **Bands used.** The header's bad-band list removes bands 1–2. Bands beyond 2500 nm are
  also excluded by default, because residual thermal emission remains after the L2 thermal
  correction (Clark et al., 2011; Li & Milliken, 2016). The default range is 540–2500 nm
  (71 bands).
* **Coordinates.** The LOC file band order is longitude, latitude, radius (M3 Archive SIS),
  stored as float64 (unlike RFL and OBS, which are float32). Bands are selected by their
  header `band names`, with the SIS order as the fallback.
* **Geometry.** The OBS file's to-sun zenith is the incidence angle. Pixels with incidence
  above 85° are masked by default (`--max-incidence`). L2 reflectance is already
  photometrically normalised to i = 30°, e = 0°, g = 30°, so no further photometric
  correction is applied.
* **Ground-truth correction.** The archived L2 files do *not* include the M3 team's last
  calibration step; users apply it themselves (M3 Archive SIS, section 2.5.4.1, step 5, Table 2-7).
  `lunacorder` does so by default (`--ground-truth auto`). It multiplies each band by the factor for a
  *cold* or a *warm* detector, chosen by the date in the scene ID. Without this step the 1 µm band
  of lunar soil is about 2 points too shallow, as much as the bands to be detected. Two limits remain:
  * **All factors are 1.0 beyond about 1500 nm.** There, warm strips show a false broad band near
    2 µm (about 2.5 % deep in mature highland soil), and cold strips lack part of the real one.
  * **The factors were derived from Apollo 16 soil 62231**, so agreement at Apollo 16 is partly
    built in. Other sites are better tests (see [VALIDATION.md](VALIDATION.md)).
* **Warm or cold.** Cold strips (19 Jan–14 Feb, 15–27 Apr and 12 Jul–16 Aug 2009) usually have 1 µm bands
  1–2 points shallower than warm strips over the same ground. They miss pyroxene and do not
  separate low-Ca from high-Ca reliably. Every run on one prints a warning and records it in `*_run.json`.
* **Position.** The spacecraft lost its second star tracker in mid-May 2009 (M3 Archive SIS, Table 2-2).
  Images taken after that were up to 4 km away from earlier ones over the same ground.

### Cross-track destriping

M3 is a pushbroom imager: every image column comes from one detector element, and small
differences in spectral response between elements create along-track stripes. They are removed in two
steps. Both work on each pixel's spectral *shape* (the pixel divided by its own mean over the good
bands), so brightness is preserved.

1. **Whole strip.** The median shape of each column is compared with the scene median, and the ratio
   gives a per-column, per-band gain. By default it comes from about 1,000 lines spread over the
   strip, so local geology averages out.
2. **Local streaks.** Columns drift along a strip, so step 1 leaves streaks. In blocks of 200 lines,
   each pixel is compared with a running median over its 21 neighbours *on the same line*. The median
   of that ratio down the column is its remaining gain, interpolated between blocks.

At the Apollo 17 site, step 2 cut the column-to-column jitter in 1 µm band depth from 0.35–0.59 to
0.10–0.15 percentage points in four strips. The method and block length were chosen only by how well
different orbits agree over the same ground, not by which minerals come out: the scatter between orbits
fell in all 15 pairs of strips compared at Apollo 15, 16 and 17.

Step 2 also removes real features that are narrower than about 10 columns *and* run along the track for
more than about 100 lines. Neither step removes broad trends: band depth can still differ by about
1 point between the two sides of an image. Destriping can be disabled (`--destripe none`), or step 1 can
use the mapped window only (`--destripe window`).

## 2. Reference library

Laboratory spectra are resampled to the scene's own band centres λᵢ:

R̂(λᵢ) = Σⱼ gᵢ(λⱼ) R(λⱼ) Δλⱼ / Σⱼ gᵢ(λⱼ) Δλⱼ,  with gᵢ(λ) = Σₖ exp[−(λ − λₖ)² / 2σₖ²] over the native channels k of band i, and σₖ = FWHMₖ / 2√(2 ln 2).

* **Band response.** Global-mode bands are averages of 2 or 4 native target-mode channels
  (Green et al., 2011). The L2 header lists every native channel's centre and FWHM
  (`target wavelengths`, `target fwhm`, ≈12.2–12.8 nm) and the global band it belongs to
  (`global channel number`). When those fields are present, each band's response is the
  sum of its channels' Gaussians. This is the exact, flat-topped response, not a single wide
  Gaussian. For scene m3g20090607t025544_v01 the member-channel centres reproduce the
  global band centres to within 0.005 nm. If the table is missing, a single Gaussian with
  FWHM equal to the local band spacing (20 or 40 nm) is used instead. On synthetic features
  the two differ by < 0.1 % of the continuum for broad (σ = 150 nm) bands and by up to ≈1 %
  for narrow (σ = 15–30 nm) bands.
* **Coverage.** A band is left empty unless ≥ 95 % of its response-function weight falls on
  valid lab samples. Spectra must cover ≥ 90 % of the analysis range to be kept. Most USGS
  spectra were measured with an ASD spectrometer that stops at 2500 nm, while M3's last used
  band (2497 nm, 40 nm wide) extends beyond it, so that band is empty for ~86 % of the library.
  Feature fitting handles this per reference (continuum anchors use only the bands the
  reference covers). The whole-spectrum methods (§5) drop any band missing from > 5 % of the
  library.
* **Reference quality.** A reference is used for a material only if each diagnostic feature
  is at least `min_reference_depth` (default 0.02) deep in it. Several splib07a plagioclase
  spectra (Fe-poor or very fine-grained) have 1.25 µm bands of 0.2–1 %. Such a band defines
  no usable shape, and scaling it up to a pixel's depth mostly fits noise.
* **Lunar references.** 40 spectra come with the package
  ([`lunar_references.csv`](../src/lunacorder/data/lunar_references.csv)) and are added to every library, unless it
  already has them. They are from the RELAB facility at Brown University, in the public domain
  ([PDS Geosciences Node](https://doi.org/10.17189/1519032)):

  | Mineral | Spectra | Samples |
  |---|---|---|
  | Low-Ca pyroxene | 12 | rock 76015, soil 67701, breccia clast 60019 |
  | High-Ca pyroxene | 5 | Luna 24 mare soil 24085 |
  | Olivine | 5 | dunite 72415, troctolite 76535, mare basalt 15555 |
  | Plagioclase | 7 | anorthosites 15415, 60025, 65315 and 69955, highland soil 62241 |
  | Volcanic glass | 3 | orange glass 74220 and 74002, green glass 15401 |
  | Mg-spinel | 8 | synthetic and natural spinels, pure and mixed with plagioclase, measured as lunar analogues (Jackson et al., 2014; Cheek & Pieters, 2014) |

  **They are enough on their own.** At the Apollo sites and the published mineral places, the 40 spectra alone and a
  library of 1,866 name the same mineral in 98 to 100 % of the pixels that both name. The larger library names slightly
  more pixels, most of all on the Apollo 17 valley floor in June (82 against 68 %).
* **Consistency check.** The library is always built from the scene header. Identification
  refuses to run if library and scene wavelengths differ by more than 2 nm.

## 3. Feature fitting (after Clark et al., 1990, 2003)

Each diagnostic feature *f* is defined by a left and a right continuum interval, both in nm.
Let L and R be the bands inside those intervals. The continuum is the straight line through
(mean λ_L, mean ρ_L) and (mean λ_R, mean ρ_R). The fitted window W runs from the first band
of L to the last band of R.

For both the observed spectrum *o* and the reference *r*, define y = o/c − 1 and x = r/c − 1.
Then:

* **Scale** (least squares through the continuum): b = Σ xy / Σ x²
* **Fit:** F = Pearson correlation of x and y over W. F is set to 0 when b ≤ 0.
* **Band depth:** D = b · D_ref, where D_ref = max(−x) is the reference's own band depth.
* **Uncertainty:** σ_D = D_ref · √[ Σ(y − bx)² / ((n − 1) Σ x²) ].

A material with several features combines them with weights wₖ that add up to 1:

F = Σ wₖFₖ,  D = Σ wₖDₖ,  σ_D = √Σ (wₖσ_D,k)²

By default wₖ is proportional to the area of the reference's absorption band, as in Tetracorder. The
expert system can set the weights instead, and does so for the two pyroxenes: the 1 µm band has weight 1
and the 2 µm band weight 0. The 2 µm band must be there (b > 0), but it does not affect the fit or the
depth, because M3's calibration distorts it (§1). **For pyroxenes, fit and depth therefore describe the
1 µm band only.** At the Apollo 17 site this was the most important rule; see the one-at-a-time test in
[VALIDATION.md](VALIDATION.md).

Each reference spectrum of a material is evaluated separately. The material takes the passing reference
with the **highest fit**, and that reference is recorded in the `best_reference` output. **Fit × depth**
is written as a product, as Tetracorder does, but it decides nothing.

### Detection rules

A material is detected when all of the following hold:

* F ≥ `min_fit`, D ≥ `min_depth` and D/σ_D ≥ `min_snr`;
* b > 0 for every feature, and each feature meets its own `min_fit` if one is set;
* every **absent** feature has a fitted depth ≤ `max_depth`, and, where `max_ratio` is set,
  ≤ `max_ratio` × the material's fitted depth. Mature lunar soil has shallow bands
  everywhere, so an absolute limit alone is too permissive. For Mg-spinel the 1 µm band must
  be < 25 % of the 2 µm band depth (Pieters et al., 2011 describe spinel as having essentially
  no 1 µm band). On the real test area, the absolute rule alone gave 84 "spinel" pixels whose
  spectra were weakly pyroxene-bearing soil; the ratio rule removes them;
* where `or_max_ratio` is set, that limit rises with the material's own band. Olivine may show a 2 µm band of
  up to 3 %, or up to 20 % of its 1 µm band if that is more, because returned lunar olivine has a trace of pyroxene
  beside a very deep band;
* every **present** band is at least `min_ratio` × as deep as the first feature. Pyroxene needs a 2 µm band at least
  20 % as deep as its 1 µm band, glass 25 %. In laboratory spectra the ratio is 0.25 or more for lunar pyroxene, 0.30
  or more for glass and 0.20 or less for olivine. In M3 pixels named pyroxene at the Apollo sites, 95 % have 0.23 or
  more. Tetracorder calls this a feature-ratio constraint. Only the depth of the band is used, not its position,
  which M3's calibration shifts.

The depth of an absent or present band is not the noisy single-band minimum. It is the least-squares
amplitude of a half-sine band template spanning that window's continuum. Fitting all bands
at once suppresses noise: on the synthetic benchmark, the single-band version wrongly
rejected 36–83 % of genuine olivine and spinel pixels at σ = 0.004.

Within each group, the detected material with the **highest fit** wins, as in Tetracorder: the shape of a
band says which mineral it is, its depth only how strong the band is.

**Rivals.** Low-Ca and high-Ca pyroxene are identified from the same bands, so the better fit has to decide
between them. Tetracorder applies the limits first and compares the fits of whatever is left (version 6.00
source, `tp1mat.r` and `tp1all.r`). If the better-fitting pyroxene has a band just below the depth limit,
the pixel then gets the name of the *other* one. `lunacorder` leaves such a pixel unnamed. The rule holds for
any materials of one group with the same feature windows.

**Margin.** (F_best − F_second) / F_best, where F_second is the best fit among the other detected materials
and any rival that shows the band, detected or not. A name is called **clear** from a margin of 0.03 up. At the
three landing sites where the map shows both pyroxenes, a second orbit then gave the same name in 93–98 % of the
cells, against 27–83 % below 0.03. Olivine, plagioclase and Mg-spinel must also have a band of a certain depth to
count as clear (`clear_depth`: 5.5, 4 and 4 %), because other orbits confirm weaker ones less often
([VALIDATION.md](VALIDATION.md)). Glass counts as clear only on dark ground (`clear_max_reflectance`: 0.13 at
1.58 µm): olivine and pyroxene together look like glass, but lie on bright crater walls and peaks, while volcanic
glass lies in dark deposits. The groups file has a band for each: the margin, and whether the name is clear.

**Tolerance.** Glass is named if it passes its own rules and its fit is at most 0.04 below the best
(`wins_within`). It is judged on two bands and pyroxene on one, so its fit is always a little lower. Without the
tolerance, the glassy Aristarchus Plateau came out as a patchwork of glass and high-Ca pyroxene. Tetracorder has the
same device, a tolerance between classes of materials.

**Hard limits.** Tetracorder can also lower fit and depth gradually between two limits. `lunacorder` uses one
limit for each.

### Compared with Tetracorder's own code

The band-fitting routine of Tetracorder, `bandmp.r` (R. N. Clark, 1990), was compiled unchanged from the
[public source](https://github.com/PSI-edu/spectroscopy-tetracorder) and run on 3,000 real M3 pixels with 135
references, 468,000 fits in all.

* **Fit: identical** (differences below 0.00001 for every fit above 0.9) when `bandmp` includes the continuum bands,
  as it does for single spectra. For image cubes Tetracorder leaves those bands out to save time; fits then differ by
  0.01 to 0.05 (medians).
* **Depth: close, not equal.** `lunacorder` scales the reference through the continuum, `bandmp` also allows an
  offset. Its depths are 0.92 to 1.12 times those of `lunacorder`, depending on the mineral.

A part of this comparison runs with every change of the code (`tests/data/tetracorder_bandmp.json`). A complete run of
Tetracorder on M3 was not possible, because its public files hold no rules or library for M3.

### Limits in use

| Mineral | Band depth at least | Fit at least | Why |
|---|---|---|---|
| Low-Ca, high-Ca pyroxene | 5.5 % (1 µm) | 0.90 | Mature highland soil already has a 3.4 % deep 1 µm band (Apollo 16 soil 62231); the limit is that plus about 2 points, the size of the ground-truth correction |
| Olivine | 3 % (1 µm) | 0.90 | Its band is so much broader than that of soil that 3 % gives no false olivine in six complete Apollo windows |
| Plagioclase | 2 % (1.25 µm) | 0.85 | Looser limits find nothing more at the Inner Rook massif |
| Mg-spinel | 3 % (2 µm) | 0.95 | At 0.90, noisy single pixels of cold strips pass |
| Glass | 4.5 % (mean of both bands) | 0.90 | Mature highland soil has about 3 % |

They are set in [`lunar_m3.yaml`](../src/lunacorder/data/lunar_m3.yaml). [TEST_PLAN.md](TEST_PLAN.md) says when and why
each was chosen.

## 4. Spectral parameters

Integrated band depths are computed against straight-line continua, similar in approach to
the M3 IBD products (Mustard et al., 2011):

| Parameter | Left continuum (nm) | Right continuum (nm) | Integrated range (nm) |
|---|---|---|---|
| IBD1000 | 730–750 | 1530–1590 | 790–1310 |
| IBD2000 | 1530–1590 | 2450–2500 | 1660–2500 |
| IBD1250 | 930–1010 | 1520–1660 | 1110–1390 |

## 5. Other methods for comparison (SAM + SID, LSMA, CEM)

Feature fitting makes the identification. Three whole-spectrum methods from the project's earlier
notebooks run alongside it (`ensemble=True`):

* **SAM + SID.** Pixel and reference spectra are processed identically: Savitzky–Golay
  smoothing (7 bands, order 2; Savitzky & Golay, 1964), then upper-convex-hull continuum
  removal (Clark & Roush, 1984). They are then compared as **band-depth spectra**
  (1 − continuum-removed) with every reference spectrum of the expert system's materials,
  by spectral angle (≤ 0.35 rad; Kruse et al., 1993) and spectral information divergence
  (≤ 1.0; Chang, 2000). A match counts only where both select the same spectrum, and the
  material that spectrum belongs to is reported. Band-depth spectra are used because
  continuum-removed spectra are all close to 1: on the first real test area, featureless
  noise matched the library at 0.002 rad, *closer* than real pixels (0.007 rad), so no
  threshold could reject anything. On band-depth spectra, 99 % of featureless nulls score above
  0.45 rad and none passed. Spectra are never averaged into endmembers, because averaging
  continuum-removed spectra of different compositions smears band positions.
* **LSMA.** Fully constrained (non-negative, sum-to-one) unmixing of *reflectance*, with a
  shade endmember (Adams et al., 1986). The endmembers are the reference spectra that feature
  fitting chose most often. Fits with RMSE > 0.02 are rejected. Linear mixing is not valid in
  continuum-removed space, and lunar regolith mixes intimately, so fractions are apparent
  areal fractions, not modal abundances.
* **CEM** (Harsanyi, 1993) on continuum-removed band-depth spectra (CR − 1, pre-processed like
  SAM + SID for both pixels and targets), so the score does
  not depend on brightness. It uses a Tikhonov-regularised correlation matrix of the scene. A
  detection needs a score ≥ 0.5 **and** ≥ 3 robust standard deviations (1.4826 × MAD) above the
  scene median. A fixed "top 1 %" rule is not used, because it always flags 1 % of pixels even
  when the target is absent.

SAM, SID and LSMA always assign some library spectrum, even to featureless pixels; they have
no "none" answer. They therefore cannot replace feature fitting. For each pixel detected by feature
fitting, the **consensus** product (0–3) counts how many of the three methods name the same material,
and `*_crosscheck.csv` gives the agreement per material.

**They are weak judges.** Where the mineral is certain, on average only 0.1 to 0.4 of the three agree:

| Place | Mineral | SAM + SID, there / elsewhere | LSMA | CEM |
|---|---|---|---|---|
| Apollo 15 plain | high-Ca pyroxene | 12 / 0 % | 1 % | 0 % |
| Apollo 14 | low-Ca pyroxene | 22 / 19 % | 0 % | 0 % |
| Bullialdus peak | low-Ca pyroxene | 20 / 8 % | 8 % | 1 % |
| Copernicus peaks | olivine | 28 / 0 % | 0 % | 0 % |
| Aristarchus rim | olivine | 42 / 0 % | 0 % | 0 % |
| Theophilus peaks | Mg-spinel | 11 / 0 % | 0 % | 6 % |
| Theophilus peaks | plagioclase | 10 / 0 % | 0 % | 6 % |
| Aristarchus Plateau | glass | 13 / 2 % | 0 % | 0 % |

So low agreement says nothing against a detection. Only SAM + SID carries some weight, and only where it names the
mineral much more often inside the mapped area than elsewhere. `*_crosscheck.csv` then says "SAM+SID agrees" (at least
5 % and 5 times the rate elsewhere), otherwise "no evidence either way". Even that is no proof: SAM + SID also agrees
with the doubtful olivine on the peak of Tsiolkovskiy ([VALIDATION.md](VALIDATION.md)).

## 6. Map projection

Products are resampled by nearest neighbour onto an equirectangular longitude/latitude grid
at the native pixel spacing (or `--resolution-m`). A cell stays empty if no pixel lies
within one cell width. The CRS is the IAU Moon 2015 sphere (R = 1737.4 km).

## 7. Known limitations

* **Which pyroxene rests on the 1 µm band alone.** Glass, olivine or ilmenite mixed into the soil can shift
  that band and change the label. Where the margin is below 0.03, read the label as "pyroxene, type unclear".
* **A blank pixel means "not detected in this strip".** Bands in mature soil are close to the 5.5 % limit:
  at Apollo 17, 53 % of the 400 m cells with pyroxene in one strip were blank in another.
* The HCP 2 µm band often extends past 2.5 µm, so its right continuum lies inside the band. It is only
  used to check that the band is present.
* Plagioclase is detectable only as crystalline plagioclase with a 1.25 µm band and minor
  mafic content (PAN). The map shows where that band is present, not plagioclase abundance.
* Opaque minerals (e.g. ilmenite) have no diagnostic absorptions in this range.
* Space weathering weakens bands. Thresholds should be tuned per region and reported.
* Residual thermal emission in warm (low-latitude, near-noon) scenes changes reflectance
  near 2.5 µm, where every 2 µm feature has its right continuum (Li & Milliken, 2016). 2 µm
  band depths are least reliable there.
* **Glass needs to cover much of the ground.** Mixed into real M3 soil pixels, orange glass 74220 is only named from
  about 70 % of the area up, and green glass 15401 from 30 %. The glass beads in the soils of Apollo 15 and 17 are
  therefore missed, and crystallised black beads have no glass band at all.
* **Weak bands can be false.** Along the left edge of one of the test strips, a calibration error makes a false 1 µm
  band of 3–4 %, as deep as the olivine limit. Weak detections are marked "not clear" (see Margin); a second strip
  settles them.
* Confusions that remain in laboratory spectra: 3 of 134 references get the wrong name when their own sample is left
  out: olivine HS420.1B (named glass), augite WS592 (named olivine) and the synthetic glass K-2294 (named Mg-spinel).
* Mg-spinel references are matched by the name "spinel". Chromite, hercynite and magnetite are excluded, but Cr-rich
  spinels are not. The chromite-like spinels reported at Sinus Aestuum have not been tried; the map would probably
  call them Mg-spinel.

## References

_Volume and page numbers were compiled from memory. Check each one against the publisher's record before you cite it._

* Adams, J. B. (1974). JGR 79, 4829–4836.
* Adams, J. B., Smith, M. O. & Johnson, P. E. (1986). JGR 91, 8098–8112.
* Besse, S. et al. (2013). Icarus 222, 229–242.
* Burns, R. G. (1993). Mineralogical Applications of Crystal Field Theory, 2nd ed. Cambridge Univ. Press.
* Chang, C.-I. (2000). IEEE Trans. Information Theory 46, 1927–1932.
* Cheek, L. C. et al. (2013). JGR Planets 118, 1805–1820.
* Clark, R. N. & Roush, T. L. (1984). JGR 89, 6329–6340.
* Clark, R. N. et al. (1990). JGR 95, 12653–12680.
* Clark, R. N. et al. (2003). JGR 108(E12), 5131.
* Clark, R. N. et al. (2011). JGR 116, E00G16.
* Clark, R. N. et al. (2024). Planetary Science Journal 5, 276.
* Cloutis, E. A. & Gaffey, M. J. (1991). JGR 96, 22809–22826.
* Green, R. O. et al. (2011). JGR 116, E00G19.
* Harsanyi, J. C. (1993). PhD thesis, University of Maryland Baltimore County.
* Heinz, D. C. & Chang, C.-I. (2001). IEEE Trans. Geoscience and Remote Sensing 39, 529–545.
* Horgan, B. H. N. et al. (2014). Icarus 234, 132–154.
* Isaacson, P. J. et al. (2011). JGR 116, E00G11.
* Isaacson, P. J. et al. (2013). JGR Planets 118, 369–381.
* Klima, R. L. et al. (2011). JGR 116, E00G06.
* Kruse, F. A. et al. (1993). Remote Sensing of Environment 44, 145–163.
* Kokaly, R. F. et al. (2017). USGS Data Series 1035.
* Li, S. & Milliken, R. E. (2016). JGR Planets 121, 2081–2107.
* Mustard, J. F. et al. (2011). JGR 116, E00G12.
* Ohtake, M. et al. (2009). Nature 461, 236–240.
* Pieters, C. M. et al. (2009). Science 326, 568–572.
* Pieters, C. M. et al. (2011). JGR 116, E00G08.
* Savitzky, A. & Golay, M. J. E. (1964). Analytical Chemistry 36, 1627–1639.
* Sunshine, J. M. & Pieters, C. M. (1998). JGR 103, 13675–13688.
* Wagner, R. V. et al. (2017). Icarus 283, 92–103.
