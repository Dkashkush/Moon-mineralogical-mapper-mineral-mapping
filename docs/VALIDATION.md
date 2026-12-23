# Validation at the Apollo landing sites

Astronauts brought rock and soil back from six places on the Moon, so at those places we know which
minerals are really there. This page compares `lunacorder` 0.2.0 with the samples at all six, says
what was wrong in the version before it, and lists what has not been tested.

**In short.** In every *warm-detector* strip tested, the map names the pyroxene that the samples call
for: high-Ca pyroxene at Apollo 11 and on the Apollo 17 valley floor, low-Ca pyroxene at Apollo 14, and
nothing in the Apollo 16 highlands. Version 0.1.2 found almost no high-Ca pyroxene at any site. Each name
comes with a margin that says how far to trust it. *Cold-detector* strips are not reliable for telling the
two pyroxenes apart. Olivine, plagioclase, glass and Mg-spinel still need a test at places where they are
known to occur.

![Mineral map of the Apollo 17 landing site](figures/apollo17_M3G20090107T011405.png)

*Apollo 17, strip M3G20090107T011405. The map puts high-Ca pyroxene (orange) on the dark basalt floor of
the Taurus-Littrow valley and on a second dark patch to the north-east, and low-Ca pyroxene (blue) on the
mountains around them, as in the returned samples. The vertical streaks that remain are detector artefacts.*

## Results within 3 km of each lunar module

Percent of pixels, warm-detector strips. "Clear" is the percent of the named pixels whose name can be
trusted ([see below](#which-names-can-be-trusted)). "Before" is version 0.1.2 on the same data.

| Site | The samples say | M3 strip | High-Ca | Low-Ca | Clear | Before: high-Ca / low-Ca |
|---|---|---|---|---|---|---|
| Apollo 11 | high-Ca (high-Ti basalt) | M3G20090107T130225 | **93** | 1 | 87 | 0 / 14 |
| Apollo 12 | either (basalts with both) | M3G20090111T013904 | **100** | 0 | 66 | 0 / 100 |
| | | M3G20090610T113334 | **20** | **17** | 38 | 0 / 6 |
| Apollo 14 | low-Ca (noritic breccia) | M3G20090513T150646 | 0 | **99** | 100 | 0 / 82 |
| | | M3G20090609T230109 | 0 | **91** | 58 | 0 / 91 |
| Apollo 15 | either (basalts with both) | M3G20090109T022525 | **96** | **4** | 34 | 0 / 98 |
| | | M3G20090608T083142 | **81** | **18** | 47 | 0 / 92 |
| Apollo 16 | no high-Ca, no olivine | M3G20090108T044645 | 0 | 0 | - | 0 / 0 |
| | | M3G20090607T110414 | 0 | 0 | - | 0 / 0 |
| Apollo 17 | high-Ca (high-Ti basalt) | M3G20090107T011405 | **55** | 4 | 83 | 0 / 20 |
| | | M3G20090606T053022 | **81** | 0 | 100 | 0 / 43 |

* Many names are unclear at Apollo 12 and 15, where the basalts hold both pyroxenes. The band of a mixture lies
  between those of the two references, so neither fits much better than the other.
* Olivine, plagioclase and Fe-bearing glass are 0.0 % at every site in version 0.2.0. Mg-spinel is *not
  tested*: the library used has no usable reference for it, so the map could not have shown it.
* Featureless versions of the same pixels (same brightness, slope and noise, but no bands) gave 0.00 %
  false alarms for every mineral at every site.
* Apollo 17 was mapped from the whole strip. For the other sites only 180 lines around the lunar module
  and 1,000 lines for destriping were downloaded. That changes the numbers by about a point.

## The strongest test: two rock types in one strip

At Apollo 15 and 17 a basalt plain lies beside highland mountains, and both are in the same image. A
calibration error would affect both alike, so a difference between them comes from the ground.

| Strip | Plain: high-Ca / low-Ca | Mountains: high-Ca / low-Ca |
|---|---|---|
| Apollo 15, 9 Jan 2009 | 89 / 11 | 14 / 64 |
| Apollo 15, 8 Jun 2009 | 81 / 17 | 18 / 55 |
| Apollo 17, 7 Jan 2009 | 57 / 2 | 3 / 37 |
| Apollo 17, 6 Jun 2009 | 56 / 4 | 0 / 22 |

*Plain*: within 5 km of the lunar module and 120 m of its height. *Mountains*: within 15 km and at least
800 m higher. The Apollo 15 plain also has low-Ca pyroxene in its basalts, so 11–17 % there is no error.

![Mineral map of the Apollo 15 landing site](figures/apollo15_M3G20090109T022525.png)

*Apollo 15, strip M3G20090109T022525: high-Ca pyroxene on the mare plain, low-Ca pyroxene on the
Apennine front to the east and south. This site was not used to set the rules.*

## Do two orbits agree?

Two warm strips over the same ground, in 400 m cells, after aligning the images:

| Site | Where both find pyroxene, same name | Expected by chance |
|---|---|---|
| Apollo 17 | 96 % | 54 % |
| Apollo 15 | 87 % | 58 % |
| Apollo 14 | 100 % | 100 % |
| Apollo 12 | 84 % | 84 % |

* **The name repeats well at Apollo 15 and 17, where the map shows both pyroxenes.** Apollo 12 and 14 say less:
  there at least one strip shows a single pyroxene almost everywhere, so chance gives the same figure.
* **Finding pyroxene at all repeats less well.** At Apollo 17, 53 % of the cells with pyroxene in January
  are blank in June, because bands in mature soil are close to the detection limit. **A blank pixel means
  "not detected in this strip", not "no pyroxene".**

### Which names can be trusted?

The *margin* is the gap between the best fit and the runner-up's, as a fraction of the best. The margin in one
strip predicts how often the other orbit gives the same name:

| Margin in one strip | Apollo 17 | Apollo 15 | Apollo 12 |
|---|---|---|---|
| below 0.01 | 75 % | 61 % | 27 % |
| 0.01–0.02 | 74 % | 71 % | 55 % |
| 0.02–0.03 | 75 % | 81 % | 75 % |
| 0.03–0.05 | 90 % | 91 % | 91 % |
| above 0.05 | 99 % | 97 % | 99 % |
| **0.03 or more** | **98 %** | **94 %** | **93 %** |

**Trust a name where the margin is 0.03 or more.** Below that, read it as "pyroxene, type unclear". Where both
orbits have such a margin, they agree in 96–100 % of the cells, so a second strip is worth having. The margin
is a band of `*_groups_map.tif`, and the summary table and the validation report say how many names are clear.
The 0.03 was read from this table, so it has not been tested on other ground.

## Cold-detector strips

M3's detector ran cold from 19 January to 14 February, 15 to 27 April and 12 July to 16 August 2009.

| Site | Cold strips | High-Ca | Low-Ca | Warm strips, for comparison |
|---|---|---|---|---|
| Apollo 12 | 7 Feb; 16 Apr | 0; 75 | 13; 1 | 100 / 0 and 20 / 17 |
| Apollo 14 | 6 Feb; 7 Feb; 16 Apr | 0; 0; 0 | 67; 22; 53 | 0 / 99 and 0 / 91 |
| Apollo 15 | 5 Feb (two strips) | 4; 8 | 93; 83 | 96 / 4 and 81 / 18 |
| Apollo 16 | 4 Feb | 0 | 0 | 0 / 0 |
| Apollo 17 | 3 Feb; 30 Jul | 3; 0 | 9; 3 | 55 / 4 and 81 / 0 |

The February strips call the Apollo 15 plain low-Ca and miss most of the pyroxene at Apollo 17. Both
Apollo 17 cold strips therefore **fail** the test. `lunacorder` prints a warning for such strips; use a warm
one if it covers your area.

## What was wrong in version 0.1.2

Percent of the Apollo 17 valley floor labelled high-Ca / low-Ca pyroxene when one thing is changed at a
time:

| Rules | 7 Jan 2009 | 6 Jun 2009 |
|---|---|---|
| **Version 0.1.2** | **0 / 33** | **0 / 38** |
| + ground-truth correction | 0 / 84 | 0 / 93 |
| + pigeonite removed from the low-Ca references | 0 / 0 | 0 / 0 |
| + returned lunar samples as references | 4 / 32 | 8 / 31 |
| + highest fit wins, not highest fit × depth | 0 / 33 | 0 / 38 |
| + the 1 µm band alone decides which pyroxene | 32 / 18 | 43 / 10 |
| + band at least 5.5 % deep and fit 0.90 (was 3 % and 0.85) | 0 / 2 | 0 / 4 |
| + no name where the other pyroxene fits better | 0 / 33 | 0 / 38 |
| **All seven: version 0.2.0** | **57 / 2** | **56 / 4** |
| 0.2.0 without the ground-truth correction | 10 / 0 | 8 / 1 |
| 0.2.0 with pigeonite kept | 50 / 10 | 44 / 15 |
| 0.2.0 without the lunar samples | 40 / 0 | 50 / 0 |
| 0.2.0 with highest fit × depth | 43 / 2 | 50 / 4 |
| 0.2.0 with the 2 µm band also deciding | 6 / 2 | 12 / 2 |
| 0.2.0 with the old limits | 78 / 16 | 93 / 6 |
| 0.2.0 naming the other pyroxene after all | 57 / 5 | 56 / 7 |

* **The main fault was letting the 2 µm band help choose the pyroxene.** M3's calibration leaves a false
  2 µm band in warm strips and removes part of the real one in cold strips.
* **The second was a missing calibration step.** The archived files do not include the M3 team's
  ground-truth correction, and without it the 1 µm band of soil is about 2 points too shallow.
* **The last one removes wrong names.** The limits are applied before the fits are compared, as in Tetracorder.
  So where high-Ca pyroxene fitted better, but its band was just too shallow, the pixel got the name of the
  *worse*-fitting low-Ca pyroxene. Such pixels now stay blank. That matters little at Apollo 17. In the June
  strip at Apollo 12, low-Ca falls from 44 to 17 %, and the two orbits give the same name in 84 % of the cells
  instead of 54 %.
* The old limits would find more, but they also label up to 26 % of the mountains high-Ca pyroxene.

## How independent is this test?

* **Apollo 17 was used to set the rules**, so its result shows that the rules work there, not that they
  work elsewhere. Apollo 16 is tied in through the ground-truth correction (soil 62231) and two low-Ca
  references.
* **Apollo 11, 12, 14 and 15 were not used.** The reference spectra and the limits were committed to this
  repository ([b2cc4d1](https://github.com/Dkashkush/Moon-mineralogical-mapper-mineral-mapping/commit/b2cc4d1))
  before any of them was looked at, and have not changed since. That commit alone gave (high-Ca / low-Ca)
  57 / 16 at Apollo 11, 80 / 19 and 69 / 23 at Apollo 15, and nothing at Apollo 16.
* **Three things were added after the first results from those sites.** None was chosen by the mineral it gives.
  1. Streak removal. It was chosen only by how well different orbits agree on band depth over the same
     ground: the scatter between them fell in all 15 pairs of strips. It also raised high-Ca pyroxene at
     Apollo 11 from 57 to 93 %, and at Apollo 15 from 80 to 96 % and from 69 to 81 %. Apollo 14 and the warm
     Apollo 12 strips were first looked at with it in place.
  2. No name where the other pyroxene fits better. This came from asking why the two Apollo 12 strips
     disagreed, and was preferred to two alternatives because it only ever removes names. It never adds or
     changes one.
  3. A stricter pass mark for "plain against mountains", because 2 % against 0 % had counted as a pass.
* **Two expectations were relaxed before the results were seen.** The first plan was to require more
  high-Ca than low-Ca pyroxene at Apollo 12 and on the Apollo 15 plain. The literature shows that those
  basalts hold both, so either counts. Every warm strip would now also pass the first plan, but the June strip
  at Apollo 12 only narrowly (20 against 17 %), and it failed before the second addition.

## What this does not show

* **No positive test yet for olivine, plagioclase, glass or Mg-spinel.** They were only checked for being
  absent. Olivine could be tested at Copernicus or Aristarchus, plagioclase in the Orientale rings and
  Mg-spinel at Moscoviense.
* **Glass is missed.** Apollo 15 and 17 soils contain volcanic glass beads, and the map shows none. The dark
  plain at the left edge of the Apollo 17 figure is mostly blank.
* **Percentages are areas where a mineral is detected, not how much of it the rock contains.**
* **Broad calibration trends remain.** Band depth can differ by about 1 point between the left and right
  side of an image. That matters where bands are close to the 5.5 % limit.
* **Coordinates can be off by 1–4 km** in strips taken after mid-May 2009, when the spacecraft had lost its
  star trackers.

## Repeat it yourself

The strips are free in [NASA's Planetary Data System](https://pds-imaging.jpl.nasa.gov/). The last section
of [`notebooks/lunacorder_colab.ipynb`](../notebooks/lunacorder_colab.ipynb) downloads the right one and
runs the test in Google Colab. On your own computer:

```bash
lunacorder download --strip M3G20090107T011405 --folder M3_Apollo17    # 1.5 GB; if it stops, run it again
lunacorder build-library --scene-header M3_Apollo17/M3G20090107T011405_V01_RFL.HDR \
    --usgs ASCIIdata_splib07a.zip --relab Relab_lunar_mineral_spectra.zip --out library.npz
lunacorder validate --folder M3_Apollo17 --scene M3G20090107T011405_V01 --library library.npz \
    --site apollo17 --out validation/
```

The lunar references (samples 24085, 76015, 67701 and 60019) come from
[RELAB](https://sites.brown.edu/relab/). Without them the map still finds high-Ca pyroxene on the valley
floor, but less of it (see the table above).

## Sources

* M3 Archive SIS (DPSIS), sections 2.2 and 2.5.4.1: observing periods, detector state, ground-truth correction.
* Clark et al. (2003), [Tetracorder](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2002JE001847).
* Klima et al. (2011), [pyroxenes in M3 data](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2010JE003719).
* Robinson & Jolliff (2002), [geology of the Apollo 17 site](https://epsc.wustl.edu/~blj/papers/Robinson_Jolliff_2001JE001614.pdf).
* Wagner et al. (2017), Icarus 283: landing-site coordinates.
* Lunar Sample Compendium, [Apollo 15 basalt 15597](https://www.nasa.gov/wp-content/uploads/static/history/alsj/a15/LunarSampleCompendium15597.pdf),
  and the Virtual Microscope, [Apollo 12 pigeonite basalt](https://virtualmicroscope.org/node/748): low-Ca and high-Ca pyroxene in the same basalts.
