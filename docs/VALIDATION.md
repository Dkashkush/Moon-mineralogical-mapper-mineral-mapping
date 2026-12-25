# Validation

How do we know that a map from `lunacorder` is right? Version 0.3.0 was checked in two ways:

* **Against returned samples.** Astronauts brought rock and soil back from six places on the Moon, so there we know which
  minerals are really present. This tests the two pyroxenes.
* **Against published detections.** No landing site has enough olivine, crystalline plagioclase, Mg-spinel or volcanic
  glass for M3. For these, the map was checked where other instruments or papers found them. Places, strips and pass marks
  are in [TEST_PLAN.md](TEST_PLAN.md), which was published before any of the places was mapped. Some places were used to
  adjust the rules. The others were *held out*: they were mapped with the finished rules, and only they count.

| Mineral | Held-out test | Result |
|---|---|---|
| **Low-Ca and high-Ca pyroxene** | Apollo 11, 12, 14 and 15, the peaks of Bullialdus and Tycho | **right** at every place, in warm-detector strips |
| **Olivine** | 12 points that Kaguya and M3 both found | found at **6 of 9**; random points would count in 6 % of the cases |
| **Mg-spinel** | Moscoviense, where it was discovered | **found**, in the same small patches in two orbits |
| **Plagioclase** | central peaks of three craters, four strips | **found** at all three peaks |
| **Volcanic glass** | Mare Humorum, Sulpicius Gallus, Oppenheimer | **found** at the two deposits whose position came from independent sources; the first plan's points at Sulpicius Gallus and Oppenheimer **missed** it |

**Before you trust a map of your own:**

1. Use a strip from a warm-detector period. Cold strips miss pyroxene and mix up its two types ([below](#cold-detector-strips)).
2. Look at the band "name is clear" in `*_groups_map.tif`. Where it is 0, the name is a guess ([below](#which-names-can-be-trusted)).
3. Treat detections along an image edge, and anything that only one strip shows, as candidates.

![Mineral map of the western ring of the Moscoviense basin](figures/moscoviense_M3G20081229T101650.png)

*Moscoviense, strip M3G20081229T101650, never used for the rules. Along the foot of the basin's inner ring lie small patches of
Mg-spinel (pink), olivine (green) and low-Ca pyroxene (blue), the three minerals that Pieters et al. (2010) reported there.
Orange is the mare basalt on the basin floor.*

## Minerals that no landing site can test

"Found" was defined beforehand. For olivine it means at least 9 pixels within 2 km of the published point. "Random" is the share of
random points in the same strip, at least 10 km from any published one, that would also count as found.

### Olivine

| Held-out point | Strip | Olivine pixels within 2 km | Found | Random |
|---|---|---|---|---|
| Crisium, Glaisher crater, W wall | M3G20090105T134845 | 400 | yes | 3 % |
| Crisium, N of Glaisher crater | M3G20090105T134845 | 8 | no | 3 % |
| Crisium, Glaisher crater, SE wall | M3G20090105T134845 | 22 | yes | 3 % |
| Crisium, Promontorium Agarum | M3G20090104T062425 | 321 | yes | 11 % |
| Copernicus, central peak | M3G20090513T191408 | 163 | yes | 26 % |
| Copernicus, central peak | M3G20090610T030313 | 3 | no | 6 % |
| Imbrium, S-facing spot | M3G20090608T125102 | 0 | no | 0 % |
| Eratosthenes, central peak | M3G20090609T101951 | 80 | yes | 0 % |
| Aristarchus, crater rim | M3G20090612T060502 | 240 | yes | 6 % |

Olivine passes the plan's test: found at 6 of 9 points, where half was needed, and on average at 6 % of random points, where
less than 10 % was allowed. The details are less even than that:

* At Copernicus the point is missed in one strip and lies on a faulty image edge in the other. The coordinates of both strips are 4 to 5 km
  off. With the images aligned to the strip of 16 April, all three show olivine at the point: in 32 % of the pixels on 16 April, 82 % on 13 May
  and 60 % on 10 June.
* The random rate is high in two strips: 26 % in the one with the faulty edge ([see below](#what-goes-wrong)) and 11 % at Promontorium Agarum.
* The Imbrium spot comes out as pyroxene. Its published 2 µm band is by far the strongest of all points in the source, four times its 1 µm band.
* In the adjust group, 4 of the 7 points mapped are found. At the other three the olivine band is less than 2 % deep in the strips used.
* Three more held-out points (Humorum, Serenitatis, Australe) are still to be mapped. Even if all three were missed, half would be found.

![Mineral map of the central peaks of Copernicus](figures/copernicus_M3G20090610T030313.png)

*Copernicus, strip M3G20090610T030313: olivine (green) on both groups of central peaks, low-Ca pyroxene (blue) in the crater wall.*

### Mg-spinel

**Held out: Moscoviense.** This is where Mg-spinel was discovered on the Moon, in the strip of 25 January 2009. The map was made from
an earlier strip and from that one:

| Mineral on the ring | 29 Dec 2008 (warm) | 25 Jan 2009 (cold) | Of the second strip's pixels, confirmed by the first within 1 km | By chance |
|---|---|---|---|---|
| Mg-spinel | 93 pixels | 29 pixels | 100 % | 0.4 % |
| Olivine | 427 pixels | 283 pixels | 100 % | 2 % |
| Low-Ca pyroxene | 61 pixels in two patches | the larger patch is there too, but this cold strip also calls the mare low-Ca | - | - |

The main spinel patch, 75 pixels or 1.5 km² in the first strip, lies in the same place in both to within 100 m. The images were
aligned by their brightness alone.

**Adjust group: Theophilus.** Only cold strips cover it. The strips of 3 February and 31 July 2009 show the same patches on the central
peaks: 100 % of the second strip's spinel pixels and 92 % of its plagioclase pixels are confirmed by the first (by chance 5 and 3 %).
A third strip has coordinates that are 37 km off. Moved back into place, it covers the western part of the peaks only and
confirms spinel at ten times the chance rate.

**No false spinel at the landing sites:** 0.00 % within 3 km in every warm strip, and at most 0.16 % in the cold ones.

![Mineral map of the central peaks of Theophilus](figures/theophilus_M3G20090203T160452.png)

*Theophilus, strip M3G20090203T160452 (adjust group): Mg-spinel (pink) beside plagioclase (yellow) and olivine (green) on the
central peaks, as Dhingra et al. (2011) describe.*

### Plagioclase

**Found** needs at least 9 pixels near the published place, and a share at least 3 times that farther away.

| Group | Place | Strip | Near the place | Farther away | Found |
|---|---|---|---|---|---|
| held out | Humboldt, central peak | M3G20090602T121452 | 211 pixels, 4.2 % | 0.07 % | yes |
| held out | Tsiolkovskiy, central peak | M3G20090529T183825 | 432 pixels, 8.5 % | 0.02 % | yes |
| held out | Tsiolkovskiy, central peak | M3G20090529T230608 | not mapped yet | |  |
| held out | Jackson, central peak | M3G20090621T025007 | 66 pixels, 1.3 % | 0.00 % | yes |
| adjust | Orientale, Inner Rook massif | M3G20090616T032653 | 9 pixels, 0.4 % | 0.00 % | yes, just |
| cold | Orientale, Inner Rook massif | M3G20090713T104412 | 30 pixels, 1.4 % | 0.00 % | yes |

These exposures are small, often under 1 km. A map shows where crystalline plagioclase is exposed, not how much plagioclase the ground
holds: most of the lunar highlands are plagioclase that has lost its band.

### Volcanic glass

Glass **failed the test as first planned**, and passed at two better-chosen places.

| Test | Place | Strip | Glass | Found (5 % needed) |
|---|---|---|---|---|
| first plan | Sulpicius Gallus, within 10 km of the crater | M3G20090607T201038 | 0 % | no |
| first plan | Sulpicius Gallus, within 10 km of the crater | M3G20090607T153144 | not mapped yet | |
| first plan | Oppenheimer, darkest tenth of the window | M3G20090621T065503 | 0 % | no |
| added before mapping | Southwest of Mare Humorum, within 10 km | M3G20090112T165924 | **20 %** | yes |
| added before mapping | Sulpicius Gallus, within 10 km of the rilles | M3G20090607T201038 | **38 %** | yes |
| adjust | Aristarchus Plateau, within 10 km | M3G20090516T040653 | 90 % | yes |
| adjust | Aristarchus Plateau, within 10 km | M3G20090612T143522 | 91 % | yes |

* **Sulpicius Gallus.** The first point was the centre of the crater of that name, whose bright walls and ejecta cover the deposit. The deposit
  itself, around the rilles 58 km to the north-west, comes out as glass, with a sharp contact to the mare basalt beside it.
* **Oppenheimer.** The middle of the crater floor comes out as low-Ca pyroxene, the rock with which the glass is mixed there according to the
  source. The deposits described lie towards the rim, mostly outside the window mapped.
* **Mare Humorum.** The glass lies on the darkest unit beside the rille.
* **The ground named glass is different.** Its 1 µm band is 356–377 nm wide, against 293–310 nm in the pyroxene ground beside it.
* **Many of the names are not clear:** only 3 % are at Humorum, 50 % at Sulpicius Gallus and 59 to 69 % on the Aristarchus Plateau. Glass and basalt
  are mixed there, so read "glass" as "glass-bearing".
* **Not confirmed:** 20 to 45 km west of Apollo 15, the June strip names glass in 4,300 pixels. Only 6 % are clear, and their band is 318 nm wide,
  between the two groups.

### Pyroxenes away from the landing sites

Both places are held out, and both pass: the expected pyroxene makes up more than half of the pyroxene there.

| Place | Published | High-Ca | Low-Ca | Strip |
|---|---|---|---|---|
| Bullialdus, central peak | norite, so low-Ca (Klima et al., 2013) | 0 % | **97 %** | M3G20090610T070604 |
| Tycho, central peak | mostly high-Ca (Kaur et al., 2012) | **55 %** | 34 % | M3G20090609T095022 |

Around the peak of Bullialdus, the map turns to high-Ca pyroxene on the western floor, as expected of mare basalt.

### How much of a pixel must a mineral cover?

Laboratory spectra of returned samples were mixed into real M3 pixels of mature Apollo 16 soil. The map names the mineral in 90 %
of the pixels once it covers this share of the area:

| Mineral | Warm strip | Cold strip |
|---|---|---|
| Mg-spinel | 2–7 % | 2–7 % |
| Olivine | 3–10 % | 5–15 % |
| Plagioclase | 10–20 % | 10–15 % |
| Glass, green (15401) | 30 % | 30 % |
| Glass, orange (74220, 74002) | 60–70 % | 50–70 % |

The samples are fresh powders. On the Moon, weathering weakens the bands, so real exposures must be larger. Glass has to cover much of
the ground, which is why the map does not show the glass beads in the soils of Apollo 15 and 17.

## The Apollo landing sites

Percent of the pixels within 3 km of each lunar module, warm-detector strips. "Clear" is the percent of the named pixels whose name can
be trusted ([see below](#which-names-can-be-trusted)). "Before" is version 0.1.2 on the same data.

| Site | The samples say | M3 strip | High-Ca | Low-Ca | Clear | Before: high-Ca / low-Ca |
|---|---|---|---|---|---|---|
| Apollo 11 | high-Ca (high-Ti basalt) | M3G20090107T130225 | **93** | 1 | 87 | 0 / 14 |
| Apollo 12 | either (basalts with both) | M3G20090111T013904 | **100** | 0 | 66 | 0 / 100 |
| | | M3G20090610T113334 | **20** | **17** | 38 | 0 / 6 |
| Apollo 14 | low-Ca (noritic breccia) | M3G20090513T150646 | 0 | **99** | 100 | 0 / 82 |
| | | M3G20090609T230109 | 0 | **91** | 58 | 0 / 91 |
| Apollo 15 | either (basalts with both) | M3G20090109T022525 | **96** | **4** | 34 | 0 / 98 |
| | | M3G20090608T083142 | **81** | **18** | 46 | 0 / 92 |
| Apollo 16 | no high-Ca, no olivine | M3G20090108T044645 | 0 | 0 | - | 0 / 0 |
| | | M3G20090607T110414 | 0 | 0 | - | 0 / 0 |
| Apollo 17 | high-Ca (high-Ti basalt) | M3G20090107T011405 | **55** | 4 | 83 | 0 / 20 |
| | | M3G20090606T053022 | **81** | 0 | 100 | 0 / 43 |

* Many names are unclear at Apollo 12 and 15, where the basalts hold both pyroxenes. The band of a mixture lies
  between those of the two references, so neither fits much better than the other.
* Olivine, plagioclase, Mg-spinel and glass are 0.0 % at every site.
* Featureless versions of the same pixels (same brightness, slope and noise, but no bands) gave 0.00 %
  false alarms for every mineral at every site.
* Apollo 17 was mapped from the whole strip. For the other sites only 180 lines around the lunar module
  and 1,000 lines for destriping were downloaded. That changes the numbers by about a point.

![Mineral map of the Apollo 17 landing site](figures/apollo17_M3G20090107T011405.png)

*Apollo 17, strip M3G20090107T011405. The map puts high-Ca pyroxene (orange) on the dark basalt floor of
the Taurus-Littrow valley and on a second dark patch to the north-east, and low-Ca pyroxene (blue) on the
mountains around them, as in the returned samples. The vertical streaks that remain are detector artefacts.*

### Two rock types in one strip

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
Apennine front to the east and south. This site was not used to set the rules. The thin line of "glass" along the
left edge has not been confirmed.*

## Which names can be trusted?

Two strips over the same ground, aligned on their brightness, show how often a name repeats.

**Pyroxenes: the margin decides.** The margin is the gap between the best fit and the runner-up's, as a fraction of the best. It predicts
how often another warm orbit gives the same pyroxene:

| Margin in one strip | Apollo 17 | Apollo 15 | Apollo 12 |
|---|---|---|---|
| below 0.01 | 75 % | 64 % | 27 % |
| 0.01–0.02 | 74 % | 73 % | 55 % |
| 0.02–0.03 | 75 % | 83 % | 75 % |
| 0.03–0.05 | 90 % | 91 % | 91 % |
| above 0.05 | 99 % | 97 % | 99 % |
| **0.03 or more** | **98 %** | **93 %** | **93 %** |

**Olivine, plagioclase and Mg-spinel: the band depth decides.** Another orbit finds the same mineral within 400 m in this share of the pixels:

| Band depth | Olivine (Copernicus, Theophilus) | Plagioclase (Theophilus) | Mg-spinel (Theophilus) |
|---|---|---|---|
| below 4 % | 61 % | 77 % | 68 % |
| 4–5.5 % | 76 % | 94 % | 89 % |
| 5.5–8 % | 90 % | 99 % | 99 % |
| above 8 % | 97 % | | |

The olivine figures leave out one image edge with a calibration error ([see below](#what-goes-wrong)); there, only 7 % of the weakest were confirmed.

**The map marks this for you.** A name is *clear* if the margin is 0.03 or more and, for these three minerals, the band is at least 5.5 % (olivine) or
4 % (plagioclase, Mg-spinel) deep. The mark is a band of `*_groups_map.tif`, and the summary table and the validation report say how many names
are clear. Read an unclear pyroxene as "pyroxene, type unclear", and any other unclear mineral as a candidate. The limits were read from
these tables, so they have not been tested on other ground.

**A blank pixel means "not detected in this strip", not "not there".** At Apollo 17, 53 % of the cells with pyroxene in January are blank in
June, because bands in mature soil are close to the detection limit.

## What goes wrong

### Cold-detector strips

M3's detector ran cold from 19 January to 14 February, 15 to 27 April and 12 July to 16 August 2009.

| Site | Cold strips | High-Ca | Low-Ca | Warm strips, for comparison |
|---|---|---|---|---|
| Apollo 12 | 7 Feb; 16 Apr | 0; 75 | 13; 1 | 100 / 0 and 20 / 17 |
| Apollo 14 | 6 Feb; 7 Feb; 16 Apr | 0; 0; 0 | 67; 22; 53 | 0 / 99 and 0 / 91 |
| Apollo 15 | 5 Feb (two strips) | 4; 8 | 93; 83 | 96 / 4 and 81 / 18 |
| Apollo 16 | 4 Feb | 0 | 0 | 0 / 0 |
| Apollo 17 | 3 Feb; 30 Jul | 3; 0 | 8; 3 | 55 / 4 and 81 / 0 |

The February strips call the Apollo 15 plain low-Ca and miss most of the pyroxene at Apollo 17. Both Apollo 17 cold strips therefore
**fail** the test, and at Moscoviense the cold strip calls the mare low-Ca. `lunacorder` prints a warning for such strips. For Mg-spinel,
plagioclase and olivine they worked well at Theophilus, Moscoviense and in Orientale.

### False olivine

* **Along an image edge.** In the strip of 13 May 2009 at Copernicus, the left edge (columns 10 to 60) has a calibration error that looks like a
  1 µm band 3–4 % deep. Up to three quarters of the pixels there are named olivine. Another orbit confirms only 45 % of them, against
  88 % in the rest of the strip.
* **Beside plagioclase.** Plagioclase and pyroxene together can look like olivine. On the central peak of Tsiolkovskiy the map names 557
  pixels olivine. In the literature the peak is disputed: a mixture of plagioclase and pyroxene according to
  [Kaguya's spectrometer](https://www2.jpgu.org/meeting/2010_disc1/program/PDF/P-PS004/PPS004-15_e.pdf), olivine according to
  [Tognon et al. (2024)](https://research.unipd.it/retrieve/b10af505-a9e8-44c1-b07f-8dfd03bc6bad/JGR%20Planets%20-%202024%20-%20Tognon%20-%20Integrated%20Spectral%20and%20Compositional%20Analysis%20for%20the%20Lunar%20Tsiolkovskiy%20Crater.pdf).
  Fitted with laboratory spectra, the mixture explains these pixels about twice as well. At Copernicus, Aristarchus, Theophilus and in
  Nectaris olivine explains them better, and at Glaisher and Moscoviense both fit equally well.

Most of these doubtful pixels have weak bands and are marked as not clear: 467 of the 557 at Tsiolkovskiy.

### Coordinates

Strips taken after mid-May 2009, when the spacecraft had lost its star trackers, are off by 1 to 5 km, and one Theophilus strip by 37 km.
Compare the brightness image with a map before you quote a position.

### Smaller points

* **Single image columns can give false pixels.** In the first area mapped with this package, 26 pixels are named Mg-spinel. All lie in four
  single columns, as short vertical dashes, and all are marked as not clear.
* **Percentages are areas where a mineral is detected, not how much of it the rock contains.**
* **Broad calibration trends remain.** Band depth can differ by about 1 point between the left and right side of an image. That matters
  where bands are close to a limit.

## What was wrong in earlier versions

**Version 0.2.0 had never been tested where olivine, plagioclase, Mg-spinel or glass occur.** Trying it on laboratory spectra and at the
places above showed:

| Problem in 0.2.0 | Evidence | Change in 0.3.0 |
|---|---|---|
| Lunar olivine was named glass or high-Ca pyroxene | dunite 72415 and basalt 15555, in the laboratory and mixed into real M3 pixels | the 2 µm band is compared with the 1 µm band: pyroxene needs at least 20 % of its depth, glass 25 %, olivine may have up to 20 % |
| Weak olivine was missed | bands of 3 to 5 % at the Moscoviense craters | depth limit 3 % instead of 5.5 % |
| Mg-spinel could never be found | no library in use had a usable reference | eight spinel spectra come with the package |
| A glass-covered plateau came out as a patchwork | glass is judged on two bands and pyroxene on one, so its fit is always a little lower | glass wins if its fit is at most 0.04 below the best |
| Single noisy pixels were named Mg-spinel | cold strips at Apollo 12, 14 and 15 | minimum fit 0.95 |
| Coarse olivine was named plagioclase | basalt 15555 mixed into real pixels of a cold strip | the 1.25 µm band must be more than a shoulder of a 1 µm band |

The results at the Apollo sites did not change.

**Version 0.1.2 found almost no high-Ca pyroxene.** Percent of the Apollo 17 valley floor labelled high-Ca / low-Ca pyroxene when one thing is
changed at a time:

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

## How independent is this test?

* **Apollo 17 was used to set the pyroxene rules**, so its result shows that the rules work there, not that they
  work elsewhere. Apollo 16 is tied in through the ground-truth correction (soil 62231) and two low-Ca
  references.
* **Apollo 11, 12, 14 and 15 were not used.** The reference spectra and the limits were committed to this
  repository ([b2cc4d1](https://github.com/Dkashkush/Moon-mineralogical-mapper-mineral-mapping/commit/b2cc4d1))
  before any of them was looked at. The pyroxene limits have not changed since. That commit alone gave (high-Ca / low-Ca)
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
* **For the other four minerals, the places and pass marks came first.** [TEST_PLAN.md](TEST_PLAN.md) was published
  ([491f92a](https://github.com/Dkashkush/Moon-mineralogical-mapper-mineral-mapping/commit/491f92a)) before any of the places was mapped, and
  the finished rules
  ([69bddff](https://github.com/Dkashkush/Moon-mineralogical-mapper-mineral-mapping/commit/69bddff)) before any held-out place for Mg-spinel,
  plagioclase, glass or pyroxene. Nine of the twelve olivine points had been mapped by then; the last change concerned plagioclase and altered
  none of them.
* **The mark for clear names came last**, from comparing orbits. It changes no detection.

## Repeat it yourself

The strips are free in [NASA's Planetary Data System](https://pds-imaging.jpl.nasa.gov/). The last section
of [`notebooks/lunacorder_colab.ipynb`](../notebooks/lunacorder_colab.ipynb) downloads the right one and
runs the test in Google Colab. On your own computer:

```bash
lunacorder download --strip M3G20081229T101650 --folder M3_Moscoviense    # 1.5 GB; if it stops, run it again
lunacorder build-library --scene-header M3_Moscoviense/M3G20081229T101650_V01_RFL.HDR --out library.npz
lunacorder validate --folder M3_Moscoviense --scene M3G20081229T101650_V01 --library library.npz \
    --site moscoviense --out validation/
```

Other values for `--site`: `apollo11`, `apollo12`, `apollo14` to `apollo17`, `copernicus`, `aristarchus`, `theophilus`, `plateau`, `rook` and
`bullialdus`. [`sites.py`](../src/lunacorder/sites.py) lists a good strip for each.

The numbers on this page were made with the USGS and RELAB libraries added. The 40 reference spectra that come with the package give nearly
the same maps ([METHOD.md](METHOD.md)).

## Sources

* M3 Archive SIS (DPSIS), sections 2.2 and 2.5.4.1: observing periods, detector state, ground-truth correction.
* Clark et al. (2003), [Tetracorder](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2002JE001847).
* Klima et al. (2011), [pyroxenes in M3 data](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2010JE003719).
* Robinson & Jolliff (2002), [geology of the Apollo 17 site](https://epsc.wustl.edu/~blj/papers/Robinson_Jolliff_2001JE001614.pdf).
* Wagner et al. (2017), Icarus 283: landing-site coordinates.
* Lunar Sample Compendium, [Apollo 15 basalt 15597](https://www.nasa.gov/wp-content/uploads/static/history/alsj/a15/LunarSampleCompendium15597.pdf),
  and the Virtual Microscope, [Apollo 12 pigeonite basalt](https://virtualmicroscope.org/node/748): low-Ca and high-Ca pyroxene in the same basalts.
* The sources for olivine, Mg-spinel, plagioclase and glass are in [TEST_PLAN.md](TEST_PLAN.md).
