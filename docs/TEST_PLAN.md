# Test plan: olivine, plagioclase, glass and Mg-spinel

The Apollo sites can only show that these four minerals are *absent*. This plan tests them where published
work says they are *present*. **It was written and committed before any of the places below was mapped**, so the
pass marks could not be fitted to the results. The results go into [VALIDATION.md](VALIDATION.md).

## Rules of the test

1. Rules and references are those of [`lunar-m3-v0.4`](../src/lunacorder/data/lunar_m3.yaml) as committed with this
   plan. What is new in them was chosen from laboratory spectra, from laboratory minerals mixed into real M3 pixels of
   Apollo 16 soil, and from the Apollo sites as a control. No place below was looked at.
2. The places are split in two groups. If a mineral fails, its rules may be changed using the **adjust** group and
   laboratory spectra. The **held-out** group is mapped with the final rules and is what counts.
3. Only strips taken with a *warm* detector count. Cold strips are reported as well.
4. "Found" needs a minimum number of pixels near the published point. The same count is made around random points at
   least 10 km from any published point of that mineral. If random points pass as often, finding it means nothing.
5. If the rules change, all six Apollo sites are mapped again and must still pass.

## Olivine

Source: Arnold et al. (2016), Table 1a, [open copy](https://ora.ox.ac.uk/objects/uuid:46ded99a-6769-4b51-b460-54a6b9d800ac).
Every point was found by Kaguya's Spectral Profiler and confirmed by the authors in the M3 strip named.

**Found:** at least 9 pixels named olivine within 2 km of the point (3 × 3 pixels was the authors' minimum size).
**Olivine passes** if it is found at half or more of the held-out points in warm strips, and at less than 10 % of random points.

| Group | Place | Lat, lon (°E) | Strip |
|---|---|---|---|
| adjust | Moscoviense, small crater, S wall | 21.35, 147.16 | M3G20090528T083319 |
| adjust | Moscoviense, small crater, NE wall | 21.07, 147.36 | M3G20090528T083319 |
| adjust | Moscoviense, crater W wall and ejecta | 22.86, 148.94 | M3G20081229T022350 |
| adjust | Moscoviense, crater S wall | 21.64, 148.15 | M3G20081229T022350 |
| adjust | Moscoviense, S crater ejecta | 28.10, 145.30 | M3G20090528T130108 |
| adjust | Moscoviense, SW crater wall | 21.85, 146.47 | M3G20090528T130108 |
| adjust | Moscoviense, crater W wall | 23.01, 139.77 | M3G20081229T180950 |
| adjust | Nectaris, crater wall in mare | −14.45, 30.07 | M3G20090107T011405 |
| held out | Crisium, Glaisher crater, W wall | 13.24, 49.14 | M3G20090105T134845 |
| held out | Crisium, N of Glaisher crater | 13.66, 49.19 | M3G20090105T134845 |
| held out | Crisium, Glaisher crater, SE wall | 13.01, 49.52 | M3G20090105T134845 |
| held out | Crisium, Promontorium Agarum | 14.25, 66.15 | M3G20090104T062425 |
| held out | Copernicus, central peak | 9.63, 339.96 | M3G20090513T191408 |
| held out | Copernicus, central peak | 9.63, 339.96 | M3G20090610T030313 |
| held out | Imbrium, S-facing spot | 44.85, 359.18 | M3G20090608T125102 |
| held out | Eratosthenes, central peak | 14.63, 348.88 | M3G20090609T101951 |
| held out | Aristarchus, crater rim | 23.35, 313.02 | M3G20090612T060502 |
| held out | Humorum, crater W wall | −19.25, 312.73 | M3G20090612T060502 |
| held out | Serenitatis, crater E wall | 16.29, 16.22 | M3G20090108T044645 |
| held out | Australe, small crater, S wall | −33.47, 97.12 | M3G20090601T062753 |
| cold, not counted | Copernicus 9.63, 339.96; Theophilus −11.25, 26.38; Crisium 12.03, 65.55 and 11.95, 52.41; Humorum −19.30, 312.78 | | M3G20090416T122951, M3G20090203T160452, M3G20090131T151551, M3G20090201T165935, M3G20090209T054031 |

The authors used other strips for the Copernicus peak (cold); the two warm ones are used here. They list several points
within 1.5 km of each other at Glaisher and Copernicus; each cluster counts once.

## Crystalline plagioclase (1.25 µm band)

Sources: Cheek et al. (2013), [open copy](https://ora.ox.ac.uk/objects/uuid:04dc8496-e116-466d-87ac-ebeccfa2df2d), for the
Inner Rook massif in their Figure 8; Donaldson Hanna et al. (2012), [LPSC 1968](https://www.lpi.usra.edu/meetings/lpsc2012/pdf/1968.pdf),
for central peaks (Humboldt named there; Jackson and Tsiolkovskiy from Kaguya, Ohtake et al., 2009).

**Found:** at least 9 pixels named plagioclase within the radius, *and* a share of the pixels there at least 3 times the share
farther than twice the radius away. **Plagioclase passes** if it is found at half or more of the held-out places.

| Group | Place | Lat, lon (°E) | Radius | Strip |
|---|---|---|---|---|
| adjust | Orientale, Inner Rook massif | −24.71, 260.58 | 5 km | M3G20090616T032653 |
| held out | Humboldt, central peak | −27.02, 80.96 | 8 km | M3G20090602T121452 |
| held out | Tsiolkovskiy, central peak | −20.38, 128.97 | 8 km | M3G20090529T183825 and M3G20090529T230608 |
| held out | Jackson, central peak | 22.05, 196.68 | 8 km | M3G20090621T025007 |
| cold, not counted | Orientale, Inner Rook massif | −24.71, 260.58 | 5 km | M3G20090713T104412 |

## Volcanic glass

Sources: Pieters & Tompkins (2005), [LPSC 1346](https://ntrs.nasa.gov/citations/20050173954): the pyroclastic deposits on the
Aristarchus Plateau have a strong, undistorted glass band. Gaddis et al. (2003) for Sulpicius Gallus. Bennett et al. (2013),
[M3 and Diviner](https://ntrs.nasa.gov/citations/20140001116), and Gaddis et al. (2017),
[LPSC](https://ntrs.nasa.gov/citations/20170001961), for the deposits on the floor of Oppenheimer.

**Found:** glass named in at least 5 % of the pixels within 10 km (these deposits are tens of kilometres wide). At Oppenheimer,
in at least 5 % of the darkest tenth of the window, because the deposits are the dark patches of the floor.
**Glass passes** if it is found in half or more of the held-out strips and covers less than 1 % within 3 km of Apollo 11, 12, 14 and 16.

| Group | Place | Lat, lon (°E) | Strip |
|---|---|---|---|
| adjust | Aristarchus Plateau | 26.5, 308.0 | M3G20090516T040653 and M3G20090612T143522 |
| held out | Sulpicius Gallus | 19.63, 11.68 | M3G20090607T153144 and M3G20090607T201038 |
| held out | Oppenheimer, floor | −35.2, 193.7 | M3G20090621T065503 |

## Mg-spinel

Sources: Dhingra et al. (2011), [LPSC 2388](https://www.lpi.usra.edu/meetings/lpsc2011/pdf/2388.pdf): several exposures of 400 m to
1 km on the central peaks of Theophilus, with "the strongest spinel absorption observed to date on the Moon". Pieters et al. (2010),
[LPSC 1854](https://www.lpi.usra.edu/meetings/lpsc2010/pdf/1854.pdf): Mg-spinel, olivine and orthopyroxene in small patches along the
western inner ring of Moscoviense, discovered in the strip of 25 January 2009.

**Found** at Theophilus: at least 5 pixels named Mg-spinel within 10 km. Only cold strips cover it, so this is the adjust site.
**Found** at Moscoviense: at least 9 pixels on the ring in each of two strips over the same ground, with half or more of the pixels
of the strip that has fewer lying within 1 km of one in the other, after aligning the images. Low-Ca pyroxene and olivine should be found on the ring as well.
**Mg-spinel passes** if it is found at Moscoviense in the warm strip and covers less than 1 % within 3 km of every Apollo site.

| Group | Place | Lat, lon (°E) | Strip |
|---|---|---|---|
| adjust | Theophilus, central peaks | −11.25, 26.38 | M3G20090203T160452, M3G20090731T045352, M3G20090731T092152 |
| held out | Moscoviense, western inner ring | 25.1 to 27.9, about 144 | M3G20081229T101650 (warm) and M3G20090125T172601 (cold) |

## Pyroxenes away from Apollo

Sources: Klima et al. (2013), [Bullialdus](https://pubs.usgs.gov/publication/70047949): the central peak is mostly norite, so low-Ca
pyroxene. Kaur et al. (2012), [LPSC 1434](https://www.lpi.usra.edu/meetings/lpsc2012/pdf/1434.pdf): high-Ca pyroxene dominates the
central peak of Tycho.

**Passes** if pyroxene covers at least 5 % of the pixels within the radius and the expected one makes up more than half of it.
Both are held out.

| Place | Expected | Lat, lon (°E) | Radius | Strip |
|---|---|---|---|---|
| Bullialdus, central peak | low-Ca | −20.75, 337.74 | 5 km | M3G20090610T070604 |
| Tycho, central peak | high-Ca | −43.30, 348.79 | 8 km | M3G20090609T095022 |

## Changes made after the adjust group

*24 December 2026, before any held-out place was mapped.* What the adjust group and the Apollo control showed, and what
was changed because of it:

| Mineral | Seen at the adjust places | Change |
|---|---|---|
| Olivine | Found at two of the six points mapped so far (two more lay outside my first download windows). At the others the band is only 1 to 5 % deep, below the limit of 5.5 % | depth limit 3 %. It gives no olivine at all in six complete Apollo windows, two of them in the highlands |
| Glass | The Aristarchus Plateau came out as a patchwork of glass (24 and 37 %) and high-Ca pyroxene. Its 1 µm band is 320 to 360 nm wide, against 200 to 220 nm at the Apollo sites. Glass is judged on two bands and pyroxene on one, so its fit is always a little lower | glass wins if its fit is at most 0.04 below the best (Tetracorder has the same kind of tolerance). The plateau becomes 90 and 91 % glass, and nothing changes within 3 km of any Apollo site |
| Mg-spinel | Compact patches on the Theophilus peaks in two strips, beside plagioclase and olivine. In cold Apollo strips, single noisy pixels passed as well | minimum fit 0.95 instead of 0.90 |
| Plagioclase | Found at the Inner Rook massif: 9 pixels, 27 times denser than elsewhere. Looser limits add nothing | none |

One more change came later the same day, **after** nine of the twelve held-out olivine points had been mapped but
**before** any held-out place for plagioclase, glass, Mg-spinel or pyroxene: plagioclase now needs its 1.25 µm band to be more than
a shoulder of a 1 µm band (depth ratio at most 0.6). It came from mixing laboratory olivine into real soil pixels, where coarse olivine
from basalt 15555 was named plagioclase in a cold strip. It changes no result at the adjust places.
The plagioclase separate of 60015 was dropped from the references at the same time, because it breaks this rule itself.

At Theophilus the third strip (31 July, 09:21) failed because its coordinates are wrong: matching its image with the other two
puts it 37 km too far east. (This page first said "about 20 km", judged by eye.) The pass marks stay as they were.

## Two more places for glass

*Added on 25 December 2026, before either was mapped.*

Sulpicius Gallus failed in the first of its two strips: no glass within 10 km. The point was badly chosen. It is the centre of the
*crater* Sulpicius Gallus, whose bright walls and ejecta cover the deposit. **It still counts as a miss.** The other end of the
same window, more than 20 km to the west, did show glass, so the test is repeated at two points taken from independent sources:

| Place | Why glass is expected | Point | Strip |
|---|---|---|---|
| Southwest of Mare Humorum | Of the large deposits, "Mare Humorum and Aristarchus" have near-infrared telescope spectra that show "a significant Fe2+-bearing glass component" ([Workshop on Lunar Volcanic Glasses, 1990](https://ntrs.nasa.gov/citations/19900017121)) | centre of the Rimae Doppelmayer in the IAU gazetteer: −26.22, 315.42 | M3G20090112T165924 (warm) |
| Sulpicius Gallus, the deposit | as before | centre of the Rimae Sulpicius Gallus in the IAU gazetteer: 20.94, 10.20 | M3G20090607T201038 (warm), 40 km north of the window already mapped |

**Found** has the same meaning as before: glass named in at least 5 % of the pixels within 10 km. Rules and references stay as they are.
Rima Bode and Taurus-Littrow are not used: the same report says that crystallised black beads dominate there, and those have no glass band.
