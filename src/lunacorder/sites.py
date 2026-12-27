"""Places where we know which minerals the map should show.

``APOLLO``: the landing sites, where the returned samples say what is there. ``PUBLISHED``: places
where other instruments or papers found the minerals that no landing site can test, each with its
source. ``SITES`` holds both.

Coordinates are the lunar module positions measured from LROC images (Wagner et al.,
2017, Icarus 283). They are given to ~10 m; check them against the paper before
quoting them. Expected mineralogy is summarised qualitatively from the returned
samples. It says what feature fitting *should* and *should not* find within a few km
of the LM, which is how the tool's thresholds are validated (see ``validate.py``).

Independence: the M3 ground-truth correction is tied to Apollo 16 soil 62231, and three low-Ca
pyroxene references are rocks and soil from Apollo 16 (60019, 67701) and an Apollo 17 massif
(76015), so those two sites are not fully independent tests. Apollo 17 was also used to choose
the pyroxene rules. Apollo 11, 12, 14 and 15 are independent of all of this. Of the published
places, Theophilus, the Aristarchus Plateau and the Inner Rook were used to adjust the rules for
Mg-spinel, glass and plagioclase; Moscoviense, Copernicus, the rim of Aristarchus and Bullialdus
were not. Results at all of them are in docs/VALIDATION.md.
"""

from __future__ import annotations

from dataclasses import dataclass, field

PYROXENES = ("Low-Ca pyroxene", "High-Ca pyroxene")


@dataclass(frozen=True)
class Site:
    name: str
    lat: float  # degrees N
    lon: float  # degrees E (-180..180)
    setting: str
    expect: tuple[str, ...] = field(default_factory=tuple)  # each of these should be detected
    expect_absent: tuple[str, ...] = field(default_factory=tuple)  # none of these should be
    notes: str = ""
    expect_any: tuple[str, ...] = field(default_factory=tuple)  # at least one of these should be
    main_pyroxene: str | None = None  # the pyroxene that should be the commoner one near the LM
    plain_and_mountains: bool = False  # mare plain beside highland mountains: compare the two
    radius_km: float = 3.0  # how far from the point pixels are counted
    min_pixels: int | None = None  # small exposures: this many pixels count as present, not 5 % of the area
    half_lines: int = 90  # lines to map before and after the point
    source: str = ""  # who found the minerals there; empty for the returned samples
    strips: tuple[str, ...] = field(default_factory=tuple)  # M3 strips that cover it, best first (warm if any)


APOLLO = {
    "apollo11": Site("Apollo 11", 0.6742, 23.4731, "Mare Tranquillitatis, high-Ti mare basalt",
                     expect=("High-Ca pyroxene",), expect_absent=("Mg-spinel", "Olivine", "Plagioclase"),
                     main_pyroxene="High-Ca pyroxene",
                     strips=("M3G20090107T130225",),
                     notes="High-Ti basalt: augite is the main pyroxene. Mature, ilmenite-rich soil, so the "
                           "bands are weak."),
    "apollo12": Site("Apollo 12", -3.0124, -23.4216, "Oceanus Procellarum, low-Ti mare basalt",
                     expect_any=PYROXENES, expect_absent=("Mg-spinel", "Plagioclase"),
                     strips=("M3G20090111T013904", "M3G20090610T113334"),
                     notes="Low-Ti basalts with both pigeonite and augite, so either pyroxene label is correct. "
                           "Olivine basalts too: olivine may appear around fresh craters."),
    "apollo14": Site("Apollo 14", -3.6453, -17.4714, "Fra Mauro Formation, KREEP-rich breccias",
                     expect=("Low-Ca pyroxene",), expect_absent=("Mg-spinel",),
                     main_pyroxene="Low-Ca pyroxene",
                     strips=("M3G20090513T150646", "M3G20090609T230109"),
                     notes="Noritic (low-Ca pyroxene) breccias of Imbrium ejecta."),
    "apollo15": Site("Apollo 15", 26.1322, 3.6339, "Hadley-Apennine: mare basalt next to highland front",
                     expect_any=PYROXENES, expect_absent=("Mg-spinel",), plain_and_mountains=True,
                     strips=("M3G20090109T022525", "M3G20090608T083142"),
                     notes="Low-Ti basalts with pigeonite and augite on the plain, so either pyroxene label is "
                           "correct there; noritic (low-Ca) material on the Apennine Front."),
    "apollo16": Site("Apollo 16", -8.9730, 15.5002, "Descartes highlands, feldspathic breccias",
                     expect=(), expect_absent=("High-Ca pyroxene", "Mg-spinel", "Olivine"),
                     strips=("M3G20090108T044645", "M3G20090607T110414"),
                     notes="Plagioclase-rich, mafic-poor. Mature soils are nearly featureless in the NIR. "
                           "Not fully independent: the ground-truth correction makes average mature highland "
                           "soil match soil 62231 from this site."),
    "apollo17": Site("Apollo 17", 20.1908, 30.7717, "Taurus-Littrow valley",
                     expect=("High-Ca pyroxene",), expect_absent=("Mg-spinel", "Plagioclase"),
                     main_pyroxene="High-Ca pyroxene", plain_and_mountains=True,
                     strips=("M3G20090107T011405", "M3G20090606T053022"),
                     notes="Valley floor: high-Ti basalt (augite, ilmenite) and dark mantle glass beads "
                           "(orange/black glass, e.g. 74220). North/South Massifs: noritic breccias "
                           "(low-Ca pyroxene), a few km from the LM."),
}

PUBLISHED = {
    "copernicus": Site("Copernicus central peaks", 9.63, -20.04, "central peaks of a 96 km crater",
                       expect=("Olivine",), radius_km=10.0, min_pixels=9,
                       strips=("M3G20090610T030313", "M3G20090513T191408"),
                       source="Kaguya and M3: Arnold et al. (2016), Table 1a",
                       notes="Olivine-rich peaks, first seen with telescopes (Pieters, 1982). In the strip of 13 May "
                             "2009, much of the olivine along the left edge of the image is false: two other orbits "
                             "over the same ground do not show it."),
    "aristarchus": Site("Aristarchus crater rim", 23.35, -46.98, "south-east rim and ejecta",
                        expect=("Olivine",), min_pixels=9, strips=("M3G20090612T060502",),
                        source="Kaguya and M3: Arnold et al. (2016), Table 1a"),
    "theophilus": Site("Theophilus central peaks", -11.25, 26.38, "central peaks of a 99 km crater",
                       expect=("Mg-spinel", "Plagioclase", "Olivine"), radius_km=10.0, min_pixels=9,
                       strips=("M3G20090203T160452", "M3G20090731T045352"),
                       source="M3: Dhingra et al. (2011), LPSC 2388",
                       notes="Only cold-detector strips cover it."),
    "moscoviense": Site("Moscoviense, western ring", 26.5, 144.0, "inner ring of the Moscoviense basin, far side",
                        expect=("Mg-spinel", "Olivine", "Low-Ca pyroxene"), radius_km=45.0, min_pixels=9,
                        half_lines=300, strips=("M3G20081229T101650", "M3G20090125T172601"),
                        source="M3: Pieters et al. (2010), LPSC 1854",
                        notes="Where Mg-spinel was first found on the Moon: small patches of spinel, olivine and "
                              "orthopyroxene along the ring. High-Ca pyroxene is the mare to the east."),
    "plateau": Site("Aristarchus Plateau", 26.5, -52.0, "large pyroclastic deposit",
                    expect=("Fe-bearing glass",), radius_km=10.0,
                    strips=("M3G20090516T040653", "M3G20090612T143522"),
                    source="telescopic spectra: Pieters & Tompkins (2005), LPSC 1346"),
    "rook": Site("Inner Rook massif, Orientale", -24.71, -99.42, "mountain ring of the Orientale basin",
                 expect=("Plagioclase",), radius_km=5.0, min_pixels=9, strips=("M3G20090616T032653",),
                 source="M3: Cheek et al. (2013), Figure 8",
                 notes="Pure anorthosite in exposures that are often smaller than 1 km."),
    "bullialdus": Site("Bullialdus central peak", -20.75, -22.26, "central peak of a 61 km crater",
                       expect=("Low-Ca pyroxene",), main_pyroxene="Low-Ca pyroxene", radius_km=5.0,
                       strips=("M3G20090610T070604",), source="M3: Klima et al. (2013), norite"),
}

SITES = {**APOLLO, **PUBLISHED}
