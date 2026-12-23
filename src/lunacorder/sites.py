"""Ground-truth sites: Apollo landing sites with sample-based expectations.

Coordinates are the lunar module positions measured from LROC images (Wagner et al.,
2017, Icarus 283). They are given to ~10 m; check them against the paper before
quoting them. Expected mineralogy is summarised qualitatively from the returned
samples. It says what feature fitting *should* and *should not* find within a few km
of the LM, which is how the tool's thresholds are validated (see ``validate.py``).

Independence: the M3 ground-truth correction is tied to Apollo 16 soil 62231, and three low-Ca
pyroxene references are rocks and soil from Apollo 16 (60019, 67701) and an Apollo 17 massif
(76015), so those two sites are not fully independent tests. Apollo 17 was also used to choose
the v0.3 rules. Apollo 11, 12, 14 and 15 are independent of all of this. Results at all six
sites are in docs/VALIDATION.md.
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
    strips: tuple[str, ...] = field(default_factory=tuple)  # warm-detector M3 strips that cover the LM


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
