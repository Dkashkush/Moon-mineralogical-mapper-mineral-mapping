"""Expert-system definitions: which features identify which material.

Tetracorder's accuracy comes less from its fitting maths than from its curated
rules: which absorption features are diagnostic for each material, where their
continua sit, and what thresholds separate a detection from noise. Here those
rules live in a YAML file (see ``data/lunar_m3.yaml``) so they can be read,
cited, reviewed and extended without touching code.

YAML layout::

    name: lunar-m3
    wavelength_range_nm: [540, 2500]
    min_reference_depth: 0.02              # references must show each feature at least this deep
    groups:
      mafic: "Fe2+ crystal-field absorptions"
    materials:
      - name: Olivine
        group: mafic
        color: "#2ca25f"
        references: ["^Olivine_"]          # regex on library spectrum names
        exclude: []                        # regex to drop matching references
        features:
          - name: 1 um composite band
            left: [690, 760]               # continuum interval (nm)
            right: [1540, 1660]
            weight: 1                      # optional; default = area of the reference's band
        present:                           # optional: bands that must be there, whatever their shape
          - name: 2 um band
            left: [1540, 1660]
            right: [2380, 2500]
            min_ratio: 0.2                 # at least 20 % as deep as the first feature
        absent:                            # features that must NOT be present
          - name: 2 um pyroxene band
            left: [1540, 1660]
            right: [2380, 2500]
            max_depth: 0.03
            max_ratio: 0.25                # optional: also <= 25 % of the first feature's depth
            or_max_ratio: 0.2              # optional: or up to 20 % of the first feature's depth
        min_fit: 0.85
        min_depth: 0.03
        min_snr: 3
        wins_within: 0.04                  # optional: wins if its fit is at most 0.04 below the best
        clear_depth: 0.055                 # optional: shallower detections stay, but are marked unclear
        clear_max_reflectance: 0.13        # optional: so are detections on ground brighter than this at 1.58 um
"""

from __future__ import annotations

from dataclasses import dataclass, field
from importlib import resources
from pathlib import Path

import yaml


@dataclass
class FeatureDef:
    name: str
    left: tuple[float, float]
    right: tuple[float, float]
    min_fit: float = 0.0
    # Share of this feature in the material's fit and depth. None = the area of the reference's
    # own band (Tetracorder's rule). 0 = the band must be present but does not affect the match.
    weight: float | None = None


@dataclass
class AbsentDef:
    name: str
    left: tuple[float, float]
    right: tuple[float, float]
    max_depth: float
    max_ratio: float | None = None  # also require depth <= max_ratio x the first feature's fitted depth
    # raise the limit to this share of the first feature's fitted depth where that is more than max_depth
    or_max_ratio: float | None = None


@dataclass
class PresentDef:
    """A band that must be there, measured without a reference shape (Tetracorder: feature-ratio constraint)."""

    name: str
    left: tuple[float, float]
    right: tuple[float, float]
    min_ratio: float  # depth >= min_ratio x the first feature's fitted depth


@dataclass
class MaterialDef:
    name: str
    group: str
    references: list[str]
    features: list[FeatureDef]
    exclude: list[str] = field(default_factory=list)
    absent: list[AbsentDef] = field(default_factory=list)
    present: list[PresentDef] = field(default_factory=list)
    min_fit: float = 0.8
    min_depth: float = 0.02
    min_snr: float = 0.0
    # Named if it passes its rules and its fit is at most this much below the best (Tetracorder's class tolerance)
    wins_within: float = 0.0
    clear_depth: float = 0.0  # its name counts as clear only where the band is at least this deep
    clear_max_reflectance: float | None = None  # ... and the ground at most this bright at 1.58 um
    color: str = "#888888"
    notes: str = ""


@dataclass
class ExpertSystem:
    name: str
    wavelength_range_nm: tuple[float, float]
    groups: dict[str, str]
    materials: list[MaterialDef]
    # A reference spectrum is used only if every diagnostic feature is at least this deep in it.
    # Lab spectra with a barely visible band (e.g. Fe-poor anorthite, 0.2 %) define no usable
    # band shape, and scaling them up to a pixel's depth mostly fits noise.
    min_reference_depth: float = 0.02

    def materials_in(self, group: str) -> list[int]:
        return [i for i, m in enumerate(self.materials) if m.group == group]

    @classmethod
    def from_yaml(cls, path: str | Path) -> "ExpertSystem":
        return cls.from_dict(yaml.safe_load(Path(path).read_text(encoding="utf-8")))

    @classmethod
    def builtin(cls, name: str = "lunar_m3") -> "ExpertSystem":
        text = resources.files("lunacorder.data").joinpath(f"{name}.yaml").read_text(encoding="utf-8")
        return cls.from_dict(yaml.safe_load(text))

    @classmethod
    def from_dict(cls, cfg: dict) -> "ExpertSystem":
        materials = []
        for m in cfg["materials"]:
            if m["group"] not in cfg["groups"]:
                raise ValueError(f"Material {m['name']} uses undefined group {m['group']}")
            if not m.get("features"):
                raise ValueError(f"Material {m['name']} needs at least one feature")
            weights = [f.get("weight") for f in m["features"]]
            if any(w is not None for w in weights) and (None in weights or min(weights) < 0 or sum(weights) <= 0):
                raise ValueError(f"Material {m['name']}: give every feature a weight >= 0 (not all 0), or none")
            materials.append(MaterialDef(
                name=m["name"],
                group=m["group"],
                references=list(m["references"]),
                exclude=list(m.get("exclude", [])),
                features=[FeatureDef(name=f["name"], left=_pair(f["left"]), right=_pair(f["right"]),
                                     min_fit=float(f.get("min_fit", 0.0)),
                                     weight=float(f["weight"]) if "weight" in f else None)
                          for f in m["features"]],
                absent=[AbsentDef(name=a["name"], left=_pair(a["left"]), right=_pair(a["right"]),
                                  max_depth=float(a["max_depth"]),
                                  max_ratio=float(a["max_ratio"]) if "max_ratio" in a else None,
                                  or_max_ratio=float(a["or_max_ratio"]) if "or_max_ratio" in a else None)
                        for a in m.get("absent", [])],
                present=[PresentDef(name=p["name"], left=_pair(p["left"]), right=_pair(p["right"]),
                                    min_ratio=float(p["min_ratio"])) for p in m.get("present", [])],
                min_fit=float(m.get("min_fit", 0.8)),
                min_depth=float(m.get("min_depth", 0.02)),
                min_snr=float(m.get("min_snr", 0.0)),
                wins_within=float(m.get("wins_within", 0.0)),
                clear_depth=float(m.get("clear_depth", 0.0)),
                clear_max_reflectance=(float(m["clear_max_reflectance"]) if "clear_max_reflectance" in m
                                       else None),
                color=str(m.get("color", "#888888")),
                notes=str(m.get("notes", "")),
            ))
        return cls(
            name=str(cfg.get("name", "unnamed")),
            wavelength_range_nm=_pair(cfg.get("wavelength_range_nm", (0, 1e9))),
            groups=dict(cfg["groups"]),
            materials=materials,
            min_reference_depth=float(cfg.get("min_reference_depth", 0.02)),
        )


def _pair(values) -> tuple[float, float]:
    a, b = (float(v) for v in values)
    if b < a:
        raise ValueError(f"Interval {values} is reversed")
    return a, b
