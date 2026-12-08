"""输入/输出数据结构（TypedDict + dataclass）。"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Literal, Optional, TypedDict

District = Literal["old_city", "other"]
UseType = Literal["residential", "non_residential"]
StoriesClass = Literal["low_mid", "high"]
OrientationRole = Literal["main", "secondary"]
EdgeType = Literal["boundary", "road"]


class HeightBandDict(TypedDict, total=False):
    id: str
    h_m: float
    label: str
    stories_class: StoriesClass


class SiteParamsDict(TypedDict, total=False):
    district: District
    use: UseType
    height_bands: list[HeightBandDict]
    default_orientation_role: OrientationRole
    orientation_role_by_band_edge: dict[str, dict[str, OrientationRole]]
    orientation_evidence_by_band_edge: dict[str, dict[str, str]]
    unit_catalog_ref: Optional[str]  # Phase2 预留
    sunlight_mode: Optional[str]  # Phase3 预留


@dataclass
class RoadEdge:
    edge_id: str
    coords: list[tuple[float, float]]  # LineString
    width_m: float
    class_: str = "urban"
    touches_boundary: bool = True


@dataclass
class NeighborBuilding:
    building_id: str
    footprint_coords: list[list[tuple[float, float]]]
    height_m: float
    use: UseType = "residential"
    orientation: str = "south"
    orientation_role_vs_site: OrientationRole = "main"


@dataclass
class HeightBand:
    id: str
    h_m: float
    label: str
    stories_class: StoriesClass


@dataclass
class SiteParams:
    district: District
    use: UseType
    height_bands: list[HeightBand]
    default_orientation_role: OrientationRole = "main"
    unit_catalog_ref: Optional[str] = None
    sunlight_mode: Optional[str] = None
    orientation_role_by_band_edge: dict[str, dict[str, OrientationRole]] = field(default_factory=dict)
    orientation_evidence_by_band_edge: dict[str, dict[str, str]] = field(default_factory=dict)


@dataclass
class SiteInput:
    site_id: str
    site_boundary: list[tuple[float, float]]  # exterior ring, closed or open
    road_edges: list[RoadEdge] = field(default_factory=list)
    neighbor_buildings: list[NeighborBuilding] = field(default_factory=list)
    params: Optional[SiteParams] = None
    crs: str = "local-meters"


@dataclass
class EdgeSetback:
    edge_id: str
    edge_type: EdgeType
    B8_m: Optional[float]
    D_m: Optional[float]
    L_half_m: Optional[float]  # 0.5L；未知则为 None
    control_m: float
    basis: str  # "B8" | "D_road" | "max(0.5L,B8)" | ...


@dataclass
class BuildableEnvelope:
    height_band: str
    h_m: float
    label: str
    setback_m_by_edge: dict[str, float]
    setback_basis_by_edge: dict[str, str]
    polygon_coords: Optional[list[tuple[float, float]]]
    area_m2: float
    notes: list[str] = field(default_factory=list)
    edge_details: list[EdgeSetback] = field(default_factory=list)


@dataclass
class Phase1Result:
    site_id: str
    district: District
    disclaimer: str
    buildable_envelopes: list[BuildableEnvelope]
    warnings: list[str] = field(default_factory=list)
    missing: list[str] = field(default_factory=list)
    artifacts: dict[str, str] = field(default_factory=dict)
    raw: dict[str, Any] = field(default_factory=dict)


DEFAULT_HEIGHT_BANDS: list[HeightBand] = [
    HeightBand(id="H24", h_m=24.0, label="H≤24", stories_class="low_mid"),
    HeightBand(id="H60", h_m=59.0, label="24<H<60", stories_class="high"),
    HeightBand(id="H100", h_m=100.0, label="H≥60", stories_class="high"),
]

DISCLAIMER = (
    "方案示意，非报批；规则源 skill19 / 广州技规2019摘录；"
    "不同基准（用地红线 vs 道路红线）分别记录，不直接数值相加"
)
