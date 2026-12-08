"""GeoJSON 读写。"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Optional

from .schemas import (
    DEFAULT_HEIGHT_BANDS,
    DISCLAIMER,
    HeightBand,
    NeighborBuilding,
    Phase1Result,
    RoadEdge,
    SiteInput,
    SiteParams,
)


def _coords_to_tuples(coords: list) -> list[tuple[float, float]]:
    return [(float(c[0]), float(c[1])) for c in coords]


def load_site_json(path: str | Path) -> SiteInput:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    return site_from_dict(data)


def site_from_dict(data: dict[str, Any]) -> SiteInput:
    from .setback_rules import validate_district
    sb = data["site_boundary"]
    if isinstance(sb, dict) and len(sb.get("coordinates", [0])) > 1:
        raise ValueError("Phase1 ???????")
    if isinstance(sb, dict) and sb.get("type") == "Polygon":
        ring = _coords_to_tuples(sb["coordinates"][0])
    elif isinstance(sb, dict) and sb.get("type") == "Feature":
        ring = _coords_to_tuples(sb["geometry"]["coordinates"][0])
    else:
        # 允许直接给坐标环
        ring = _coords_to_tuples(sb if isinstance(sb, list) else sb["coordinates"])

    roads: list[RoadEdge] = []
    for r in data.get("road_edges") or []:
        g = r["geometry"]
        coords = _coords_to_tuples(g["coordinates"] if g.get("type") == "LineString" else g)
        roads.append(
            RoadEdge(
                edge_id=r.get("edge_id", f"R{len(roads)}"),
                coords=coords,
                width_m=float(r["width_m"]),
                class_=r.get("class", "urban"),
                touches_boundary=bool(r.get("touches_boundary", True)),
            )
        )

    neighbors: list[NeighborBuilding] = []
    for n in data.get("neighbor_buildings") or []:
        fp = n["footprint"]
        rings = fp["coordinates"] if fp.get("type") == "Polygon" else fp
        neighbors.append(
            NeighborBuilding(
                building_id=n.get("building_id", f"N{len(neighbors)}"),
                footprint_coords=[[(float(x), float(y)) for x, y in ring] for ring in rings],
                height_m=float(n["height_m"]),
                use=n.get("use", "residential"),
                orientation=n.get("orientation", "south"),
                orientation_role_vs_site=n.get("orientation_role_vs_site", "main"),
            )
        )

    pdata = data.get("params") or {}
    if "district" not in pdata:
        raise ValueError("params.district 必需（old_city|other）；冼村北用 other")
    validate_district(pdata["district"])
    bands_raw = pdata.get("height_bands")
    if bands_raw:
        bands = [
            HeightBand(
                id=b["id"],
                h_m=float(b["h_m"]),
                label=b.get("label", b["id"]),
                stories_class=b.get("stories_class", "high"),
            )
            for b in bands_raw
        ]
    else:
        bands = list(DEFAULT_HEIGHT_BANDS)

    params = SiteParams(
        district=pdata["district"],
        use=pdata.get("use", "residential"),
        height_bands=bands,
        default_orientation_role=pdata.get("default_orientation_role", "main"),
        unit_catalog_ref=pdata.get("unit_catalog_ref"),
        sunlight_mode=pdata.get("sunlight_mode"),
    )

    return SiteInput(
        site_id=data.get("site_id", "unknown"),
        site_boundary=ring,
        road_edges=roads,
        neighbor_buildings=neighbors,
        params=params,
        crs=data.get("crs", "local-meters"),
    )


def result_to_geojson_fc(result: Phase1Result, site: SiteInput) -> dict[str, Any]:
    features: list[dict[str, Any]] = []
    # 红线
    ring = list(site.site_boundary)
    if ring[0] != ring[-1]:
        ring = ring + [ring[0]]
    features.append(
        {
            "type": "Feature",
            "properties": {"layer": "SITE_BOUNDARY", "site_id": site.site_id},
            "geometry": {"type": "Polygon", "coordinates": [ring]},
        }
    )
    for r in site.road_edges:
        features.append(
            {
                "type": "Feature",
                "properties": {
                    "layer": "ROAD_EDGE",
                    "edge_id": r.edge_id,
                    "width_m": r.width_m,
                },
                "geometry": {"type": "LineString", "coordinates": r.coords},
            }
        )
    layer_map = {"H24": "ENV_H24", "H60": "ENV_H60", "H100": "ENV_H100"}
    for env in result.buildable_envelopes:
        if not env.polygon_coords:
            continue
        layer = layer_map.get(env.height_band, f"ENV_{env.height_band}")
        features.append(
            {
                "type": "Feature",
                "properties": {
                    "layer": layer,
                    "height_band": env.height_band,
                    "h_m": env.h_m,
                    "label": env.label,
                    "area_m2": env.area_m2,
                    "setback_m_by_edge": env.setback_m_by_edge,
                    "setback_basis_by_edge": env.setback_basis_by_edge,
                    "notes": env.notes,
                    "geometry_quality": "conservative_max_buffer_largest_component" if any("????" in w for w in result.warnings) else "convex_edge_offset",
                    "L_status": "unknown",
                },
                "geometry": {"type": "Polygon", "coordinates": [env.polygon_coords]},
            }
        )
    return {
        "type": "FeatureCollection",
        "disclaimer": result.disclaimer,
        "site_id": result.site_id,
        "district": result.district,
        "properties": {"district_code": result.district, "district_class": "non_old_town", "crs": site.crs, "unit": "m", "unit_catalog_ref": site.params.unit_catalog_ref, "sunlight_mode": "deferred", "disclaimer": result.disclaimer},
        "features": features,
    }


def write_geojson(result: Phase1Result, site: SiteInput, path: str | Path) -> None:
    fc = result_to_geojson_fc(result, site)
    Path(path).write_text(json.dumps(fc, ensure_ascii=False, indent=2), encoding="utf-8")
