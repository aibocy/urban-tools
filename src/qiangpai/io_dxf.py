"""ezdxf：读红线（可选）/ 写分图层 DXF。"""

from __future__ import annotations

from pathlib import Path
from typing import Optional

import ezdxf
from ezdxf import colors
from ezdxf.enums import TextEntityAlignment

from .schemas import Phase1Result, SiteInput

LAYER_COLORS = {
    "SITE_BOUNDARY": colors.WHITE,
    "ROAD_EDGE": colors.CYAN,
    "ENV_H24": colors.GREEN,
    "ENV_H60": colors.MAGENTA,
    "ENV_H100": colors.RED,
    "ANNOT_SETBACK": colors.YELLOW,
}


def _add_lwpoly(msp, coords, layer: str, close: bool = True) -> None:
    pts = [(float(x), float(y)) for x, y in coords]
    if close and pts and pts[0] != pts[-1]:
        # lwpolyline close flag handles closure
        pass
    msp.add_lwpolyline(pts, close=close, dxfattribs={"layer": layer})


def write_envelopes_dxf(
    result: Phase1Result,
    site: SiteInput,
    path: str | Path,
) -> None:
    doc = ezdxf.new("R2010")
    for name, col in LAYER_COLORS.items():
        if name not in doc.layers:
            doc.layers.add(name, color=col)

    doc.units = 6  # metres
    msp = doc.modelspace()
    _add_lwpoly(msp, site.site_boundary, "SITE_BOUNDARY", close=True)

    for r in site.road_edges:
        _add_lwpoly(msp, r.coords, "ROAD_EDGE", close=False)

    layer_map = {"H24": "ENV_H24", "H60": "ENV_H60", "H100": "ENV_H100"}
    for env in result.buildable_envelopes:
        if not env.polygon_coords:
            continue
        layer = layer_map.get(env.height_band, f"ENV_{env.height_band}")
        if layer not in doc.layers:
            doc.layers.add(layer, color=colors.WHITE)
        _add_lwpoly(msp, env.polygon_coords, layer, close=True)

    # 角注：site_id + district
    msp.add_text(
        f"{result.site_id} | district={result.district} | 示意非报批",
        height=2.0,
        dxfattribs={"layer": "ANNOT_SETBACK"},
    ).set_placement((0, -8), align=TextEntityAlignment.LEFT)

    Path(path).parent.mkdir(parents=True, exist_ok=True)
    doc.saveas(str(path))


def read_boundary_from_dxf(
    path: str | Path,
    layer: str = "SITE_BOUNDARY",
) -> list[tuple[float, float]]:
    """从 DXF 指定图层读第一条闭合 LWPOLYLINE 作为红线。"""
    doc = ezdxf.readfile(str(path))
    msp = doc.modelspace()
    for e in msp.query(f'LWPOLYLINE[layer=="{layer}"]'):
        pts = [(float(p[0]), float(p[1])) for p in e.get_points("xy")]
        if e.is_closed and len(pts) >= 3:
            return pts
    for e in msp.query(f'POLYLINE[layer=="{layer}"]'):
        pts = [(float(v.dxf.location.x), float(v.dxf.location.y)) for v in e.vertices]
        if len(pts) >= 3:
            return pts
    raise ValueError(f"DXF 中未找到图层 {layer} 的多段线")
