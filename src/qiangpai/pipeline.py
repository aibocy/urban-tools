"""Phase1 流水线：site → envelopes → geojson/dxf/csv。"""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Optional, Union

from .envelope import build_envelopes
from .io_dxf import write_envelopes_dxf
from .io_geojson import load_site_json, write_geojson
from .schemas import DISCLAIMER, Phase1Result, SiteInput


def write_params_table(result: Phase1Result, path: str | Path) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "site_id",
        "height_band",
        "h_m",
        "edge_id",
        "edge_type",
        "district",
        "B8_m",
        "D_m",
        "L_half_m",
        "control_m",
        "basis",
        "area_m2",
        "L_status",
    ]
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for env in result.buildable_envelopes:
            for d in env.edge_details:
                w.writerow(
                    {
                        "site_id": result.site_id,
                        "height_band": env.height_band,
                        "h_m": env.h_m,
                        "edge_id": d.edge_id,
                        "edge_type": d.edge_type,
                        "district": result.district,
                        "B8_m": d.B8_m if d.B8_m is not None else "",
                        "D_m": d.D_m if d.D_m is not None else "",
                        "L_half_m": d.L_half_m if d.L_half_m is not None else "",
                        "control_m": d.control_m,
                        "basis": d.basis,
                        "area_m2": env.area_m2,
                        "L_status": "unknown",
                    }
                )


def run_phase1(
    site: Union[SiteInput, str, Path],
    out_dir: str | Path,
    *,
    basename: str = "demo_envelopes",
) -> Phase1Result:
    """执行 Phase1 并写出 geojson / dxf / params_table.csv。"""
    if not isinstance(site, SiteInput):
        site = load_site_json(site)

    assert site.params is not None
    envelopes, warnings, missing = build_envelopes(site)

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    geojson_path = out_dir / f"{basename}.geojson"
    dxf_path = out_dir / f"{basename}.dxf"
    csv_path = out_dir / "params_table.csv"

    result = Phase1Result(
        site_id=site.site_id,
        district=site.params.district,
        disclaimer=DISCLAIMER,
        buildable_envelopes=envelopes,
        warnings=warnings,
        missing=missing,
        artifacts={
            "geojson": str(geojson_path),
            "dxf": str(dxf_path),
            "params_table": str(csv_path),
        },
    )

    write_geojson(result, site, geojson_path)
    write_envelopes_dxf(result, site, dxf_path)
    write_params_table(result, csv_path)
    return result
