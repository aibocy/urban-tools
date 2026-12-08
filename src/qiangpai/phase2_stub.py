"""Phase2 接口预告（仅 stub，不拼户型）。

输入：Phase1 envelope[band] + 配置户型库（SU_FLOOR mm→m）
输出：楼栋 footprint GeoJSON/DXF + 户数/面积草稿表（本轮不实现）
约束：footprint ⊆ 对应高度档外包；间距/消防通道下轮
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Optional

from .schemas import BuildableEnvelope, SiteInput

from .layout.common import standard_units_catalog

DEFAULT_UNIT_CATALOG_REF = str(standard_units_catalog().parent)


@dataclass
class Phase2Input:
    site_id: str
    envelopes_by_band: dict[str, BuildableEnvelope]
    unit_catalog_ref: str = DEFAULT_UNIT_CATALOG_REF
    target_bands: list[str] = field(default_factory=lambda: ["H24", "H60", "H100"])


@dataclass
class Phase2DraftResult:
    site_id: str
    status: str = "stub"
    footprints: list[dict[str, Any]] = field(default_factory=list)
    unit_counts: list[dict[str, Any]] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    artifacts: dict[str, str] = field(default_factory=dict)


def build_phase2_input_from_site(site: SiteInput, envelopes: list[BuildableEnvelope]) -> Phase2Input:
    ref = (site.params.unit_catalog_ref if site.params else None) or DEFAULT_UNIT_CATALOG_REF
    return Phase2Input(
        site_id=site.site_id,
        envelopes_by_band={e.height_band: e for e in envelopes},
        unit_catalog_ref=ref,
    )


def run_phase2_stub(inp: Phase2Input) -> Phase2DraftResult:
    """本轮仅返回合同占位，不读户型库、不写 footprint。"""
    return Phase2DraftResult(
        site_id=inp.site_id,
        status="stub",
        notes=[
            "Phase2 未实现：不拼户型",
            f"unit_catalog_ref={inp.unit_catalog_ref}",
            f"bands={sorted(inp.envelopes_by_band)}",
            "下轮：footprint ⊆ envelope[band]；间距/消防另议",
        ],
    )
