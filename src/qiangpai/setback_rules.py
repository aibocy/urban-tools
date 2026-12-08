"""广州技规 2019 附表八 / 附表九查表（skill 19 摘录硬编码）。

来源：skill `19` / tables-7-11.txt（第168号令修订文本官方PDF页58–60 摘录）。
不得从表外常识补数。工业档仅在调用方显式传入 use_industrial 时使用。
"""

from __future__ import annotations

from typing import Literal, Optional
from pathlib import Path
import math
import yaml

DEFAULT_CONFIG = Path(__file__).resolve().parents[2] / "configs/setbacks_guangzhou.yaml"

def validate_district(district):
    if district != "other":
        raise ValueError("冼村北 Phase1 仅允许 district=other（非旧城区）；禁止 old_city")

def load_config(path=DEFAULT_CONFIG):
    config = yaml.safe_load(Path(path).read_text(encoding="utf-8"))
    meta = config["meta"]
    validate_district(meta["district_code"])
    if meta["old_town"] is not False or meta["district_class"] != "non_old_town":
        raise ValueError("配置须 district_class=non_old_town 且 old_town=false")
    return config

def _positive(value, name):
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be finite and positive")


District = Literal["old_city", "other"]
UseType = Literal["residential", "non_residential"]
StoriesClass = Literal["low_mid", "high"]
OrientationRole = Literal["main", "secondary"]

# ---------------------------------------------------------------------------
# 附表八：最小退界 B8（米）
# 朝向 × 层数 × 居住/非居住
# 低多层：max(0.3H,6) 主 / max(0.25H,4) 次；高层：主12；次居住10 / 非居住12
# ---------------------------------------------------------------------------

def min_boundary_setback_m(
    H: float,
    stories_class: StoriesClass,
    orientation_role: OrientationRole,
    use: UseType,
) -> float:
    """返回附表八最小退界 B8（米）。

    注意：完整退界为 B = max(0.5×L, B8)。L 依赖邻栋时由调用方计算；
    Phase1 邻栋未知则仅用本函数返回值。
    """
    _positive(H, "H")
    if stories_class not in ("high", "low_mid") or orientation_role not in ("main", "secondary") or use not in ("residential", "non_residential"):
        raise ValueError("（编码待核）/??/??")
    table = load_config()["boundary_setbacks"][stories_class][orientation_role]
    if stories_class == "high":
        return float(table[use])
    return round(max(table["height_factor"] * H, table["minimum_m"]), 6)


def boundary_setback_with_L(
    H: float,
    stories_class: StoriesClass,
    orientation_role: OrientationRole,
    use: UseType,
    L: Optional[float],
) -> tuple[float, Optional[float], str]:
    """计算退界控制值。

    返回 (B_control, half_L_or_None, basis_label)。
    L 未知时只用 B8，basis='B8'。
    """
    b8 = min_boundary_setback_m(H, stories_class, orientation_role, use)
    if L is None:
        return b8, None, "B8"
    half_l = 0.5 * L
    control = max(half_l, b8)
    return control, half_l, "max(0.5L,B8)"


# ---------------------------------------------------------------------------
# 附表九：一般城市道路退让 D（米）
# 行：W 档 × 区域/类型；列：H≤24 / 24<H<60 / H≥60
# ---------------------------------------------------------------------------



def _w_bin(W: float) -> str:
    if W >= 40.0:
        return "W40+"
    if W > 15.0:
        return "W15_40"
    return "W15-"


def _h_col(H: float) -> int:
    """0: H≤24, 1: 24<H<60, 2: H≥60。"""
    if H <= 24.0:
        return 0
    if H < 60.0:
        return 1
    return 2


def road_setback_m(
    W: float,
    H: float,
    district: District,
    use: UseType,
    *,
    industrial: bool = False,
) -> float:
    """返回附表九一般城市道路退让 D（米）。

    district='other' → 其他地区；默认民用。industrial=True 时走工业列。
    冼村北试点必须 district='other'。
    """
    validate_district(district)
    _positive(W, "W")
    _positive(H, "H")
    if industrial or use not in ("residential", "non_residential"):
        raise ValueError("Phase1 （编码待核）")
    return float(load_config()["road_setbacks"]["other_civil"][_w_bin(W)][_h_col(H)])


def neighbor_setback_hook(
    *args,
    **kwargs,
) -> Optional[float]:
    """邻栋间距→单侧退让 hook。Phase1 不计算，恒返回 None。

    完整路径需第三十五条 L（附表五/六），再取 0.5L 参与退界。
    """
    return None
