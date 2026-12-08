"""qiangpai — Phase 1 用地条件分析：红线 + 道路/邻栋退让 → 分高度可建线。"""

__version__ = "0.1.0"

from .pipeline import run_phase1

__all__ = ["run_phase1", "__version__"]
