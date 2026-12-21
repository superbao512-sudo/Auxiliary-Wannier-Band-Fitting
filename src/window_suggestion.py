"""dis_win / dis_froz 窗口推荐规则。"""

from .utils import band_markdown
from .empirical import (
    find_gap_below,
    window_for_recommendation,
)

__all__ = [
    "band_markdown",
    "find_gap_below",
    "window_for_recommendation",
]
