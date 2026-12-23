"""打印格式 → 互证容差 helper（关键数据权威源治理任务书 v1 §四.2）。

统一规则：**tol(通道对) = 两侧中较粗打印格式的半 ulp**，从 format
字符串推导，不再在 fixture 中散落硬编码。

实证锚点（WP1_REPORT.md:24）：run.hess 全精度 ↔ FFX 7e-10 ↔
CHECKDATA 4.8e-7（6 位）↔ BDFOPT 4.8e-5（4 位）——4.8e-5 是纯打印
舍入（半 ulp），不是算法漂移，即"判据随格式走"的证据。

"不许调和"纪律保持不变：本 helper 只推导判据，不做任何数值调和。
"""

from __future__ import annotations

import re

# 从格式串中截取小数位数：F12.6 / %14.8f / ES14.6E3 / 1PE13.6 / D20.12
_DECIMALS_RE = re.compile(r"\.\s*(\d+)")

# 接受的格式形态前缀（Fortran edit descriptor / C printf / 裸整数位数）
_FORMAT_PREFIX_RE = re.compile(
    r"^(?:\d+PE)?(?:ES|EN|E|F|D|G|L)?\s*", re.IGNORECASE
)


def format_decimals(fmt: str) -> int:
    """从打印格式串推导小数位数 d。

    支持 Fortran 编辑描述符（Fw.d / ESw.dEe / 1PEw.d / Dw.d / Gw.d）与
    C printf（%w.df / %w.de）。无小数点（整数打印）→ d = 0（半 ulp = 0.5）。
    无法解析时抛 ValueError——判据必须显式可推导，不许静默兜底。
    """
    if not isinstance(fmt, str) or not fmt.strip():
        raise ValueError(f"empty print format: {fmt!r}")
    s = fmt.strip().lstrip("%").strip()
    # 归一：剥去已知的 Fortran/C 格式描述符记号（位置不限——"F12.6" 前缀式、
    # "20.10F" printf 尾缀式、"ES14.6E3"/"1PE13.6" 复合式都要归一到 "w.d"）
    s = re.sub(r"(?i)\d*PE", "", s)      # 1PE / PE 指数缩放因子
    s = re.sub(r"(?i)(ES|EN)", "", s)    # ES/EN（须先于单 E）
    s = re.sub(r"(?i)E\d", "", s)        # E3 指数位宽后缀
    s = re.sub(r"(?i)[FEDGLI]", "", s)   # 单字母描述符（含整数 I）
    s = s.strip()
    if not re.fullmatch(r"\d+(?:\.\d+)?", s):
        # 未知描述符/残缺格式：判据必须显式可推导，不许静默兜底
        # （若放行会落 d=0 → 半 ulp=0.5，往宽松方向静默失守）
        raise ValueError(f"unrecognized print format: {fmt!r}")
    m = _DECIMALS_RE.search(s)
    if m is None:
        # 整数格式（如 I5）或裸字段宽：小数位 0
        return 0
    d = int(m.group(1))
    if d < 0:
        raise ValueError(f"negative decimal count in format: {fmt!r}")
    return d


def format_half_ulp(fmt: str) -> float:
    """单个打印格式的半 ulp 容差 = 0.5 × 10^(-d)。

    例：F12.6 → 5e-7（6 位打印的最后位是 1e-6，半 ulp = 5e-7）。
    """
    return 0.5 * 10.0 ** (-format_decimals(fmt))


def parse_format_tolerance(*formats: str) -> float:
    """通道对的互证容差：取所有给定格式中**最粗**（小数位最少）者
    的半 ulp。

    用法（测试中）::

        TEXT_PRINT_TOL = parse_format_tolerance("F12.6")            # 5e-7
        TOL = parse_format_tolerance("F20.14", "F12.6")             # 5e-7

    依据：同一数值若两侧打印格式不同，漂移上限由较粗一侧决定；
    超出即 MISMATCH（如实记录，不调和）。
    """
    if not formats:
        raise ValueError("parse_format_tolerance requires at least one format")
    # 较粗格式 = 半 ulp 较大者 → 容差取 max（较细侧自动被较粗侧覆盖）
    return max(format_half_ulp(f) for f in formats)
