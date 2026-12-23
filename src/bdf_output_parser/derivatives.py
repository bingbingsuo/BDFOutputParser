"""
WP1 解析三件套 — forces (梯度/力) + Hessian + freq/thermo 校准。

覆盖 BDF/BDFOPT/UniMoVib 各产物的原始格式:

forces (a.u.):
  * out.tmp  ``Cartesian Forces:  Max  X  RMS  Y``
  * out.tmp  ``Gradient contribution from Tot-egrad`` 后的编号行 (全精度)
  * out.tmp  ``CHECKDATA:GRAD:GS:`` / ``CHECKDATA:GRAD:TOT_GRAD:`` (6 位小数;
    ``ERI_GRAD`` 是分量贡献，不是总梯度，忽略)
  * drv.log  UniMoVib ``Cartesian gradients (a.u.)`` 表格 (元素行)
  * run.egrad1  ``ENERGY=`` + ``GRADIENT`` 编号行
  * run.pes1    ``Energy=`` + ``Gradient=`` 元素行 (逐优化周期)

Hessian (Hartree/Bohr^2，统一还原为完整对称 3N×3N 矩阵):
  * run.hess   ``HESSIAN`` 头 + 全矩阵行主序、每行 3 个数
  * run.umv    ``FFX`` 段 + 全矩阵行主序 (UniMoVib fchk)
  * out.tmp    ``CHECKDATA:HESS:GS:`` — 下三角原子块、行块主序、块内列主序
  * drv.log    ``CHECKDATA:BDFOPT:HESSIAN:`` — 3 列条带主序 (列块优先，条带内按行)

freq/thermo 校准 (UniMoVib Thermal Contributions):
  * Scaling factor of Freq. / Tolerance of scaling
  * Zero-point Energy / Thermal correction to {Energy,Enthalpy,Gibbs Free Energy}
  * Sum of electronic and {zero-point,thermal,enthalpy,Free} 各行
  * Temperature / Pressure / Molecular mass / Degeneracy / Rotational symmetry number
"""

from __future__ import annotations

import math
import re
from pathlib import Path
from typing import Optional

from . import patterns as P
from .models import ForcesData, GradientRow, HessianData, ThermochemistryData

_FLOAT = r'[-+]?\d+\.?\d*(?:[EeDd][-+]?\d+)?'

# 编号梯度行: "     1        0.0000000000        0.0000000000       -0.0109188963"
_NUM_ROW = re.compile(
    rf'^\s*(\d+)\s+({_FLOAT})\s+({_FLOAT})\s+({_FLOAT})\s*$', re.MULTILINE
)
# 元素梯度行 (pes1): "O             0.00000000      0.00000000     -0.01091890"
_ELEM_ROW = re.compile(
    rf'^\s*([A-Z][a-z]?)\s+({_FLOAT})\s+({_FLOAT})\s+({_FLOAT})\s*$', re.MULTILINE
)
# UniMoVib 表行: "     1    O       8            0.00000000    0.00000000   -0.01091890"
_TABLE_ROW = re.compile(
    rf'^\s*(\d+)\s+([A-Z][a-z]?)\s+([-+]?\d+)\s+({_FLOAT})\s+({_FLOAT})\s+({_FLOAT})\s*$',
    re.MULTILINE,
)

_GRAD_SOURCES_FULL = {"tot_egrad", "unimovib_table", "egrad", "pes"}


def _flat_floats(text: str) -> list[float]:
    """提取全部浮点数 (兼容 Fortran D 指数)。"""
    values: list[float] = []
    for token in re.findall(rf'({_FLOAT})', text):
        try:
            values.append(float(token.replace("D", "E").replace("d", "e")))
        except ValueError:
            continue
    return values


# =============================================================================
# Forces / gradients
# =============================================================================

def extract_gradient_blocks(text: str) -> list[dict]:
    """按出现顺序提取所有梯度块。

    返回元素: ``{"source": str, "energy": float|None, "rows": list[GradientRow]}``。
    source ∈ tot_egrad | unimovib_table | egrad | pes | checkdata。
    """
    lines = text.splitlines()
    blocks: list[dict] = []
    i, n = 0, len(lines)

    def collect_numbered(start: int) -> tuple[list[GradientRow], int]:
        rows: list[GradientRow] = []
        j = start
        while j < n:
            line = lines[j]
            if not line.strip():
                j += 1
                if rows:
                    break
                continue
            m = _NUM_ROW.match(line)
            if not m:
                break
            rows.append(GradientRow(
                index=int(m.group(1)),
                x=float(m.group(2)), y=float(m.group(3)), z=float(m.group(4)),
            ))
            j += 1
        return rows, j

    def collect_element(start: int) -> tuple[list[GradientRow], int]:
        rows: list[GradientRow] = []
        j = start
        while j < n:
            line = lines[j]
            if not line.strip():
                j += 1
                if rows:
                    break
                continue
            m = _ELEM_ROW.match(line)
            if not m:
                break
            rows.append(GradientRow(
                element=m.group(1),
                x=float(m.group(2)), y=float(m.group(3)), z=float(m.group(4)),
            ))
            j += 1
        return rows, j

    def energy_before(pos: int) -> Optional[float]:
        """向上回溯若干行寻找最近的 Energy=/ENERGY= 行。"""
        for k in range(pos - 1, max(-1, pos - 8), -1):
            m = P.EGRAD_ENERGY.match(lines[k]) or P.PES_ENERGY.match(lines[k])
            if m:
                return float(m.group(1))
        return None

    while i < n:
        line = lines[i]
        stripped = line.strip()

        if P.GRAD_CHECKDATA_ROW.search(line):
            rows: list[GradientRow] = []
            while i < n:
                m = P.GRAD_CHECKDATA_ROW.search(lines[i])
                if not m:
                    break
                rows.append(GradientRow(
                    x=float(m.group(1)), y=float(m.group(2)), z=float(m.group(3)),
                ))
                i += 1
            if rows:
                blocks.append({"source": "checkdata", "energy": None, "rows": rows})
            continue

        if P.GRAD_TOT_EGRAD_HEADER.search(line):
            rows, j = collect_numbered(i + 1)
            if rows:
                blocks.append({"source": "tot_egrad", "energy": None, "rows": rows})
            i = max(j, i + 1)
            continue

        if P.GRAD_TABLE_HEADER.search(line):
            rows = []
            j = i + 1
            while j < n:
                m = _TABLE_ROW.match(lines[j])
                if m:
                    rows.append(GradientRow(
                        index=int(m.group(1)), element=m.group(2),
                        x=float(m.group(4)), y=float(m.group(5)), z=float(m.group(6)),
                    ))
                    j += 1
                    continue
                s = lines[j].strip()
                if not rows and (not s or s.startswith("-") or s.startswith("No.")
                                 or s.startswith("Atom")):
                    j += 1
                    continue
                break
            if rows:
                blocks.append({"source": "unimovib_table", "energy": None, "rows": rows})
            i = max(j, i + 1)
            continue

        if stripped == "GRADIENT":
            rows, j = collect_numbered(i + 1)
            if rows:
                blocks.append({
                    "source": "egrad", "energy": energy_before(i), "rows": rows,
                })
            i = max(j, i + 1)
            continue

        if stripped == "Gradient=":
            rows, j = collect_element(i + 1)
            if rows:
                blocks.append({
                    "source": "pes", "energy": energy_before(i), "rows": rows,
                })
            i = max(j, i + 1)
            continue

        i += 1

    return blocks


def parse_forces(text: str) -> ForcesData:
    """解析梯度/力。

    梯度块优先取最后一个全精度来源 (tot_egrad / unimovib_table / egrad / pes)，
    只有 CHECKDATA (6 位小数) 时退而取最后一个 CHECKDATA 块。
    Max/RMS 力取最后一次出现的 ``Cartesian Forces:`` 行。
    """
    blocks = extract_gradient_blocks(text)
    chosen: Optional[dict] = None
    for blk in reversed(blocks):
        if blk["source"] in _GRAD_SOURCES_FULL:
            chosen = blk
            break
    if chosen is None and blocks:
        chosen = blocks[-1]

    max_force = rms_force = None
    for m in P.FORCES_MAX_RMS.finditer(text):
        max_force = float(m.group(1))
        rms_force = float(m.group(2))

    return ForcesData(
        max_force=max_force,
        rms_force=rms_force,
        energy=chosen["energy"] if chosen else None,
        gradients=list(chosen["rows"]) if chosen else [],
        source=chosen["source"] if chosen else None,
    )


# =============================================================================
# Hessian
# =============================================================================

def _atoms_from_block_count(k: int) -> int:
    """k = natoms*(natoms+1)//2 的逆运算；失败返回 0。"""
    disc = 8 * k + 1
    root = math.isqrt(disc)
    if root * root != disc:
        return 0
    natoms = (root - 1) // 2
    return natoms if natoms * (natoms + 1) == 2 * k else 0


def _natoms_from_full_count(m: int) -> int:
    """m == (3*natoms)^2 的逆运算；失败返回 0。"""
    root = math.isqrt(m)
    if root * root != m or root % 3 != 0:
        return 0
    return root // 3


def _expand_checkdata_blocks(
    values: list[float], natoms: int,
) -> list[list[float]]:
    """CHECKDATA:HESS:GS 布局: 下三角原子块、行块主序、块内列主序。

    块 (bi, bj) (bi>=bj) 依 (0,0),(1,0),(1,1),(2,0)... 顺序出现；
    块内第 a 行第 b 列的打印值对应完整矩阵 [3*bj+a][3*bi+b]，对称补全。
    """
    n = 3 * natoms
    mat = [[0.0] * n for _ in range(n)]
    k = 0
    for bi in range(natoms):
        for bj in range(bi + 1):
            blk = values[k:k + 9]
            k += 9
            for a in range(3):
                for b in range(3):
                    v = blk[a * 3 + b]
                    r, c = 3 * bj + a, 3 * bi + b
                    mat[r][c] = v
                    mat[c][r] = v
    return mat


def _expand_bdfopt_strips(
    values: list[float], natoms: int,
) -> list[list[float]]:
    """CHECKDATA:BDFOPT:HESSIAN 布局: 3 列条带主序，条带内按行。

    值依序填充完整矩阵: 条带 cj (列 3cj..3cj+2) 内按行 r=0..3N-1、
    列 c=0..2 展开，即 mat[r][3*cj+c] = values[idx++]。
    """
    n = 3 * natoms
    mat = [[0.0] * n for _ in range(n)]
    idx = 0
    for cj in range(natoms):
        for r in range(n):
            for c in range(3):
                mat[r][3 * cj + c] = values[idx]
                idx += 1
    return mat


def _matrix_from_flat(
    values: list[float], source: str,
) -> Optional[tuple[list[list[float]], int]]:
    """从一维浮点序列还原完整对称 Hessian。

    支持两种存储: 全矩阵行主序 (len == dim^2) 或按行打包的下三角
    (len == dim*dim+1//2)。dim 必须是 3 的倍数。
    """
    for natoms in range(1, 41):
        dim = 3 * natoms
        if len(values) == dim * dim:
            mat = [values[i * dim:(i + 1) * dim] for i in range(dim)]
            return mat, natoms
        if len(values) == dim * (dim + 1) // 2:
            mat = [[0.0] * dim for _ in range(dim)]
            k = 0
            for r in range(dim):
                for c in range(r + 1):
                    mat[r][c] = values[k]
                    mat[c][r] = values[k]
                    k += 1
            return mat, natoms
    return None


def _hessian_from_checkdata(
    rows: list[tuple[float, float, float]], source: str,
) -> HessianData:
    values = [v for tup in rows for v in tup]
    nblocks, rem = divmod(len(values), 9)
    if rem != 0 or nblocks == 0:
        return HessianData()
    natoms = _atoms_from_block_count(nblocks)
    if not natoms:
        return HessianData()
    if source == "checkdata_hess_gs":
        mat = _expand_checkdata_blocks(values, natoms)
    else:
        mat = _expand_bdfopt_strips(values, natoms)
    return HessianData(matrix=mat, n_atoms=natoms, source=source)


def parse_hessian(text: str) -> HessianData:
    """从输出文本解析 Hessian。

    优先 ``CHECKDATA:HESS:GS`` (6 位小数，下三角原子块)，
    其次 ``CHECKDATA:BDFOPT:HESSIAN`` (4 位小数，3 列条带全矩阵)。
    两者都还原为完整对称 3N×3N 矩阵。
    """
    gs_rows = [(float(a), float(b), float(c)) for a, b, c in
               P.HESS_CHECKDATA_ROW.findall(text)]
    if gs_rows:
        result = _hessian_from_checkdata(gs_rows, "checkdata_hess_gs")
        if result.matrix:
            return result
    opt_rows = [(float(a), float(b), float(c)) for a, b, c in
                P.HESS_BDFOPT_ROW.findall(text)]
    if opt_rows:
        values = [v for tup in opt_rows for v in tup]
        natoms = _natoms_from_full_count(len(values))
        if natoms:
            mat = _expand_bdfopt_strips(values, natoms)
            return HessianData(matrix=mat, n_atoms=natoms, source="bdfopt_hessian")
    return HessianData()


def parse_hess_text(text: str) -> HessianData:
    """解析 run.hess (``HESSIAN`` 头) 或 run.umv (``FFX`` 段) 的全矩阵文本。"""
    m = P.HESS_FILE_HEADER.search(text)
    if m:
        result = _matrix_from_flat(_flat_floats(text[m.end():]), "hess_file")
        if result:
            mat, natoms = result
            return HessianData(matrix=mat, n_atoms=natoms, source="hess_file")
    ffx = P.UMV_FFX_HEADER.search(text)
    if ffx:
        end_m = P.UMV_SECTION_END.search(text, ffx.end())
        body = text[ffx.end():end_m.start()] if end_m else text[ffx.end():]
        result = _matrix_from_flat(_flat_floats(body), "umv_ffx")
        if result:
            mat, natoms = result
            return HessianData(matrix=mat, n_atoms=natoms, source="umv_ffx")
    return HessianData()


def parse_hess_file(path: str | Path) -> HessianData:
    """从 run.hess / run.umv 文件解析 Hessian；文件缺失返回空。"""
    p = Path(path)
    if not p.exists():
        return HessianData()
    return parse_hess_text(p.read_text(encoding="utf-8", errors="ignore"))


# =============================================================================
# freq/thermo 校准 (UniMoVib)
# =============================================================================

def _match_float(section: str, pattern: re.Pattern) -> Optional[float]:
    m = pattern.search(section)
    return float(m.group(1)) if m else None


def has_calibration(thermo: ThermochemistryData) -> bool:
    """判断 ThermochemistryData 是否带有 UniMoVib 校准上下文字段。"""
    return any(
        v is not None
        for v in (
            thermo.temperature,
            thermo.pressure,
            thermo.zero_point_energy,
            thermo.thermal_correction_energy,
            thermo.thermal_correction_enthalpy,
            thermo.thermal_correction_gibbs,
            thermo.molecular_mass_amu,
            thermo.degeneracy,
            thermo.rotational_symmetry_number,
        )
    )


def parse_thermo_calibration(text: str) -> ThermochemistryData:
    """解析 UniMoVib ``Thermal Contributions to Energies`` 区段。

    无该区段时返回空模型；既有 ``Electronic + ZPE =`` 风格的解析不受影响
    (由 parser 先行尝试并以本函数结果补缺)。
    """
    section_m = P.UNIMOVIB_THERMO_SECTION.search(text)
    if not section_m:
        return ThermochemistryData()
    section = section_m.group(0)

    thermo = ThermochemistryData(
        temperature=_match_float(section, P.THERMO_TEMPERATURE),
        pressure=_match_float(section, P.THERMO_PRESSURE),
        molecular_mass_amu=_match_float(section, P.THERMO_MOLAR_MASS),
        zero_point_energy=_match_float(section, P.UNIMOVIB_ZPE),
        thermal_correction_energy=_match_float(section, P.UNIMOVIB_THERMAL_ENERGY),
        thermal_correction_enthalpy=_match_float(section, P.UNIMOVIB_THERMAL_ENTHALPY),
        thermal_correction_gibbs=_match_float(section, P.UNIMOVIB_THERMAL_GIBBS),
        electronic_plus_zpe=_match_float(section, P.SUM_ELECTRONIC_ZPE),
        electronic_plus_thermal=_match_float(section, P.SUM_ELECTRONIC_THERMAL),
        electronic_plus_enthalpy=_match_float(section, P.SUM_ELECTRONIC_ENTHALPY),
        electronic_plus_gibbs=_match_float(section, P.SUM_ELECTRONIC_GIBBS),
    )
    deg_m = P.THERMO_DEGENERACY.search(section)
    if deg_m:
        thermo.degeneracy = int(deg_m.group(1))
    sym_m = P.THERMO_SYMMETRY_NUMBER.search(section)
    if sym_m:
        thermo.rotational_symmetry_number = int(sym_m.group(1))
    return thermo
