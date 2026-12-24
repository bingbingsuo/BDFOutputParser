"""
BDF Output Parser — 编译正则常量

合并 3 套解析器中最优的正则模式。
每个字段可能有多个候选正则（优先级从高到低）。
"""

import re

# 单精度浮点正则片段：匹配整数、小数、科学计数法
_FLOAT = r'[-+]?\d+\.?\d*(?:[Ee][-+]?\d+)?'

# =============================================================================
# Energy — 优先级从 BDF 原生格式到通用格式
# =============================================================================

ENERGY_TOTAL: list[re.Pattern] = [
    re.compile(rf'E_tot\s*=\s*({_FLOAT})'),
    re.compile(rf'Total\s+energy\s*[:=]\s*({_FLOAT})', re.IGNORECASE),
    re.compile(rf'FINAL\s+ENERGY\s*[:=]\s*({_FLOAT})', re.IGNORECASE),
    re.compile(rf'SCF\s+energy\s*[:=]\s*({_FLOAT})', re.IGNORECASE),
    re.compile(rf'E\(SCF\)\s*=\s*({_FLOAT})', re.IGNORECASE),
]

ENERGY_ELECTRONIC = re.compile(rf'E_ele\s*=\s*({_FLOAT})', re.IGNORECASE)
ENERGY_NUCLEAR_REPULSION = re.compile(rf'E_nn\s*=\s*({_FLOAT})', re.IGNORECASE)
ENERGY_EXCHANGE = re.compile(rf'Exchange\s*=\s*({_FLOAT})', re.IGNORECASE)
ENERGY_CORRELATION = re.compile(rf'Correlation\s*=\s*({_FLOAT})', re.IGNORECASE)
ENERGY_MP2 = re.compile(rf'MP2\s+total\s+energy\s*=\s*({_FLOAT})', re.IGNORECASE)
ENERGY_KINETIC = re.compile(rf'Kinetic\s+energy\s*=\s*({_FLOAT})', re.IGNORECASE)
ENERGY_POTENTIAL = re.compile(rf'Potential\s+energy\s*=\s*({_FLOAT})', re.IGNORECASE)
ENERGY_SCF = re.compile(rf'SCF\s+energy\s*[:=]\s*({_FLOAT})', re.IGNORECASE)
ENERGY_SCF_ETOT = re.compile(rf'E_tot\s*=\s*({_FLOAT})')

# =============================================================================
# Convergence — BDF 正常终止 / SCF 收敛
# =============================================================================

CONVERGENCE_NORMAL = re.compile(
    r'Congratulations!\s+BDF\s+normal\s+termination', re.IGNORECASE
)

CONVERGENCE_BDF = re.compile(
    r'BDF\s+normal\s+termination', re.IGNORECASE
)

CONVERGENCE_FINAL_DELTA = re.compile(
    rf'Final\s+DeltaE\s*=\s*({_FLOAT}).*?'
    rf'Final\s+DeltaD\s*=\s*({_FLOAT})',
    re.IGNORECASE | re.DOTALL,
)

# =============================================================================
# Geometry — 4 种策略，按优先级排列
# =============================================================================

# 策略 0: Molecular Cartesian Coordinates (Angstrom) — 优化后的最终结构
# 匹配从标题到下一次 section 标记或文件结尾
GEOMETRY_ANGSTROM = re.compile(
    r'Molecular\s+Cartesian\s+Coordinates\s+\(X,Y,Z\)\s+in\s+Angstrom\s*:.*?(?=\n\n\S|\n\s+Force-RMS|\n\s+Redundant|\Z)',
    re.IGNORECASE | re.DOTALL,
)

GEOMETRY_ANGSTROM_HEADER = re.compile(
    r'Molecular\s+Cartesian\s+Coordinates\s+\(X,Y,Z\)\s+in\s+Angstrom\s*:',
    re.IGNORECASE,
)

# 策略 1: Cartcoord(Bohr) — BDF 标准坐标输出
GEOMETRY_BOHR = re.compile(
    r'Atom\s+Cartcoord\(Bohr\).*?(?=\n\n\S|\n\[|\n\|\||\nAtom\s+Cartcoord|\Z)',
    re.IGNORECASE | re.DOTALL,
)

# Cartcoord(Bohr) 块来源判别锚点（真算例 optgrad/freq 实证，WP2 报告）：
# 1) punch 读回块 — 块头前数行出现 "Read molecular geometry from punch file"，
#    承载 bdfopt/grad 写入 punch 的最新计算几何（与 run.optgeom/HDF5 legacy 同源）；
# 2) 模块输入回显块 — 块头前数行是模块边界横幅 |****…****|，随后跟
#    "[ SCF control ]" 等控制段回显，内容可能是下一步模块的输入快照，
#    不是本步计算输出的几何，选取时排除。
BOHR_PUNCH_MARKER = re.compile(
    r'Read\s+molecular\s+geometry\s+from\s+punch\s+file', re.IGNORECASE
)
BOHR_MODULE_BANNER = re.compile(r'^\|\*+\|\s*$', re.MULTILINE)

# 块头向上回看的上下文行数：覆盖 punch 锚点(≤7 行)与模块横幅(≤4 行)
BOHR_CONTEXT_LINES = 8

# 策略 2: Optimized/Final geometry 关键词
GEOMETRY_FINAL = re.compile(
    r'(?:Optimized|Final|Converged).*?geometry.*?(?=\n\n|\n\[|\n\|\||$)',
    re.IGNORECASE | re.DOTALL,
)

# 策略 3: Geometry ... End geometry 块
GEOMETRY_INPUT_BLOCK = re.compile(
    r'Geometry\s*\n(.*?)End\s+geometry',
    re.IGNORECASE | re.DOTALL,
)

# 单精度浮点正则片段：匹配整数、小数、科学计数法
_FLOAT = r'[-+]?\d+\.?\d*(?:[Ee][-+]?\d+)?'

# 坐标行匹配（元素 + 三个坐标）
COORD_LINE = re.compile(
    rf'^\s*([A-Z][a-z]?)\s+({_FLOAT})\s+({_FLOAT})\s+({_FLOAT})',
    re.MULTILINE,
)

# BDF 编号格式: "    1       O        0.00000000          0.00000000          0.11730000"
COORD_LINE_NUMBERED = re.compile(
    rf'^\s*\d+\s+([A-Z][a-z]?)\s+({_FLOAT})\s+({_FLOAT})\s+({_FLOAT})',
    re.MULTILINE,
)

# 坐标行带电荷列（Bohr 格式）
COORD_LINE_WITH_CHARGE = re.compile(
    rf'^\s*([A-Z][a-z]?)\s+({_FLOAT})\s+({_FLOAT})\s+({_FLOAT})(?:\s+({_FLOAT}))?',
    re.MULTILINE,
)

GEOMETRY_CONVERGED = re.compile(
    r'Good\s+Job,\s+Geometry\s+Optimization\s+converged', re.IGNORECASE
)

GEOMETRY_NOT_CONVERGED = re.compile(
    r'Geometry\s+Optimization\s+not\s+converged', re.IGNORECASE
)

# 分子信息 — charge / multiplicity / point group
CHARGE = re.compile(r'Charge\s*=\s*([-+]?\d+)', re.IGNORECASE)
MULTIPLICITY = re.compile(r'Multiplicity\s*=\s*(\d+)', re.IGNORECASE)
POINT_GROUP = re.compile(r'Point\s+group\s*[:=]\s*(\S+)', re.IGNORECASE)

# =============================================================================
# Frequency — 逐行匹配
# =============================================================================

# 振动频率区段
VIB_SECTION = re.compile(
    r'Results\s+of\s+vibrations:.*?(?=Results\s+of\s+translations|$)',
    re.IGNORECASE | re.DOTALL,
)

# 平动/转动频率区段
TRANS_ROT_SECTION = re.compile(
    r'Results\s+of\s+translations\s+and\s+rotations:.*?(?=\n\s*\*\*\*|Thermal\s+Contributions|\n\s*\[|$)',
    re.IGNORECASE | re.DOTALL,
)

FREQUENCY_LINE = re.compile(
    r'^\s*Frequencies\s+(.*)$', re.MULTILINE
)

IR_INTENSITY_LINE = re.compile(
    r'^\s*IR intensities\s+(.*)$', re.MULTILINE
)

REDUCED_MASS_LINE = re.compile(
    r'^\s*Reduced masses\s+(.*)$', re.MULTILINE
)

FORCE_CONSTANT_LINE = re.compile(
    r'^\s*Force constants\s+(.*)$', re.MULTILINE
)

IRREP_LINE = re.compile(
    r'^\s*Irreps\s+(.*)$', re.MULTILINE
)

# 零点能 / 热力学
ZERO_POINT_ENERGY = re.compile(
    rf'Zero-point\s+Energy\s*=\s*({_FLOAT})', re.IGNORECASE
)
THERMAL_CORRECTION = re.compile(
    rf'Thermal\s+Correction\s*=\s*({_FLOAT})', re.IGNORECASE
)
ENTROPY = re.compile(
    rf'Entropy\s*=\s*({_FLOAT})', re.IGNORECASE
)
ENTHALPY = re.compile(
    rf'Enthalpy\s*=\s*({_FLOAT})', re.IGNORECASE
)
GIBBS_FREE_ENERGY = re.compile(
    rf'Gibbs\s+free\s+energy\s*=\s*({_FLOAT})', re.IGNORECASE
)

# =============================================================================
# TDDFT — 多 block 支持（按 Spin change 分割）
# =============================================================================

TDDFT_SPIN_CHANGE = re.compile(
    r'Spin change\s*:', re.IGNORECASE
)

TDDFT_HEADER = re.compile(
    r'No\.\s+Pair\s+ExSym', re.IGNORECASE
)

TDDFT_ISF = re.compile(r'isf\s*=?\s*([+-]?\d+)', re.IGNORECASE)
TDDFT_IALDA = re.compile(r'ialda\s*=?\s*([+-]?\d+)', re.IGNORECASE)
TDDFT_ITDA = re.compile(r'itda\s*=?\s*(\d+)', re.IGNORECASE)
TDDFT_MODULE_START = re.compile(r'^.*Start running module\s+tddft\s*$', re.IGNORECASE | re.MULTILINE)
# 模块头部读取专用：必须带 '='，避免命中相邻模块 "$tddft" 输入回显的
# "isf\n1" keyword/value 形态（isf=0 模块被误读成 isf=1 的根因）。
TDDFT_MODULE_ISF = re.compile(r'\bisf\s*=\s*([+-]?\d+)', re.IGNORECASE)
TDDFT_MODULE_NFILES = re.compile(r'\bnfiles\s*=\s*(\d+)', re.IGNORECASE)
TDDFT_MODULE_ISOC = re.compile(r'\bisoc\s*=\s*(\d+)', re.IGNORECASE)
TDDFT_SOC_SECTION = re.compile(r'\*+\s*List of SOC-SI results\s*\*+', re.IGNORECASE)
TDDFT_SOC_HEADER = re.compile(r'^\s*No\.\s+(?:ExSym\s+)?ExEnergies[^\n]*$', re.MULTILINE)
_TDDFT_FLOAT = r'[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][-+]?\d+)?'
TDDFT_OSCILLATOR = re.compile(rf'\bf=\s*({_TDDFT_FLOAT})(?=\s|$)', re.IGNORECASE)
TDDFT_SOC_ROW = re.compile(
    rf'^\s*(?P<index>\d+)\s+(?:\d+\s+(?P<symmetry>\S+)\s+)?'
    rf'(?P<energy>{_TDDFT_FLOAT})\s+eV\s+.+?\s+'
    rf'(?P<esf>{_TDDFT_FLOAT})\s+(?P<de>{_TDDFT_FLOAT})\s+(?P<eex>{_TDDFT_FLOAT})'
    rf'(?:\s+(?P<splitting>{_TDDFT_FLOAT}))?\s*$',
    re.IGNORECASE,
)
# SOC-SI 行的自旋特征标签：spin-flip/nosym 格式 "Spin: |S+,1>"，
# 闭壳层格式 labspin "|Gs>"/"|So>"/"|Tx>" 等（tddft_soc_closed.F90 labspin 定义）。
TDDFT_SOC_SPIN_TAG = re.compile(
    r'\|\s*(?P<label>[A-Za-z][A-Za-z+-])\s*(?:,\s*(?P<component>\d+)\s*)?>'
)
# SOC-SI 行的主导 spin-free 态对序号与空间对称性（nosym 格式 "1-th   A2"）
TDDFT_SOC_PAIR_TAG = re.compile(r'(?P<pair>\d+)\s*-th\s+(?P<symmetry>[A-Za-z]\S*)')
# SOC-SI 行的主成分贡献百分比（行内第一个 "N.N%"）
TDDFT_SOC_PERCENT_TAG = re.compile(r'(?P<percent>\d+(?:\.\d+)?)\s*%')

# --- [tddft_soc_matsoc] 显式 SOC 矩阵元表（tddft_soc_subs.F90 tddft_soc_matsoc）---
TDDFT_SOCME_SECTION = re.compile(r'\[\s*tddft_soc_matsoc\s*\]', re.IGNORECASE)
TDDFT_SOCME_SF_STATES = re.compile(
    r'No\.\s*of\s*spin-free\s*states\s*=\s*(\d+)', re.IGNORECASE)
TDDFT_SOCME_SF_PAIRS = re.compile(
    r'No\.\s*of\s*spin-free\s*pairs\s*=\s*(\d+)', re.IGNORECASE)
# "  SocPairNo. =    1   SOCmat = <  0  0  0 |Hso|  1  1  1 >    Dim =    1    1"
TDDFT_SOCME_PAIR = re.compile(
    r'SocPairNo\.\s*=\s*(?P<pair>\d+)\s+SOCmat\s*=\s*<\s*'
    rf'(?P<bra_file>-?\d+)\s+(?P<bra_irrep>-?\d+)\s+(?P<bra_state>-?\d+)'
    r'\s*\|Hso\|\s*'
    rf'(?P<ket_file>-?\d+)\s+(?P<ket_irrep>-?\d+)\s+(?P<ket_state>-?\d+)'
    r'\s*>\s*Dim\s*=\s*(?P<dim_bra>\d+)\s+(?P<dim_ket>\d+)'
)
# "   0.0  0.0            0.0000000000          0.0000000000          0.0000000000          0.0000000000"
# (x,2f5.1,4F18.10): mi, mj, Re(au), Re(cm^-1), Im(au), Im(cm^-1)
TDDFT_SOCME_ROW = re.compile(
    rf'^\s*(?P<mi>[-+]?\d+\.\d)\s+(?P<mj>[-+]?\d+\.\d)\s+'
    rf'(?P<re_au>{_TDDFT_FLOAT})\s+(?P<re_cm1>{_TDDFT_FLOAT})\s+'
    rf'(?P<im_au>{_TDDFT_FLOAT})\s+(?P<im_cm1>{_TDDFT_FLOAT})\s*$'
)

# =============================================================================
# Optimization
# =============================================================================

OPT_KEYWORD = re.compile(
    r'Geometry\s+Optimization|BDFOPT', re.IGNORECASE
)

OPT_CONVERGED = re.compile(
    r'Good\s+Job,\s+Geometry\s+Optimization\s+converged', re.IGNORECASE
)

OPT_STEP = re.compile(
    r'Geometry\s+Optimization\s+step\s*:\s*(\d+)', re.IGNORECASE
)

OPT_ENERGY_CHANGE = re.compile(rf'Energy\s+change\s*=\s*({_FLOAT})', re.IGNORECASE)
OPT_MAX_FORCE = re.compile(rf'Max\s+force\s*=\s*({_FLOAT})', re.IGNORECASE)
OPT_RMS_FORCE = re.compile(rf'RMS\s+force\s*=\s*({_FLOAT})', re.IGNORECASE)
OPT_MAX_DISPLACEMENT = re.compile(rf'Max\s+displacement\s*=\s*({_FLOAT})', re.IGNORECASE)
OPT_RMS_DISPLACEMENT = re.compile(rf'RMS\s+displacement\s*=\s*({_FLOAT})', re.IGNORECASE)

# =============================================================================
# SCF
# =============================================================================

SCF_ITERATION = re.compile(
    r'diis/vshift\s+is\s+closed\s+at\s+iter\s*=\s*(\d+)', re.IGNORECASE
)

SCF_FINAL_RESULT = re.compile(
    r'Final\s+scf\s+result', re.IGNORECASE
)

SCF_DIIS_ERROR = re.compile(rf'DIIS\s+error\s*[:=]\s*({_FLOAT})', re.IGNORECASE)

# HOMO/LUMO energies (eV)
HOMO_ENERGY = re.compile(
    r'(?:Alpha\s+)?HOMO\s+energy:\s+[-\d.]+\s+au\s+([-\d.]+)\s+eV', re.IGNORECASE)
LUMO_ENERGY = re.compile(
    r'(?:Alpha\s+)?LUMO\s+energy:\s+[-\d.]+\s+au\s+([-\d.]+)\s+eV', re.IGNORECASE)
HOMO_LUMO_GAP = re.compile(
    r'HOMO-LUMO\s+gap:\s+[-\d.]+\s+au\s+([-\d.]+)\s+eV', re.IGNORECASE)

# =============================================================================
# Thermochemistry
# =============================================================================

THERMO_E_ZPE = re.compile(rf'Electronic\s+\+\s+ZPE\s*=\s*({_FLOAT})', re.IGNORECASE)
THERMO_E_THERMAL = re.compile(rf'Electronic\s+\+\s+Thermal\s*=\s*({_FLOAT})', re.IGNORECASE)
THERMO_E_ENTHALPY = re.compile(rf'Electronic\s+\+\s+Enthalpy\s*=\s*({_FLOAT})', re.IGNORECASE)
THERMO_E_GIBBS = re.compile(rf'Electronic\s+\+\s+Gibbs\s*=\s*({_FLOAT})', re.IGNORECASE)

# Detailed TDDFT format: "No. 1 w= 14.5119 eV -74.741795 a.u. f=0.0638 D<Pab>=0.0000 Ova=0.6733"
TDDFT_DETAIL_LINE = re.compile(
    rf'No\.\s+(\d+)\s+w=\s*({_TDDFT_FLOAT})\s+eV'
    rf'(?:\s+({_TDDFT_FLOAT})\s+a\.u\.)?'
    rf'(?:\s+f=\s*({_TDDFT_FLOAT}))?'
    rf'(?:\s+D<Pab>=\s*({_TDDFT_FLOAT}))?(?:\s+Ova=\s*({_TDDFT_FLOAT}))?',
    re.IGNORECASE,
)

# CV(0): orbital transition line
# "CV(0):   A1(   3 )->  A1(   4 )  c_i: -0.9681  Per: 93.7%  IPA:    15.947 eV  Oai: 0.6589"
TDDFT_CV_LINE = re.compile(
    r'CV\(\d+\):\s+(\S+)\s*\(\s*(\d+)\s*\)\s*->\s*(\S+)\s*\(\s*(\d+)\s*\)'
    r'\s+c_i:\s*([-\d.]+)\s+Per:\s*([-\d.]+)%'
    r'\s+IPA:\s*([-\d.]+)\s+eV'
    r'(?:\s+Oai:\s*([-\d.]+))?',
    re.IGNORECASE,
)

# Legacy: Alternative TDDFT format
TDDFT_ALT_LINE = re.compile(
    r'No\.\s+(\d+)\s+w=\s+([-\d.]+)\s+eV\s+.*?f=\s+([-\d.]+)',
    re.IGNORECASE,
)

# =============================================================================
# HDF5 mirror-write 失败行（治理任务书路径①：mirror ierr 纳入提取与告警）
#
# 样例（optgrad run.out.tmp）:
#   " BDFH5-EGRAD: mirror write skipped, ierr=                  1001"
# 样例（freq drv.log）:
#   " Warning: UniMoVib failed to write BDF HDF5 frequency results, ierr=1"
# =============================================================================

MIRROR_WRITE_SKIP = re.compile(
    r'(?P<module>BDFH5-[A-Za-z0-9_\-]+):\s*'
    r'mirror write skipped,\s*ierr\s*=\s*(?P<ierr>-?\d+)',
    re.IGNORECASE,
)

MIRROR_WRITE_FAIL = re.compile(
    r'(?P<module>[A-Za-z0-9_\-]+)\s+failed to write BDF HDF5\s+'
    r'(?P<quantity>[A-Za-z0-9_\- ]+?),\s*ierr\s*=\s*(?P<ierr>-?\d+)',
    re.IGNORECASE,
)

# =============================================================================
# Warnings / Errors
# =============================================================================

WARNING_PATTERNS: list[re.Pattern] = [
    re.compile(r'WARNING\s*:', re.IGNORECASE),
]

ERROR_PATTERNS: list[re.Pattern] = [
    re.compile(r'ERROR\s*:', re.IGNORECASE),
    re.compile(r'FATAL\s+error', re.IGNORECASE),
    re.compile(r'ABORT', re.IGNORECASE),
]

# =============================================================================
# Task type detection
# =============================================================================

TASK_TYPE_OPT = re.compile(r'Geometry\s+Optimization\s+step|BDFOPT', re.IGNORECASE)
TASK_TYPE_FREQ = re.compile(r'Results\s+of\s+vibrations', re.IGNORECASE)
TASK_TYPE_TDDFT = re.compile(r'TDDFT|TDDFT-SOC|Spin\s+change', re.IGNORECASE)

# =============================================================================
# SAO — Symmetry Adapted Orbital section
# =============================================================================

# Irrep header: "    Irrep A1         1    norb=   4"
SAO_IRREP_HEADER = re.compile(
    r'Irrep\s+(\S+)\s+(\d+)\s+norb\s*=\s*(\d+)'
)

# SAO label line: "  A1|1C1     1O2S0" or "  E1g|1C1     1U3D-1"
SAO_LABEL_LINE = re.compile(
    r'^\s*([A-Z]\w*)\|(\d+)C(\d+)\s+(.+)$'
)

# Individual AO label: "1O2P1" or "1O2S0"
SAO_AO_LABEL = re.compile(
    r'(\d+)([A-Z][a-z]?)(\d+)([SPDFGHI])(-?\d+)'
)

# Coefficient line: "            1.0000" or "            0.7071   0.7071"
SAO_COEFF_LINE = re.compile(
    r'^\s*([-+]?\d+\.\d+(?:\s+[-+]?\d+\.\d+)*)\s*$'
)

# Summary: "  Irrep :   A1        A2        B1        B2"
SAO_IRREP_NAMES = re.compile(
    r'Irrep\s*:\s*(.*)'
)

# Summary: "  Norb  :      4         0         2         1"
SAO_NORB_COUNTS = re.compile(
    r'Norb\s*:\s*(.*)'
)

# Point group: "  Point group name C(2V)"
SAO_POINT_GROUP = re.compile(
    r'Point\s+group\s+name\s+(\S+)', re.IGNORECASE
)

# Total basis: "  Total number of basis functions:       7       7"
SAO_NBASIS = re.compile(
    r'Total\s+number\s+of\s+basis\s+functions:\s+(\d+)', re.IGNORECASE
)

# =============================================================================
# WP1 — Forces (梯度/力) / Hessian / freq-thermo 校准 (UniMoVib + BDFOPT)
# =============================================================================

# 力: " Cartesian Forces:  Max       0.01091890  RMS       0.00306126" (a.u.)
FORCES_MAX_RMS = re.compile(
    rf'Cartesian\s+Forces:\s+Max\s+({_FLOAT})\s+RMS\s+({_FLOAT})',
    re.IGNORECASE,
)

# CHECKDATA 梯度行 (6 位小数):
#   "CHECKDATA:GRAD:GS:  0.000000  0.000000  -0.010919"
#   "CHECKDATA:GRAD:TOT_GRAD:  0.000000  0.000000  -0.010919"
# 注意: ERI_GRAD 是分量贡献而非总梯度，不在此列。
GRAD_CHECKDATA_ROW = re.compile(
    rf'CHECKDATA:GRAD:(?:GS|TOT_GRAD):\s+({_FLOAT})\s+({_FLOAT})\s+({_FLOAT})'
)

# 全精度梯度块标题 (out.tmp): " Gradient contribution from Tot-egrad"
GRAD_TOT_EGRAD_HEADER = re.compile(
    r'Gradient\s+contribution\s+from\s+Tot-egrad', re.IGNORECASE
)

# UniMoVib 梯度表标题 (drv.log): " Cartesian gradients (a.u.)"
GRAD_TABLE_HEADER = re.compile(
    r'Cartesian\s+gradients\s*\(a\.u\.\)', re.IGNORECASE
)

# egrad 文件: "ENERGY=  -75.585809978008" / "GRADIENT"
EGRAD_ENERGY = re.compile(rf'^\s*ENERGY\s*=\s*({_FLOAT})\s*$', re.MULTILINE)

# pes 轨迹文件: " Energy=  -75.58595976"
PES_ENERGY = re.compile(rf'^\s*Energy\s*=\s*({_FLOAT})\s*$', re.MULTILINE)

# CHECKDATA Hessian 行 (块内 3 列):
#   out.tmp: "CHECKDATA:HESS:GS:  0.760960  0.000000  0.000000"
HESS_CHECKDATA_ROW = re.compile(
    rf'CHECKDATA:HESS:GS:\s+({_FLOAT})\s+({_FLOAT})\s+({_FLOAT})'
)

# drv.log: "CHECKDATA:BDFOPT:HESSIAN:  0.7610  0.0000  0.0000"
HESS_BDFOPT_ROW = re.compile(
    rf'CHECKDATA:BDFOPT:HESSIAN:\s+({_FLOAT})\s+({_FLOAT})\s+({_FLOAT})'
)

# run.hess 文件头: 单独一行的 "HESSIAN"
HESS_FILE_HEADER = re.compile(r'^\s*HESSIAN\s*$', re.MULTILINE)

# run.umv (UniMoVib fchk) 段头: 单独一行的 "FFX"
UMV_FFX_HEADER = re.compile(r'^\s*FFX\s*$', re.MULTILINE)

# UniMoVib 数据段边界关键字 (行首单独出现)
UMV_SECTION_END = re.compile(r'^\s*(?:APT|NODPR|GRD|END)\s*$', re.MULTILINE)

# --- freq/thermo 校准 (UniMoVib Thermal Contributions) ---

THERMO_TEMPERATURE = re.compile(
    rf'Temperature\s*=\s*({_FLOAT})\s*Kelvin', re.IGNORECASE
)
THERMO_PRESSURE = re.compile(
    rf'Pressure\s*=\s*({_FLOAT})\s*Atm', re.IGNORECASE
)
THERMO_MOLAR_MASS = re.compile(
    rf'Molecular\s+mass\s*:\s*({_FLOAT})\s+AMU', re.IGNORECASE
)
THERMO_DEGENERACY = re.compile(
    r'Degeneracy\s+of\s+state\s*:\s*(\d+)', re.IGNORECASE
)
THERMO_SYMMETRY_NUMBER = re.compile(
    r'Rotational\s+symmetry\s+number\s*:\s*(\d+)', re.IGNORECASE
)

# 频率校准因子: " Scaling factor of Freq.   :         1.000000"
FREQ_SCALE_FACTOR = re.compile(
    rf'Scaling\s+factor\s+of\s+Freq\.?\s*:\s*({_FLOAT})', re.IGNORECASE
)
FREQ_SCALE_TOLERANCE = re.compile(
    rf'Tolerance\s+of\s+scaling\s*:\s*({_FLOAT})', re.IGNORECASE
)

# 热校正 (":" 格式, Hartree 列在前):
#   "Zero-point Energy                          :            0.022085           13.858284"
UNIMOVIB_ZPE = re.compile(
    rf'Zero-point\s+Energy\s*:\s*({_FLOAT})', re.IGNORECASE
)
UNIMOVIB_THERMAL_ENERGY = re.compile(
    rf'Thermal\s+correction\s+to\s+Energy\s*:\s*({_FLOAT})', re.IGNORECASE
)
UNIMOVIB_THERMAL_ENTHALPY = re.compile(
    rf'Thermal\s+correction\s+to\s+Enthalpy\s*:\s*({_FLOAT})', re.IGNORECASE
)
UNIMOVIB_THERMAL_GIBBS = re.compile(
    rf'Thermal\s+correction\s+to\s+Gibbs\s+Free\s+Energy\s*:\s*({_FLOAT})',
    re.IGNORECASE,
)

# 电子能量 + 热校正之和 (":" 格式):
#   "Sum of electronic and zero-point Energies  :          -75.563725"
SUM_ELECTRONIC_ZPE = re.compile(
    rf'Sum\s+of\s+electronic\s+and\s+zero-point\s+Energies\s*:\s*({_FLOAT})',
    re.IGNORECASE,
)
SUM_ELECTRONIC_THERMAL = re.compile(
    rf'Sum\s+of\s+electronic\s+and\s+thermal\s+Energies\s*:\s*({_FLOAT})',
    re.IGNORECASE,
)
SUM_ELECTRONIC_ENTHALPY = re.compile(
    rf'Sum\s+of\s+electronic\s+and\s+thermal\s+Enthalpies\s*:\s*({_FLOAT})',
    re.IGNORECASE,
)
SUM_ELECTRONIC_GIBBS = re.compile(
    rf'Sum\s+of\s+electronic\s+and\s+thermal\s+Free\s+Energies\s*:\s*({_FLOAT})',
    re.IGNORECASE,
)

# UniMoVib 热化学区段 (从标题横幅到下一个 DATA CHECK / 下一模块为止)
UNIMOVIB_THERMO_SECTION = re.compile(
    r'Thermal\s+Contributions\s+to\s+Energies.*?'
    r'(?=DATA\s+CHECK|Gradient\s+Information|Start\s+running\s+module|\Z)',
    re.IGNORECASE | re.DOTALL,
)
