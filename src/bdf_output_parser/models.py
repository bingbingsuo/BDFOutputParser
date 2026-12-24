"""
BDF Output Parser — Pydantic v2 数据模型

所有字段 Optional + None 默认，因为不同计算类型只产出部分字段。
原子字段名统一为 "element"。
总能量单位 Hartree；激发能等光谱量按字段注明单位。
"""

from __future__ import annotations

from enum import Enum
from typing import Any, Literal, Optional

from pydantic import BaseModel, Field, computed_field


# =============================================================================
# Enums
# =============================================================================

class ParseStatus(str, Enum):
    SUCCESS = "success"
    PARTIAL = "partial"
    PARSE_ERROR = "parse_error"
    EMPTY = "empty"


class TaskType(str, Enum):
    SINGLE_POINT = "single_point"
    GEOMETRY_OPT = "geometry_optimization"
    FREQUENCY = "frequency"
    OPT_FREQ = "opt_freq"
    TDDFT = "tddft"
    UNKNOWN = "unknown"


# =============================================================================
# Sub-models
# =============================================================================

class Atom(BaseModel):
    """单个原子坐标"""
    element: str
    x: float
    y: float
    z: float
    units: Literal["bohr", "angstrom"] = "bohr"


class EnergyData(BaseModel):
    """BDF 输出中所有能量相关字段"""
    total_energy: Optional[float] = None
    scf_energy: Optional[float] = None
    electronic_energy: Optional[float] = None
    nuclear_repulsion: Optional[float] = None
    exchange: Optional[float] = None
    correlation: Optional[float] = None
    mp2_energy: Optional[float] = None
    kinetic_energy: Optional[float] = None
    potential_energy: Optional[float] = None


class GeometryData(BaseModel):
    """分子几何结构"""
    atoms: list[Atom] = []
    charge: Optional[float] = None
    multiplicity: Optional[int] = None
    point_group: Optional[str] = None

    @computed_field
    @property
    def natoms(self) -> int:
        return len(self.atoms)

    @computed_field
    @property
    def formula(self) -> str:
        counts: dict[str, int] = {}
        for a in self.atoms:
            counts[a.element] = counts.get(a.element, 0) + 1
        parts = []
        for elem in sorted(counts):
            n = counts[elem]
            parts.append(elem if n == 1 else f"{elem}{n}")
        return "".join(parts)


class FrequencyData(BaseModel):
    """频率计算结果"""
    frequencies: list[float] = []
    ir_intensities: list[float] = []
    reduced_masses: list[float] = []
    force_constants: list[float] = []
    irreps: list[str] = []
    translations_rotations: list[float] = []
    zero_point_energy: Optional[float] = None
    thermal_correction: Optional[float] = None
    entropy: Optional[float] = None
    enthalpy: Optional[float] = None
    gibbs_free_energy: Optional[float] = None
    frequency_scale_factor: Optional[float] = None   # UniMoVib 频率校准因子 (无因次)
    scaling_tolerance_cm1: Optional[float] = None    # 校准容差 (cm^-1)

    @computed_field
    @property
    def imaginary_frequencies(self) -> list[float]:
        return [f for f in self.frequencies if f < 0]

    @computed_field
    @property
    def n_imaginary(self) -> int:
        return sum(1 for f in self.frequencies if f < 0)

    @computed_field
    @property
    def is_stable(self) -> bool:
        return self.n_imaginary == 0


class ThermochemistryData(BaseModel):
    """完整热化学数据"""
    temperature: Optional[float] = None
    pressure: Optional[float] = None
    electronic_plus_zpe: Optional[float] = None
    electronic_plus_thermal: Optional[float] = None
    electronic_plus_enthalpy: Optional[float] = None
    electronic_plus_gibbs: Optional[float] = None
    # UniMoVib 热校正分量 (Hartree)
    zero_point_energy: Optional[float] = None
    thermal_correction_energy: Optional[float] = None
    thermal_correction_enthalpy: Optional[float] = None
    thermal_correction_gibbs: Optional[float] = None
    # 校准上下文
    molecular_mass_amu: Optional[float] = None
    degeneracy: Optional[int] = None
    rotational_symmetry_number: Optional[int] = None


class GradientRow(BaseModel):
    """单个原子的笛卡尔梯度分量 (a.u.)"""
    index: int = 0                    # 1-based 原子序号 (无编号时为 0)
    element: Optional[str] = None
    x: float
    y: float
    z: float


class ForcesData(BaseModel):
    """梯度 / Cartesian Forces 结果 (a.u.)"""
    max_force: Optional[float] = None
    rms_force: Optional[float] = None
    energy: Optional[float] = None    # egrad/pes 等来源附带的电子能量 (Hartree)
    gradients: list[GradientRow] = []
    source: Optional[str] = None      # tot_egrad | unimovib_table | egrad | pes | checkdata

    @computed_field
    @property
    def n_atoms(self) -> int:
        return len(self.gradients)

    @computed_field
    @property
    def max_gradient_component(self) -> Optional[float]:
        if not self.gradients:
            return None
        return max(max(abs(g.x), abs(g.y), abs(g.z)) for g in self.gradients)


class HessianData(BaseModel):
    """笛卡尔 Hessian (Hartree/Bohr^2)，完整对称 3N×3N 矩阵"""
    matrix: list[list[float]] = []
    n_atoms: int = 0
    source: Optional[str] = None      # hess_file | umv_ffx | checkdata_hess_gs | bdfopt_hessian

    @computed_field
    @property
    def n_dof(self) -> int:
        return len(self.matrix)


class CVTransition(BaseModel):
    """TDDFT 激发态的单个组态矢量 (configuration vector) 跃迁"""
    from_orbital: str = ""          # e.g. "A1(   3 )"
    to_orbital: str = ""            # e.g. "A1(   4 )"
    coefficient: float = 0.0        # CI 系数
    percentage: float = 0.0         # 贡献百分比 (%)
    ipa_ev: float = 0.0             # 独立粒子近似能量 (eV)
    oai: Optional[float] = None     # 轨道对重叠积分


class ExcitedStateFieldSource(BaseModel):
    """激发态字段的原文来源及适用范围。"""
    unit: str
    section: str
    line_number: int
    pattern: str
    raw_line: str
    task_types: list[Literal["absorption", "fluorescence", "ecd"]] = [
        "absorption", "fluorescence", "ecd",
    ]
    source_file: Optional[str] = None
    note: Optional[str] = None


class SOCMEElement(BaseModel):
    """[tddft_soc_matsoc] 显式 SOC 矩阵元表中单个 (mi, mj) 分量。

    数值来自 tddft_soc_subs.F90 tddft_soc_matsoc_single 的
    ``(x,2f5.1,4F18.10)`` 行：Re[Hso](au)、Re[Hso](cm^-1)、
    Im[Hso](au)、Im[Hso](cm^-1)。
    """
    mi: float                      # bra 磁量子数（mi - s1，f5.1）
    mj: float                      # ket 磁量子数（mj - s2，f5.1）
    re_au: float                   # Re<Hso> (a.u.)
    re_cm1: float                  # Re<Hso> (cm^-1)
    im_au: Optional[float] = None  # Im<Hso> (a.u.)
    im_cm1: Optional[float] = None # Im<Hso> (cm^-1)


class SOCMEPair(BaseModel):
    """[tddft_soc_matsoc] 一个 spin-free 态对 <bra|Hso|ket> 的显式矩阵元表。

    bra/ket 索引来自 ``SocPairNo. = N   SOCmat = < f i s |Hso| f' i' s' >  Dim = d d'``
    （tddft_soc_subs.F90 tddft_soc_matsoc_single）；bra 文件号为 0 表示
    基态（ifgs=1 时的 <s0|Hso|s*> 对）。
    """
    pair_index: int                    # SocPairNo.（从 1 起）
    bra_file: Optional[int] = None     # bra 所在 TDDFT 文件号（0=基态）
    bra_irrep: Optional[int] = None    # bra 不可约表示序号
    bra_state: Optional[int] = None    # bra 态序号
    ket_file: Optional[int] = None     # ket 所在 TDDFT 文件号（0=基态）
    ket_irrep: Optional[int] = None    # ket 不可约表示序号
    ket_state: Optional[int] = None    # ket 态序号
    dim_bra: Optional[int] = None      # bra 自旋维度（props_ndeg）
    dim_ket: Optional[int] = None      # ket 自旋维度（props_ndeg）
    elements: list[SOCMEElement] = []  # (mi, mj) 分量列表


class ExcitedState(BaseModel):
    """单个 TDDFT 激发态"""
    index: int
    symmetry: Optional[str] = None
    energy_ev: float
    wavelength_nm: float
    oscillator_strength: Optional[float] = None
    Te: Optional[float] = Field(default=None, description="垂直跃迁能，eV；不是绝热能隙")
    omega: Optional[float] = Field(default=None, description="原文 w= 跃迁量；单位见 field_sources")
    soc_splitting: Optional[float] = Field(default=None, description="SOC-SI 相对最低 SOC 根的分裂，cm^-1")
    field_sources: dict[str, ExcitedStateFieldSource] = Field(default_factory=dict)
    delta_s2: Optional[float] = None
    dominant_transition: Optional[str] = None
    total_energy_au: Optional[float] = None   # 激发态总能量 (a.u.)
    ova: Optional[float] = None               # 绝对重叠积分 (0=CT, 1=local)
    cv_transitions: list[CVTransition] = []    # 组态矢量跃迁列表
    label: str = ""                            # 全局排序标签: S1/S2/T1/T2
    # --- SOC-SI 表 (*** List of SOC-SI results ***) 专有列 ---
    soc_spin_character: Optional[str] = None   # 自旋特征标签: Gs/So/S+/S-（闭壳层格式为 |Gs> 等）
    soc_spin_component: Optional[int] = None   # |X,n> 中的 n（磁分量序号；闭壳层格式无此列）
    soc_contribution_percent: Optional[float] = None  # 主成分贡献百分比 (%)
    soc_sf_pair_index: Optional[int] = None    # 主导 spin-free 态对序号（"N-th" 列）
    soc_esf_ev: Optional[float] = None         # Esf 列：主导 spin-free 母体能量 (eV)
    soc_de_ev: Optional[float] = None          # dE 列：E_SOC - Esf (eV)


class TDDFTBlock(BaseModel):
    """一个 TDDFT 计算块（支持多 isf/ialda）"""
    isf: Optional[int] = None
    ialda: Optional[int] = None
    itda: Optional[int] = None
    tda: bool = False
    method: Optional[str] = None
    spectrum_type: Literal["spin_free", "soc_si"] = "spin_free"
    states: list[ExcitedState] = []
    # --- SOC 模块 ($tddft isoc=2/3) 头部与 [tddft_soc_matsoc] 显式矩阵元 ---
    isoc: Optional[int] = None                 # $tddft 模块 isoc 值（2=SOC-SI 对角化, 3=仅矩阵元）
    nfiles: Optional[int] = None               # $tddft 模块 nfiles 值（spin-free 文件数）
    soc_me_pairs: list[SOCMEPair] = []         # [tddft_soc_matsoc] 显式矩阵元表（isoc=3 时是唯一产出）
    soc_me_sf_states: Optional[int] = None     # "No. of spin-free states"
    soc_me_sf_pairs: Optional[int] = None      # "No. of spin-free pairs"


class OptimizationData(BaseModel):
    """几何优化结果"""
    converged: bool = False
    n_steps: int = 0
    final_energy: Optional[float] = None
    energy_change: Optional[float] = None
    max_force: Optional[float] = None
    rms_force: Optional[float] = None
    max_displacement: Optional[float] = None
    rms_displacement: Optional[float] = None


class SCFData(BaseModel):
    """SCF 收敛信息"""
    converged: bool = False
    n_iterations: int = 0
    final_energy: Optional[float] = None
    diis_error: Optional[float] = None
    homo_energy: Optional[float] = None      # HOMO 能量 (eV)
    lumo_energy: Optional[float] = None      # LUMO 能量 (eV)
    homo_lumo_gap: Optional[float] = None    # HOMO-LUMO gap (eV)


# =============================================================================
# Top-level result
# =============================================================================

class BDFParseResult(BaseModel):
    """BDF 输出解析完整结果 — 标准化 JSON schema"""
    status: ParseStatus = ParseStatus.EMPTY
    task_type: TaskType = TaskType.UNKNOWN

    energies: EnergyData = Field(default_factory=EnergyData)
    geometry: GeometryData = Field(default_factory=GeometryData)
    frequencies: FrequencyData = Field(default_factory=FrequencyData)
    thermochemistry: ThermochemistryData = Field(default_factory=ThermochemistryData)
    tddft_blocks: list[TDDFTBlock] = []
    optimization: OptimizationData = Field(default_factory=OptimizationData)
    scf: SCFData = Field(default_factory=SCFData)
    forces: ForcesData = Field(default_factory=ForcesData)
    hessian: HessianData = Field(default_factory=HessianData)

    warnings: list[str] = []
    errors: list[str] = []
    # HDF5 mirror-write 失败事件（治理路径①：纳入提取与告警，见 MirrorWriteEvent）
    mirror_write_events: list[MirrorWriteEvent] = []
    source_file: Optional[str] = None

    @computed_field
    @property
    def is_success(self) -> bool:
        return self.status == ParseStatus.SUCCESS

    @computed_field
    @property
    def excited_states(self) -> list[ExcitedState]:
        """展平所有 TDDFT 块（向后兼容）"""
        return [s for blk in self.tddft_blocks for s in blk.states]


# =============================================================================
# Unified Result — .out + .out.tmp + .bdfh5 normalized interface
# =============================================================================

class UnifiedRunStatus(str, Enum):
    """BDF execution state normalized from HDF5/output/process evidence."""

    COMPLETED = "completed"
    FAILED = "failed"
    INTERRUPTED = "interrupted"
    RUNNING = "running"
    CRASHED = "crashed"
    KILLED = "killed"
    UNKNOWN = "unknown"


class UnifiedParseStatus(str, Enum):
    """Parser coverage state for available BDF artifacts."""

    COMPLETE = "complete"
    PARTIAL = "partial"
    FAILED = "failed"
    EMPTY = "empty"
    UNAVAILABLE = "unavailable"


class UnifiedResultStatus(str, Enum):
    """Whether the result is usable for the requested calculation step."""

    USABLE = "usable"
    USABLE_WITH_WARNINGS = "usable_with_warnings"
    INCOMPLETE_RESTARTABLE = "incomplete_restartable"
    NOT_USABLE = "not_usable"
    UNKNOWN = "unknown"


class ConsistencyWarning(BaseModel):
    """Structured warning for conflicting HDF5/output facts."""

    field: str
    hdf5_value: Any = None
    output_value: Any = None
    tolerance: float | None = None
    severity: str = "warning"
    message: str = ""


class MirrorWriteEvent(BaseModel):
    """文本通道中捕获的 HDF5 mirror-write 失败/跳过事件。

    治理背景（关键数据权威源治理任务书 v1 §二.3）：mirror 写失败
    （如 BDFH5-EGRAD ierr=1001、UniMoVib ierr=1）此前静默跳过——
    若不告警，HDF5-first 会静默退化回 text 通道，权威层名存实亡。
    """

    module: str                        # e.g. "BDFH5-EGRAD" / "UniMoVib"
    ierr: int                          # 非零即失败
    quantity: Optional[str] = None     # 失败的数据量（fail 变体提供，如 "frequency results"）
    line_number: Optional[int] = None  # 1-based 源文本行号
    raw_line: Optional[str] = None     # 原始行（strip 后，审计用）


class BDFUnifiedResult(BaseModel):
    """Versioned result interface consumed by BDFAssistant.

    This model is owned by BDFOutputParser.  It intentionally stores domain
    sections as dictionaries in the first slice so new BDF modules can be added
    without changing the top-level API.
    """

    schema_version: str = "BDFUnifiedResult-v0.1"
    parser_version: str = ""
    # 权威源策略（治理任务书路径①）：已入 HDF5 注册表的量以 HDF5 为唯一权威，
    # 文本为 fallback（优先级而非调和）；output 打印永不作数值权威。
    authority_policy: str = "hdf5-first-text-fallback"
    task_type: str | None = None
    run_status: UnifiedRunStatus = UnifiedRunStatus.UNKNOWN
    parse_status: UnifiedParseStatus = UnifiedParseStatus.UNAVAILABLE
    result_status: UnifiedResultStatus = UnifiedResultStatus.UNKNOWN
    success: bool = False

    execution: dict[str, Any] = Field(default_factory=dict)
    results: dict[str, Any] = Field(default_factory=dict)
    diagnostics: dict[str, Any] = Field(default_factory=dict)
    restart: dict[str, Any] = Field(default_factory=dict)
    artifacts: dict[str, Any] = Field(default_factory=dict)
    quality: dict[str, Any] = Field(default_factory=dict)
    field_sources: dict[str, str] = Field(default_factory=dict)
    consistency_warnings: list[ConsistencyWarning] = Field(default_factory=list)
    raw_refs: dict[str, Any] = Field(default_factory=dict)
    extensions: dict[str, Any] = Field(default_factory=dict)


# =============================================================================
# SAO — Symmetry Adapted Orbital (checksymm COMPASS output)
# =============================================================================

class AOLabel(BaseModel):
    """单个 AO 标签: "1O2P1" → atom=1, element=O, n=2, l=P, m=1"""
    atom_index: int
    element: str
    n: int                          # 主量子数
    l: str                          # 角量子数字母: S/P/D/F
    m: int                          # 磁量子数
    coeff: float                    # 在 SAO 中的系数


class SAOLine(BaseModel):
    """单个 symmetry-adapted orbital 的 AO 组成"""
    label: str                      # "A1|1C1"
    irrep: str                      # "A1"
    irrep_index: int                # 1-based
    component: int                  # 简并分量 (1 or 2 for degenerate irreps)
    aos: list[AOLabel] = []


class IrrepSAO(BaseModel):
    """一个不可约表示中所有 SAO 的信息"""
    irrep: str                      # "A1"
    irrep_index: int                # 1
    norb: int                       # 该 irrep 的轨道数
    saos: list[SAOLine] = []


class SAOParseResult(BaseModel):
    """checksymm COMPASS 输出中 SAO 区块的解析结果"""
    point_group: Optional[str] = None
    n_irreps: int = 0
    n_basis: int = 0
    irreps: list[IrrepSAO] = []


# =============================================================================
# Orbital Classification
# =============================================================================

class IrrepClassification(BaseModel):
    """单个不可约表示中的轨道五层级分类"""
    irrep: str                      # "A1"
    norb: int                       # 总轨道数（基函数数）
    frozen_core_labels: list[str] = []   # frozen core AO 标签
    outer_core_labels: list[str] = []    # outer core AO 标签
    inactive_labels: list[str] = []      # inactive（满占据 valence shell）
    active_labels: list[str] = []        # active（部分占据 valence shell）
    virtual_labels: list[str] = []       # virtual（未占据基函数）
    n_frozen_core_orbitals: int = 0     # SAO 数
    n_outer_core_orbitals: int = 0
    n_inactive_orbitals: int = 0
    n_active_orbitals: int = 0
    n_virtual_orbitals: int = 0
    # 每 tier 的原子壳层组成摘要: {"frozen_core": {"U": "5s,5p,5d", "F": "1s"}, ...}
    summary: dict[str, dict[str, str]] = {}


class OrbitalClassification(BaseModel):
    """分子轨道五层级分类"""
    molecule: str = ""
    point_group: str = ""
    n_electrons: int = 0
    n_frozen_core_electrons: int = 0
    n_outer_core_electrons: int = 0
    n_inactive_electrons: int = 0
    n_active_electrons: int = 0
    total_inactive_orbitals: int = 0
    total_active_orbitals: int = 0
    total_virtual_orbitals: int = 0
    n_basis: int = 0                    # 总基函数数
    per_irrep: list[IrrepClassification] = []
    # 全局 summary: 跨 irrep 合并的原子壳层组成
    summary: dict[str, dict[str, str]] = {}
    # 给用户的提示（如全满价层轨道被纳入活性空间，供用户抉择是否收窄）
    notes: list[str] = []


class CoreStateSummary(BaseModel):
    """BDFCoreState `.bdfh5` 的归一化只读摘要（接口契约 §5）。

    所有字段可空——BDFCoreState 仍在演进，缺失字段容忍。fail-closed：
    h5py 缺 / 文件缺 / schema 不符时 available=False。
    """
    available: bool = False
    reason: str = ""        # ok | h5py_unavailable | file_not_found | unsupported_schema | read_error
    path: str = ""          # .bdfh5 路径（审计）
    core_state_schema: str = ""  # /meta/core_state_schema（避免遮蔽 BaseModel.schema）
    status: str = ""        # /run/status: completed|failed|interrupted|running
    input_mode: str = ""    # /input/input_mode
    current_context_id: Optional[int] = None
    context_count: Optional[int] = None
    current_module: str = ""
    last_successful_module: str = ""
    failed_module: str = ""
    interrupted_module: str = ""
    restartable: Optional[bool] = None
    started_unix: Optional[int] = None
    completed_unix: Optional[int] = None
    elapsed_sec: Optional[float] = None
    workflow: dict = {}     # {workflow_id, status, module_plan:[...], modules:{...}}
    aliases: dict = {}      # {orbitals:{...}, geometries:{...}, chkfil:{...}}
    objects: dict = {}      # {orbitals:[...], geometries:[...], chkfil_snapshots:[...]}
    files: dict = {}        # {by_role:{chkfil:[...], geometry:[...], ...}}
    diagnostics: dict = {}  # {<module>:{last_failure:{...}}} 失败时
    provenance: dict = {}   # {build:{...}, runtime:{...}} 关键字段摘要
    restart: dict = {}      # Phase 6: /restart/{scratch,modules,assets} restart capability
    results: dict = {}      # /results and /contexts/<id>/results first-slice summaries
