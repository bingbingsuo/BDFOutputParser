"""
BDFOutputParser — 统一 BDF 量子化学输出解析库

两种输出:
  - Schema JSON: result.model_dump_json() — 标准化结构化数据
  - Markdown:    MarkdownReporter().render(result) — 人类可读报告
"""

from .parser import BDFOutputParser
from .reporters.markdown import MarkdownReporter
from .classifier import OrbitalClassifier, classify_with_symmetry
from .symmetry import is_abelian, recommend_subgroup
from .core_state import BDFCoreStateInspector
from .derivatives import (
    extract_gradient_blocks,
    parse_forces,
    parse_hess_file,
    parse_hess_text,
    parse_hessian,
    parse_thermo_calibration,
)
from .models import (
    AOLabel,
    BDFParseResult,
    BDFUnifiedResult,
    ConsistencyWarning,
    ForcesData,
    GradientRow,
    HessianData,
    IrrepClassification,
    IrrepSAO,
    MirrorWriteEvent,
    OrbitalClassification,
    ParseStatus,
    SAOLine,
    SAOParseResult,
    TaskType,
    Atom,
    EnergyData,
    GeometryData,
    FrequencyData,
    UnifiedParseStatus,
    UnifiedResultStatus,
    UnifiedRunStatus,
    ExcitedState,
    ExcitedStateFieldSource,
    CVTransition,
    SOCMEElement,
    SOCMEPair,
    TDDFTBlock,
    OptimizationData,
    SCFData,
    CoreStateSummary,
)
from .tolerance import format_decimals, format_half_ulp, parse_format_tolerance
from .parser import AUTHORITY_POLICY

__all__ = [
    "BDFOutputParser",
    "MarkdownReporter",
    "OrbitalClassifier",
    "classify_with_symmetry",
    "is_abelian",
    "recommend_subgroup",
    "extract_gradient_blocks",
    "parse_forces",
    "parse_hess_file",
    "parse_hess_text",
    "parse_hessian",
    "parse_thermo_calibration",
    "format_decimals",
    "format_half_ulp",
    "parse_format_tolerance",
    "AUTHORITY_POLICY",
    "AOLabel",
    "BDFParseResult",
    "BDFUnifiedResult",
    "ConsistencyWarning",
    "MirrorWriteEvent",
    "ForcesData",
    "GradientRow",
    "HessianData",
    "IrrepClassification",
    "IrrepSAO",
    "OrbitalClassification",
    "SAOLine",
    "SAOParseResult",
    "ParseStatus",
    "TaskType",
    "Atom",
    "EnergyData",
    "GeometryData",
    "FrequencyData",
    "UnifiedParseStatus",
    "UnifiedResultStatus",
    "UnifiedRunStatus",
    "ExcitedState",
    "ExcitedStateFieldSource",
    "CVTransition",
    "SOCMEElement",
    "SOCMEPair",
    "TDDFTBlock",
    "OptimizationData",
    "SCFData",
    "CoreStateSummary",
    "BDFCoreStateInspector",
]
