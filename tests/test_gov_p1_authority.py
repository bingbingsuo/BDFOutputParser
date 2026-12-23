"""治理路径①（关键数据权威源治理任务书 v1）验收测试。

四件交付的机器验收：
1. HDF5-first 策略：authority_policy 显式声明 + field_sources HDF5 优先
2. mirror ierr 告警：BDFH5-EGRAD ierr=1001 / UniMoVib ierr=1 提取与告警
3. parse_format_tolerance：容差从打印格式推导（半 ulp），判据随格式走
4. 覆盖矩阵：文档交付（docs/key-quantity-authority-matrix.md 存在性 +
   A/B/C 三分类结构断言，防"没有注册表，治理没有对象"）
"""

from __future__ import annotations

from pathlib import Path

import pytest

from bdf_output_parser import (
    AUTHORITY_POLICY,
    BDFOutputParser,
    MirrorWriteEvent,
    format_decimals,
    format_half_ulp,
    parse_format_tolerance,
)

from .conftest import WP1_FIXTURES

REPO_ROOT = Path(__file__).parent.parent
OPTGRAD_OUT = WP1_FIXTURES / "optgrad" / "run.out.tmp"
FREQ_DRV_LOG = WP1_FIXTURES / "freq" / "drv.log"


@pytest.fixture(scope="module")
def matrix_text() -> str:
    path = REPO_ROOT / "docs" / "key-quantity-authority-matrix.md"
    assert path.exists(), f"coverage matrix doc missing: {path}"
    return path.read_text(encoding="utf-8")


# ===========================================================================
# 1. HDF5-first 策略（显式声明 + 行为锚点）
# ===========================================================================


class TestHdf5FirstPolicy:
    def test_authority_policy_constant(self):
        assert AUTHORITY_POLICY == "hdf5-first-text-fallback"

    def test_unified_result_declares_authority_policy(self):
        result = BDFOutputParser().read(
            out_path=str(WP1_FIXTURES / "optgrad" / "run.out.tmp"),
            hdf5_path=str(WP1_FIXTURES / "optgrad" / "run.bdfh5"),
        )
        assert result.authority_policy == "hdf5-first-text-fallback"

    def test_hdf5_wins_when_registered(self):
        """已入注册表的量（geometry current）：field_sources 指向 hdf5。"""
        result = BDFOutputParser().read(
            out_path=str(OPTGRAD_OUT),
            hdf5_path=str(WP1_FIXTURES / "optgrad" / "run.bdfh5"),
        )
        assert result.field_sources["results.geometry.current"] == "hdf5_legacy"

    def test_text_fallback_is_priority_not_reconciliation(self):
        """HDF5 缺席（B 类量）：文本值原样保留，无 HDF5 值混入调和。"""
        result = BDFOutputParser().read(
            out_path=str(OPTGRAD_OUT),
            hdf5_path=str(WP1_FIXTURES / "optgrad" / "run.bdfh5"),
        )
        # 文本能量不被 HDF5 缺席覆盖（WP2 既有锚点，此处按权威口径复述）
        assert result.results["energies"]["total_energy"] == pytest.approx(
            -75.58595976, abs=5e-9
        )
        # consistency_warnings 通道只管跨通道失配，fallback 不产生告警
        assert result.consistency_warnings == []


# ===========================================================================
# 2. mirror ierr 告警
# ===========================================================================


class TestMirrorWriteWarnings:
    def test_optgrad_egrad_mirror_skips_extracted(self):
        """optgrad fixture：6 个优化周期各一条 BDFH5-EGRAD ierr=1001。"""
        events = BDFOutputParser._extract_mirror_write_events(
            OPTGRAD_OUT.read_text(encoding="utf-8", errors="ignore")
        )
        assert len(events) == 6
        assert all(isinstance(e, MirrorWriteEvent) for e in events)
        assert {e.module for e in events} == {"BDFH5-EGRAD"}
        assert {e.ierr for e in events} == {1001}
        assert events[0].line_number == 751
        assert "mirror write skipped" in events[0].raw_line

    def test_parse_attaches_events_and_warning(self):
        result = BDFOutputParser().parse(
            OPTGRAD_OUT.read_text(encoding="utf-8", errors="ignore")
        )
        assert len(result.mirror_write_events) == 6
        mirror_warnings = [
            w for w in result.warnings if "mirror write" in w.lower()
        ]
        # 同 (module, ierr) 去重 → 单条用户可读告警
        assert len(mirror_warnings) == 1
        assert "BDFH5-EGRAD" in mirror_warnings[0]
        assert "ierr=1001" in mirror_warnings[0]
        assert "not reconciliation" in mirror_warnings[0]

    def test_freq_drv_log_unimovib_fail_extracted(self):
        """freq drv.log：UniMoVib 写 HDF5 失败 ierr=1（quantity 捕获）。"""
        events = BDFOutputParser._extract_mirror_write_events(
            FREQ_DRV_LOG.read_text(encoding="utf-8", errors="ignore")
        )
        assert len(events) == 1
        assert events[0].module == "UniMoVib"
        assert events[0].ierr == 1
        assert events[0].quantity == "frequency results"

    def test_mirror_ierr_not_misread_as_error(self):
        """mirror ierr 是告警不是解析错误——不得把状态打回 PARSE_ERROR。"""
        result = BDFOutputParser().parse(
            OPTGRAD_OUT.read_text(encoding="utf-8", errors="ignore")
        )
        assert result.status.value != "parse_error"

    def test_unified_diagnostics_and_quality_surface(self):
        result = BDFOutputParser().read(
            out_path=str(OPTGRAD_OUT),
            hdf5_path=str(WP1_FIXTURES / "optgrad" / "run.bdfh5"),
        )
        assert result.quality["mirror_write_failures"] == 6
        mirror = result.diagnostics["mirror_write"]
        assert len(mirror) == 6
        assert mirror[0]["module"] == "BDFH5-EGRAD"
        assert mirror[0]["ierr"] == 1001
        assert mirror[0]["line_number"] == 751

    def test_clean_text_has_no_mirror_events(self):
        result = BDFOutputParser().parse(
            "Total energy = -75.0\nCongratulations! BDF normal termination\n"
        )
        assert result.mirror_write_events == []
        assert not any("mirror" in w.lower() for w in result.warnings)


# ===========================================================================
# 3. parse_format_tolerance（判据随格式走，不手工分级）
# ===========================================================================


class TestParseFormatTolerance:
    def test_single_fortran_format(self):
        assert format_half_ulp("F12.6") == pytest.approx(5e-7)
        assert format_decimals("F12.6") == 6

    def test_c_printf_format(self):
        assert format_half_ulp("%14.8f") == pytest.approx(5e-9)

    def test_fortran_exponent_variants(self):
        assert format_half_ulp("ES14.6E3") == pytest.approx(5e-7)
        assert format_half_ulp("1PE13.6") == pytest.approx(5e-7)
        assert format_half_ulp("D20.12") == pytest.approx(5e-13)

    def test_integer_format_half_ulp_is_half_unit(self):
        assert format_half_ulp("I5") == 0.5

    @pytest.mark.parametrize(
        "formats,expected",
        [
            (("F12.6",), 5e-7),
            (("F20.14", "F12.6"), 5e-7),          # 较粗侧决定
            (("%16.10f", "%12.4f"), 5e-5),        # BDFOPT 4 位实证量级
            (("F14.7", "ES14.7"), 5e-8),
        ],
    )
    def test_pair_takes_coarser_side(self, formats, expected):
        assert parse_format_tolerance(*formats) == pytest.approx(expected)

    def test_wp2_fixture_tolerance_derived_not_hardcoded(self):
        """WP2 xcheck 判据 5e-7 必须可从 6 位打印格式推导得出。"""
        assert parse_format_tolerance("F12.6") == pytest.approx(5e-7)

    def test_empty_format_raises(self):
        with pytest.raises(ValueError):
            format_half_ulp("")
        with pytest.raises(ValueError):
            parse_format_tolerance()


# ===========================================================================
# 4. 覆盖矩阵文档（唯一 home、唯一维护者、A/B/C 三分类）
# ===========================================================================


class TestCoverageMatrixDoc:
    def test_doc_declares_unique_home_and_owner(self, matrix_text):
        assert "唯一 home" in matrix_text
        assert "维护者" in matrix_text

    def test_doc_declares_authority_layering(self, matrix_text):
        assert "HDF5-first" in matrix_text or "HDF5 first" in matrix_text
        assert "text-fallback" in matrix_text
        assert "不许调和" in matrix_text or "不调和" in matrix_text

    def test_doc_contains_abc_categories(self, matrix_text):
        for token in ("A 双覆盖", "B 仅文本待入 H5", "C 仅展示"):
            assert token in matrix_text, token

    def test_doc_records_write_path_vs_trigger_distinction(self, matrix_text):
        """盘点纪律：写路径不存在 ≠ 写路径存在但未触发/失败。"""
        assert "未触发" in matrix_text
        assert "ierr=1001" in matrix_text

    def test_doc_records_fixture_evidence(self, matrix_text):
        """矩阵依据实证（WP2_H5_REPORT / WP1_REPORT / fixture 实测）。"""
        assert "WP2_H5_REPORT" in matrix_text
        assert "WP1_REPORT" in matrix_text

    def test_doc_registers_b_class_priorities(self, matrix_text):
        """B 类按 A 线消费需求（opt/freq/TS/IRC）排序。"""
        for token in ("energy", "gradient", "hessian", "freq", "TDDFT", "IRC"):
            assert token in matrix_text

    def test_doc_covers_tolerance_rule_reference(self, matrix_text):
        assert "parse_format_tolerance" in matrix_text


class TestToleranceStrictValidation:
    """bdfherm 审查补充：非法/残缺格式必须抛 ValueError，不许静默兜底到 d=0（半 ulp=0.5，宽松方向失守）。"""

    def test_garbage_format_raises(self):
        with pytest.raises(ValueError):
            parse_format_tolerance("garbage")

    def test_bare_descriptor_raises(self):
        with pytest.raises(ValueError):
            parse_format_tolerance("XYZ14.6")

    def test_integer_format_still_allowed(self):
        # 整数格式（I5）= d 0 → 半 ulp 0.5，显式合法
        assert parse_format_tolerance("I5") == 0.5

    def test_known_forms_still_derive(self):
        assert parse_format_tolerance("F12.6") == 5e-7
        assert parse_format_tolerance("%20.10F") == 5e-11
        assert parse_format_tolerance("ES14.6E3") == 5e-7
        assert parse_format_tolerance("1PE13.6") == 5e-7
        assert parse_format_tolerance("D20.12") == 5e-13
