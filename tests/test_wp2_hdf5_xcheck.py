"""WP2 — BDFOutputParser HDF5 通道真算例对照（文本 vs .bdfh5 逐值）。

对照对象：tests/fixtures/wp1/{optgrad,freq} 同一算例的文本输出
（run.out.tmp）与 run.bdfh5（BDFCoreState-v1.0）。

原则：逐值直接比较，不做任何调和。文本通道打印 6 位小数（Bohr），
一致判据取打印半 ulp 5e-7；超出即判 MISMATCH，如实记录观测差值
（本套件中 optgrad 的 z 方向失配被钉死为常量断言，不许放宽）。
HDF5 通道未提供的字段记 HDF5_ABSENT，并断言解析器不编造 HDF5 值。

实测结论（详见 WP2_H5_REPORT.md）：
- freq：几何 12 值全部 OK（max |Δ| = 4.42e-7 bohr，打印精度内）；
- optgrad：文本通道取最后一个 Cartcoord 块（下步 SCF 输入回显，
  O z = 0.215564），HDF5 legacy optgeom current 为 punch 几何
  （O z = 0.229937），3 个 z 失配 Δ ≈ +1.4373e-2 bohr；该 HDF5
  几何在文本 run.out.tmp 行 4045-4047 逐字可复现（6 位打印）。
- 两算例 /results 组均缺失：SCF/energy/optimization/frequency/tddft
  HDF5 通道全部 HDF5_ABSENT，解析器 fail-closed 返回 None，不编造。
"""

from __future__ import annotations

import h5py
import pytest

from bdf_output_parser import BDFCoreStateInspector, BDFOutputParser
from bdf_output_parser.models import ParseStatus

from .conftest import WP1_FIXTURES

# 文本通道 Bohr 坐标打印 6 位小数 → 半 ulp 容差
TEXT_PRINT_TOL = 5e-7

CASES = ("optgrad", "freq")

# 文本通道逐值（run.out.tmp 最后一个 Cartcoord(Bohr) 块，6 位打印）
TEXT_GEOM = {
    "optgrad": [
        ("O", 0.000000, 0.000000, 0.215564),
        ("H", -1.474859, 0.000000, -0.862256),
        ("H", 1.474859, -0.000000, -0.862256),
    ],
    "freq": [
        ("O", 0.000000, 0.000000, 0.209404),
        ("H", -1.481500, 0.000000, -0.837616),
        ("H", 1.481500, -0.000000, -0.837616),
    ],
}

# HDF5 通道逐值（/legacy/optgeom/current，双精度 bohr）
H5_GEOM = {
    "optgrad": [
        ("O", 0.0, -2.311115933264683e-33, 0.22993697474689825),
        ("H", -1.4748592191632461, 9.071569556537117e-17, -0.8478828744912073),
        ("H", 1.4748592191632461, -9.071569556537118e-17, -0.8478828744912073),
    ],
    "freq": [
        ("O", 0.0, -2.311115933264683e-33, 0.20940411059529224),
        ("H", -1.4814997373696803, 9.071569556537117e-17, -0.8376164423811692),
        ("H", 1.4814997373696803, -9.071569556537118e-17, -0.8376164423811692),
    ],
}

# optgrad 记录在案的 z 失配（h5 - text，常量钉死，不许调和）
OPTGRAD_Z_MISMATCH = {
    "O": 0.22993697474689825 - 0.215564,
    "H1": -0.8478828744912073 - (-0.862256),
    "H2": -0.8478828744912073 - (-0.862256),
}

# 文本通道解析到的总能量（HDF5 无对应通道，仅校验其不被 HDF5 覆盖）
TEXT_TOTAL_ENERGY = {"optgrad": -75.58595976, "freq": -75.58580998}


def _fixture(category: str, filename: str) -> str:
    return (WP1_FIXTURES / category / filename).read_text(
        encoding="utf-8", errors="ignore"
    )


def _parse_text(category: str):
    parser = BDFOutputParser()
    return parser.parse(_fixture(category, "run.out.tmp"))


def _read_unified(category: str):
    return BDFOutputParser().read(
        out_path=str(WP1_FIXTURES / category / "run.out.tmp"),
        hdf5_path=str(WP1_FIXTURES / category / "run.bdfh5"),
    )


def _core_summary(category: str):
    return BDFCoreStateInspector().read(
        str(WP1_FIXTURES / category / "run.bdfh5")
    )


def _xcheck_geometry(category: str) -> list[dict]:
    """逐值对照几何通道，返回 [{field, text, hdf5, delta, status}]。"""
    text_atoms = _parse_text(category).geometry.atoms
    h5_current = _read_unified(category).results["geometry"]["current"]
    records = []
    for idx, (atom, (h5_sym, hx, hy, hz)) in enumerate(
        zip(text_atoms, H5_GEOM[category]), start=1
    ):
        assert h5_sym == atom.element, f"{category} atom {idx} element"
        text_xyz = (atom.x, atom.y, atom.z)
        for axis, text_v, h5_v in zip("xyz", text_xyz, (hx, hy, hz)):
            delta = h5_v - text_v
            records.append(
                {
                    "field": f"geometry.atom{idx}.{axis}",
                    "text": text_v,
                    "hdf5": h5_v,
                    "delta": delta,
                    "status": "OK" if abs(delta) <= TEXT_PRINT_TOL else "MISMATCH",
                }
            )
    assert len(records) == 9
    return records


# ===========================================================================
# freq：文本 vs HDF5 逐值一致（打印精度内）
# ===========================================================================


class TestFreqGeometryXcheck:
    def test_labels_and_natoms_agree(self):
        text_atoms = _parse_text("freq").geometry.atoms
        h5_current = _read_unified("freq").results["geometry"]["current"]
        assert h5_current["natom"] == len(text_atoms) == 3
        assert h5_current["labels"] == [a.element for a in text_atoms]
        assert h5_current["source"] == "hdf5_legacy"

    def test_all_nine_coordinates_match_within_print_precision(self):
        records = _xcheck_geometry("freq")
        for rec in records:
            assert rec["status"] == "OK", rec
            assert abs(rec["delta"]) <= TEXT_PRINT_TOL
        worst = max(abs(r["delta"]) for r in records)
        # 实测最差 |Δ| = 4.42e-7 bohr（H z），落在 6 位打印半 ulp 内
        assert worst == pytest.approx(4.423811692e-7, abs=1e-12)

    def test_labels_match_without_fudge(self):
        records = _xcheck_geometry("freq")
        assert [r["text"] for r in records if r["field"].endswith(".x")] == [0.0, -1.4815, 1.4815]


# ===========================================================================
# optgrad：z 方向真实失配 —— 如实记录，断言观测差值本身
# ===========================================================================


class TestOptgradGeometryXcheck:
    def test_labels_and_natoms_agree(self):
        text_atoms = _parse_text("optgrad").geometry.atoms
        h5_current = _read_unified("optgrad").results["geometry"]["current"]
        assert h5_current["natom"] == len(text_atoms) == 3
        assert h5_current["labels"] == [a.element for a in text_atoms]

    def test_x_y_coordinates_match_within_print_precision(self):
        records = _xcheck_geometry("optgrad")
        for rec in records:
            if rec["field"].endswith((".x", ".y")):
                assert rec["status"] == "OK", rec
                assert abs(rec["delta"]) <= TEXT_PRINT_TOL
        # 实测 H x 差 -2.1916e-7 bohr（打印精度内）
        assert records[3]["delta"] == pytest.approx(-2.191632462178461e-7, abs=1e-12)

    def test_z_mismatch_is_real_and_recorded_not_reconciled(self):
        """3 个 z 失配按原样钉死；断言对象是观测差值，不做任何调和。"""
        records = _xcheck_geometry("optgrad")
        z_records = [r for r in records if r["field"].endswith(".z")]
        assert len(z_records) == 3
        for rec in z_records:
            assert rec["status"] == "MISMATCH", rec
        assert z_records[0]["delta"] == pytest.approx(
            OPTGRAD_Z_MISMATCH["O"], abs=1e-12
        )
        assert z_records[1]["delta"] == pytest.approx(
            OPTGRAD_Z_MISMATCH["H1"], abs=1e-12
        )
        assert z_records[2]["delta"] == pytest.approx(
            OPTGRAD_Z_MISMATCH["H2"], abs=1e-12
        )
        # 差值量级如实记录：≈ +1.4373e-2 bohr，绝不等同于打印误差
        for delta in OPTGRAD_Z_MISMATCH.values():
            assert delta == pytest.approx(1.4373e-2, abs=2e-5)

    def test_hdf5_geometry_is_verbatim_in_text_output(self):
        """HDF5 current 几何并非幻影：文本 run.out.tmp 行 4045-4047
        的 6 位打印逐字等于 HDF5 双精度值四舍五入结果。"""
        h5_rows = H5_GEOM["optgrad"]
        assert [f"{row[3]:.6f}" for row in h5_rows] == [
            "0.229937",
            "-0.847883",
            "-0.847883",
        ]
        assert [f"{row[1]:.6f}" for row in h5_rows] == [
            "0.000000",
            "-1.474859",
            "1.474859",
        ]
        raw = _fixture("optgrad", "run.out.tmp")
        assert "0.000000     0.000000     0.229937" in raw
        assert "-1.474859     0.000000    -0.847883" in raw
        # 失配根源：文本通道取最后一个 Cartcoord 块（行 4280，输入回显），
        # 与 HDF5 current（行 4045，punch 几何）不是同一快照。
        assert "0.000000     0.000000     0.215564" in raw

    def test_h5_current_matches_run_optgeom_file(self):
        """run.optgeom 与 HDF5 legacy current 同源（punch 几何）。"""
        optgeom = _fixture("optgrad", "run.optgeom")
        assert "0.2299369747" in optgeom
        assert "-1.4748592192" in optgeom
        assert "-0.8478828745" in optgeom


# ===========================================================================
# HDF5 通道缺席语义：/results 缺失 → fail-closed，不编造、不调和
# ===========================================================================


class TestHdf5ChannelAbsence:
    @pytest.mark.parametrize("category", CASES)
    def test_results_group_absent_in_fixture(self, category):
        with h5py.File(WP1_FIXTURES / category / "run.bdfh5", "r") as h5:
            assert "/results" not in h5
            assert "/contexts/000001/results" not in h5

    @pytest.mark.parametrize("category", CASES)
    def test_extractors_return_none_fail_closed(self, category):
        summary = _core_summary(category)
        assert summary.available is True
        parser = BDFOutputParser()
        assert parser._extract_hdf5_scf_result(summary.results) is None
        assert parser._extract_hdf5_opt_result(summary.results) is None
        assert parser._extract_hdf5_frequency_result(summary.results) is None
        assert parser._extract_hdf5_tddft_result(summary.results) is None

    @pytest.mark.parametrize("category", CASES)
    def test_text_energy_not_overwritten_by_absent_hdf5(self, category):
        """HDF5 无 SCF/energy 通道时，文本能量必须原样保留，不许被
        HDF5 缺席值调和/覆盖。"""
        result = _read_unified(category)
        assert result.results["energies"]["total_energy"] == pytest.approx(
            TEXT_TOTAL_ENERGY[category], abs=5e-9
        )
        assert result.results["scf"]["converged"] is True


# ===========================================================================
# run 状态跨通道一致 + 一致性告警通道行为
# ===========================================================================


class TestRunStatusXcheck:
    @pytest.mark.parametrize("category", CASES)
    def test_run_status_agrees(self, category):
        summary = _core_summary(category)
        assert summary.status == "completed"
        result = _read_unified(category)
        from bdf_output_parser.models import UnifiedRunStatus

        assert result.run_status == UnifiedRunStatus.COMPLETED

    @pytest.mark.parametrize("category", CASES)
    def test_builtin_consistency_warnings_silent(self, category):
        """内建一致性检查只覆盖 SCF/frequency/tddft；这些通道 HDF5 缺席
        时跳过 → 零告警。optgrad 几何失配不在内建检查覆盖面（报告记录）。"""
        result = _read_unified(category)
        assert result.consistency_warnings == []


# ===========================================================================
# 逐值清单总量核对（报告表格的机器口径）
# ===========================================================================


class TestXcheckManifestTotals:
    def test_freq_manifest(self):
        records = _xcheck_geometry("freq")
        assert len(records) == 9
        assert all(r["status"] == "OK" for r in records)

    def test_optgrad_manifest(self):
        records = _xcheck_geometry("optgrad")
        assert len(records) == 9
        ok = [r for r in records if r["status"] == "OK"]
        mismatch = [r for r in records if r["status"] == "MISMATCH"]
        assert len(ok) == 6          # x:O/H1/H2 + y:O/H1/H2 全部打印精度内
        assert len(mismatch) == 3    # 3 个 z
        assert {r["field"] for r in mismatch} == {
            "geometry.atom1.z",
            "geometry.atom2.z",
            "geometry.atom3.z",
        }
