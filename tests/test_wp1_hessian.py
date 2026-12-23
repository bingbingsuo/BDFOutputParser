"""WP1 三件套之二 — Hessian 解析，对真实 fixture 数值断言。

数据源: tests/fixtures/wp1/freq 的 run.hess / run.umv (FFX) /
run.out.tmp (CHECKDATA:HESS:GS) / drv.log (CHECKDATA:BDFOPT:HESSIAN)。
H2O/cc-pvQZ RHF，3 原子 → 9×9 笛卡尔 Hessian (Hartree/Bohr^2)。
"""

from __future__ import annotations

import pytest

from bdf_output_parser import (
    BDFOutputParser,
    HessianData,
    parse_hess_file,
    parse_hess_text,
    parse_hessian,
)

from .conftest import WP1_FIXTURES, wp1_text


def _reference_matrix() -> list[list[float]]:
    """以全精度的 run.hess 行主序矩阵为基准。"""
    h = parse_hess_file(WP1_FIXTURES / "freq" / "run.hess")
    assert h.matrix
    return h.matrix


def _max_dev(a: list[list[float]], b: list[list[float]]) -> float:
    return max(abs(x - y) for ra, rb in zip(a, b) for x, y in zip(ra, rb))


class TestHessFile:
    def test_shape_and_source(self):
        h = parse_hess_file(WP1_FIXTURES / "freq" / "run.hess")
        assert h.source == "hess_file"
        assert h.n_atoms == 3
        assert h.n_dof == 9
        assert all(len(row) == 9 for row in h.matrix)

    def test_spot_values(self):
        h = parse_hess_file(WP1_FIXTURES / "freq" / "run.hess")
        m = h.matrix
        assert m[0][0] == pytest.approx(0.7609601413, abs=1e-9)   # H(Ox,Ox)
        assert m[1][1] == pytest.approx(-0.0104285475, abs=1e-9)  # H(Oy,Oy)
        assert m[2][2] == pytest.approx(0.4351090674, abs=1e-9)   # H(Oz,Oz)
        assert m[0][3] == pytest.approx(-0.3804800706, abs=1e-9)  # H(Ox,H1x)
        assert m[0][5] == pytest.approx(-0.2725818252, abs=1e-9)  # H(Ox,H1z)
        assert m[0][8] == pytest.approx(0.2725818252, abs=1e-9)   # H(Ox,H2z)
        assert m[3][3] == pytest.approx(0.4154317871, abs=1e-9)   # H(H1x,H1x)
        assert m[3][5] == pytest.approx(0.2327597085, abs=1e-9)   # H(H1x,H1z)
        assert m[5][8] == pytest.approx(0.0134205172, abs=1e-9)   # H(H1z,H2z)
        assert m[8][8] == pytest.approx(0.2041340165, abs=1e-9)   # H(H2z,H2z)

    def test_symmetry(self):
        m = _reference_matrix()
        dev = max(abs(m[i][j] - m[j][i]) for i in range(9) for j in range(9))
        assert dev < 1e-8

    def test_missing_file_returns_empty(self):
        h = parse_hess_file("/nonexistent/run.hess")
        assert h == HessianData()
        assert h.matrix == []
        assert h.n_atoms == 0


class TestUmvFfx:
    def test_ffx_matches_run_hess(self):
        ref = _reference_matrix()
        h = parse_hess_file(WP1_FIXTURES / "freq" / "run.umv")
        assert h.source == "umv_ffx"
        assert h.n_atoms == 3
        assert _max_dev(h.matrix, ref) < 1e-9


class TestCheckdataHess:
    def test_out_tmp_block_layout(self):
        ref = _reference_matrix()
        h = parse_hessian(wp1_text("freq", "run.out.tmp"))
        assert h.source == "checkdata_hess_gs"
        assert h.n_atoms == 3
        # CHECKDATA 打印 6 位小数 → 容差 5e-7
        assert _max_dev(h.matrix, ref) < 5e-7

    def test_drv_log_bdfopt_strip_layout(self):
        ref = _reference_matrix()
        h = parse_hessian(wp1_text("freq", "drv.log"))
        assert h.source == "bdfopt_hessian"
        assert h.n_atoms == 3
        # BDFOPT 打印 4 位小数 → 容差 5e-5
        assert _max_dev(h.matrix, ref) < 5e-5


class TestIntegratedParse:
    def test_parse_out_tmp_hessian(self):
        r = BDFOutputParser().parse(wp1_text("freq", "run.out.tmp"))
        ref = _reference_matrix()
        assert r.hessian.source == "checkdata_hess_gs"
        assert r.hessian.n_atoms == 3
        assert _max_dev(r.hessian.matrix, ref) < 5e-7

    def test_parse_drv_log_hessian(self):
        r = BDFOutputParser().parse(wp1_text("freq", "drv.log"))
        ref = _reference_matrix()
        assert r.hessian.source == "bdfopt_hessian"
        assert _max_dev(r.hessian.matrix, ref) < 5e-5

    def test_optgrad_output_has_no_hessian(self):
        r = BDFOutputParser().parse(wp1_text("optgrad", "run.out.tmp"))
        assert r.hessian.matrix == []
        assert r.hessian.source is None

    def test_plain_energy_output_has_no_hessian(self, parser, energy_output):
        r = parser.parse(energy_output)
        assert r.hessian == HessianData()

    def test_hess_text_direct(self):
        text = "HESSIAN\n" + "\n".join(
            f"  {v: .10f}" for row in _reference_matrix() for v in row
        )
        h = parse_hess_text(text)
        assert h.source == "hess_file"
        assert _max_dev(h.matrix, _reference_matrix()) < 1e-12

    def test_json_serializable(self):
        r = BDFOutputParser().parse(wp1_text("freq", "run.out.tmp"))
        payload = r.model_dump_json(exclude_none=True)
        assert '"hessian"' in payload
        assert '"n_atoms"' in payload
