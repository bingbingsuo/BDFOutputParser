"""WP1 三件套之一 — forces (梯度/力) 解析，对真实 fixture 数值断言。

数据源: tests/fixtures/wp1/{optgrad,freq} 的 run.egrad1 / run.pes1 /
run.out.tmp / drv.log (H2O/cc-pvQZ RHF)。
"""

from __future__ import annotations

import pytest

from bdf_output_parser import (
    BDFOutputParser,
    extract_gradient_blocks,
    parse_forces,
)

from .conftest import wp1_text


class TestEgradFiles:
    def test_freq_egrad_values(self):
        f = parse_forces(wp1_text("freq", "run.egrad1"))
        assert f.source == "egrad"
        assert f.n_atoms == 3
        assert f.energy == pytest.approx(-75.585809978008, abs=1e-9)
        rows = f.gradients
        assert rows[0].index == 1
        assert rows[0].x == pytest.approx(0.0, abs=1e-12)
        assert rows[0].z == pytest.approx(-0.0109188963, abs=1e-12)
        assert rows[1].x == pytest.approx(0.0028567724, abs=1e-12)
        assert rows[2].x == pytest.approx(-0.0028567724, abs=1e-12)
        assert rows[1].z == pytest.approx(0.0054594481, abs=1e-12)
        # 平动不变性: 梯度分量和为零
        assert sum(r.x for r in rows) == pytest.approx(0.0, abs=1e-9)
        assert sum(r.y for r in rows) == pytest.approx(0.0, abs=1e-9)
        assert sum(r.z for r in rows) == pytest.approx(0.0, abs=1e-9)

    def test_optgrad_egrad_is_final_step(self):
        f = parse_forces(wp1_text("optgrad", "run.egrad1"))
        assert f.source == "egrad"
        assert f.energy == pytest.approx(-75.585959758097, abs=1e-9)
        assert f.gradients[0].z == pytest.approx(-0.0000007416, abs=1e-12)
        assert f.gradients[1].x == pytest.approx(0.0000016208, abs=1e-12)

    def test_max_gradient_component(self):
        f = parse_forces(wp1_text("freq", "run.egrad1"))
        assert f.max_gradient_component == pytest.approx(0.0109188963, abs=1e-12)


class TestPesTrajectory:
    def test_all_cycles_extracted(self):
        blocks = extract_gradient_blocks(wp1_text("optgrad", "run.pes1"))
        assert len(blocks) == 6
        assert all(b["source"] == "pes" for b in blocks)

    def test_first_and_last_cycle(self):
        blocks = extract_gradient_blocks(wp1_text("optgrad", "run.pes1"))
        first, last = blocks[0], blocks[-1]
        assert first["energy"] == pytest.approx(-75.58580998, abs=5e-9)
        assert first["rows"][0].element == "O"
        assert first["rows"][0].z == pytest.approx(-0.01091890, abs=5e-9)
        assert last["energy"] == pytest.approx(-75.58595976, abs=5e-9)
        assert [r.element for r in last["rows"]] == ["O", "H", "H"]
        assert last["rows"][0].z == pytest.approx(-0.00000074, abs=5e-9)
        assert last["rows"][1].x == pytest.approx(0.00000162, abs=5e-9)

    def test_parse_forces_takes_last_cycle(self):
        f = parse_forces(wp1_text("optgrad", "run.pes1"))
        assert f.source == "pes"
        assert f.energy == pytest.approx(-75.58595976, abs=5e-9)
        assert f.n_atoms == 3
        assert f.gradients[2].x == pytest.approx(-0.00000162, abs=5e-9)


class TestOutTmpForces:
    def test_freq_cartesian_forces_max_rms(self):
        f = parse_forces(wp1_text("freq", "run.out.tmp"))
        assert f.max_force == pytest.approx(0.01091890, abs=5e-9)
        assert f.rms_force == pytest.approx(0.00306126, abs=5e-9)

    def test_freq_prefers_full_precision_tot_egrad(self):
        f = parse_forces(wp1_text("freq", "run.out.tmp"))
        assert f.source == "tot_egrad"
        assert f.n_atoms == 3
        assert f.gradients[0].z == pytest.approx(-0.0109188963, abs=1e-12)
        assert f.gradients[1].x == pytest.approx(0.0028567724, abs=1e-12)
        # 与 Cartesian Forces Max 一致
        assert f.max_gradient_component == pytest.approx(f.max_force, abs=5e-9)

    def test_optgrad_six_steps_last_block_wins(self):
        blocks = extract_gradient_blocks(wp1_text("optgrad", "run.out.tmp"))
        tot_blocks = [b for b in blocks if b["source"] == "tot_egrad"]
        assert len(tot_blocks) == 6
        f = parse_forces(wp1_text("optgrad", "run.out.tmp"))
        assert f.source == "tot_egrad"
        assert f.gradients[0].z == pytest.approx(-0.0000007416, abs=1e-12)
        assert f.gradients[2].x == pytest.approx(-0.0000016208, abs=1e-12)

    def test_checkdata_fallback_when_no_full_precision(self):
        text = """
  CHECKDATA:GRAD:GS:         0.000000         0.000000        -0.010919
  CHECKDATA:GRAD:GS:         0.002857         0.000000         0.005459
  CHECKDATA:GRAD:GS:        -0.002857         0.000000         0.005459
"""
        f = parse_forces(text)
        assert f.source == "checkdata"
        assert f.n_atoms == 3
        assert f.gradients[0].z == pytest.approx(-0.010919, abs=5e-7)

    def test_eri_grad_contribution_not_treated_as_total(self):
        # ERI_GRAD 是分量贡献 (单位 Hartree/Bohr 量级 ~2.77)，不是总梯度
        text = """
  CHECKDATA:GRAD:ERI_GRAD:         0.000000         0.000000        -2.770822
  CHECKDATA:GRAD:ERI_GRAD:         1.924902         0.000000         1.385411
"""
        blocks = extract_gradient_blocks(text)
        assert blocks == []


class TestUnimovibGradientTable:
    def test_drv_log_table(self):
        f = parse_forces(wp1_text("freq", "drv.log"))
        assert f.source == "unimovib_table"
        assert f.n_atoms == 3
        assert [r.element for r in f.gradients] == ["O", "H", "H"]
        assert f.gradients[0].z == pytest.approx(-0.01091890, abs=5e-9)
        assert f.gradients[1].x == pytest.approx(0.00285677, abs=5e-9)
        assert f.gradients[2].z == pytest.approx(0.00545945, abs=5e-9)


class TestIntegratedParse:
    def test_parse_out_tmp_forces_section(self):
        r = BDFOutputParser().parse(wp1_text("freq", "run.out.tmp"))
        assert r.forces.max_force == pytest.approx(0.01091890, abs=5e-9)
        assert r.forces.rms_force == pytest.approx(0.00306126, abs=5e-9)
        assert r.forces.n_atoms == 3
        assert r.forces.gradients[0].z == pytest.approx(-0.0109188963, abs=1e-12)

    def test_parse_optgrad_forces_section(self):
        r = BDFOutputParser().parse(wp1_text("optgrad", "run.out.tmp"))
        assert r.forces.source == "tot_egrad"
        assert r.forces.gradients[1].x == pytest.approx(0.0000016208, abs=1e-12)

    def test_no_forces_in_plain_energy_output(self, parser, energy_output):
        r = parser.parse(energy_output)
        assert r.forces.gradients == []
        assert r.forces.max_force is None
        assert r.forces.source is None

    def test_forces_json_serializable(self):
        r = BDFOutputParser().parse(wp1_text("freq", "run.out.tmp"))
        payload = r.model_dump_json(exclude_none=True)
        assert '"max_force"' in payload
        assert '"gradients"' in payload
