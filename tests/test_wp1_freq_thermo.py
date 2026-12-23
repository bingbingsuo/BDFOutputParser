"""WP1 三件套之三 — freq/thermo 校准解析，对真实 fixture 数值断言。

数据源: tests/fixtures/wp1/freq/drv.log (H2O/cc-pvQZ RHF，UniMoVib
频率表 + Thermal Contributions to Energies 区段)。
对照原文: 频率 1764.0437/3889.6628/4040.3039 cm^-1，
ZPE 0.022085 Hartree，Sum of electronic and Gibbs = -75.581340。
"""

from __future__ import annotations

import pytest

from bdf_output_parser import (
    BDFOutputParser,
    MarkdownReporter,
    parse_thermo_calibration,
)
from bdf_output_parser.models import ParseStatus, TaskType

from .conftest import wp1_text


class TestFrequencies:
    @pytest.fixture
    def result(self):
        return BDFOutputParser().parse(wp1_text("freq", "drv.log"))

    def test_status_and_task(self, result):
        assert result.status == ParseStatus.SUCCESS
        assert result.task_type in (TaskType.FREQUENCY, TaskType.OPT_FREQ)

    def test_vibrational_frequencies(self, result):
        assert result.frequencies.frequencies == pytest.approx(
            [1764.0437, 3889.6628, 4040.3039], abs=5e-5
        )
        assert result.frequencies.irreps == ["A1", "A1", "B2"]
        assert result.frequencies.ir_intensities == pytest.approx(
            [86.1770, 0.2462, 14.1961], abs=5e-5
        )
        assert result.frequencies.reduced_masses == pytest.approx(
            [1.0900, 1.0373, 1.0861], abs=5e-5
        )
        assert result.frequencies.force_constants == pytest.approx(
            [1.9985, 9.2462, 10.4463], abs=5e-5
        )
        assert result.frequencies.n_imaginary == 0

    def test_translations_rotations(self, result):
        assert result.frequencies.translations_rotations == pytest.approx(
            [0.0210, -0.0121, 0.0000, -392.4518, -224.9143, -287.0010], abs=5e-5
        )

    def test_frequency_scale_factor(self, result):
        assert result.frequencies.frequency_scale_factor == 1.0
        assert result.frequencies.scaling_tolerance_cm1 == 0.0

    def test_electronic_total_energy(self, result):
        # "Electronic total energy :  -75.585810  Hartree"
        assert result.energies.total_energy == pytest.approx(-75.585810, abs=5e-7)


class TestThermoCalibration:
    @pytest.fixture
    def thermo(self):
        return BDFOutputParser().parse(wp1_text("freq", "drv.log")).thermochemistry

    def test_sums_of_electronic(self, thermo):
        assert thermo.electronic_plus_zpe == pytest.approx(-75.563725, abs=5e-7)
        assert thermo.electronic_plus_thermal == pytest.approx(-75.560891, abs=5e-7)
        assert thermo.electronic_plus_enthalpy == pytest.approx(-75.559947, abs=5e-7)
        assert thermo.electronic_plus_gibbs == pytest.approx(-75.581340, abs=5e-7)

    def test_thermal_corrections(self, thermo):
        assert thermo.zero_point_energy == pytest.approx(0.022085, abs=5e-7)
        assert thermo.thermal_correction_energy == pytest.approx(0.024919, abs=5e-7)
        assert thermo.thermal_correction_enthalpy == pytest.approx(0.025863, abs=5e-7)
        assert thermo.thermal_correction_gibbs == pytest.approx(0.004470, abs=5e-7)

    def test_calibration_context(self, thermo):
        assert thermo.temperature == pytest.approx(298.15, abs=1e-4)
        assert thermo.pressure == pytest.approx(1.0, abs=1e-4)
        assert thermo.molecular_mass_amu == pytest.approx(18.009463, abs=5e-7)
        assert thermo.degeneracy == 1
        assert thermo.rotational_symmetry_number == 2

    def test_zpe_consistency(self, thermo):
        # E_elec + ZPE == Sum of electronic and zero-point
        e_elec = -75.585810
        assert thermo.electronic_plus_zpe == pytest.approx(
            e_elec + thermo.zero_point_energy, abs=5e-6
        )
        assert thermo.electronic_plus_gibbs == pytest.approx(
            e_elec + thermo.thermal_correction_gibbs, abs=5e-6
        )

    def test_parse_thermo_calibration_standalone(self):
        t = parse_thermo_calibration(wp1_text("freq", "drv.log"))
        assert t.zero_point_energy == pytest.approx(0.022085, abs=5e-7)
        assert t.temperature == pytest.approx(298.15, abs=1e-4)

    def test_no_thermo_in_optgrad_output(self):
        t = parse_thermo_calibration(wp1_text("optgrad", "run.out.tmp"))
        assert t.electronic_plus_zpe is None
        assert t.temperature is None

    def test_legacy_equals_style_still_works(self, parser):
        text = "Electronic + ZPE = -1.0\nElectronic + Gibbs = -1.5"
        r = parser.parse(text)
        assert r.thermochemistry.electronic_plus_zpe == -1.0
        assert r.thermochemistry.electronic_plus_gibbs == -1.5
        assert r.thermochemistry.temperature is None


class TestIntegration:
    def test_json_round_trip(self):
        r = BDFOutputParser().parse(wp1_text("freq", "drv.log"))
        data = r.model_dump(exclude_none=True)
        assert data["thermochemistry"]["electronic_plus_gibbs"] == pytest.approx(
            -75.581340, abs=5e-7
        )
        assert data["frequencies"]["frequency_scale_factor"] == 1.0

    def test_markdown_renders(self):
        r = BDFOutputParser().parse(wp1_text("freq", "drv.log"))
        md = MarkdownReporter(language="zh").render(r)
        assert "1764.04" in md
        assert MarkdownReporter(language="en").render(r)
