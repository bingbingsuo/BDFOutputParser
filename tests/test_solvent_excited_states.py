"""溶剂化激发态契约 v1：真值输出与缺字段语义。"""

import json
from pathlib import Path

import pytest

from bdf_output_parser import ExcitedState, MarkdownReporter, ParseStatus, TaskType


FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture
def solvent_output():
    return (FIXTURES / "solvent_h2o_tddft.out").read_text()


@pytest.fixture
def soc_output():
    return (FIXTURES / "solvent_soc_si.out").read_text()


class TestSolventExcitedStates:
    def test_water_absorption_ground_truth(self, parser, solvent_output):
        result = parser.parse(solvent_output)
        assert result.status == ParseStatus.SUCCESS
        assert result.task_type == TaskType.TDDFT
        assert len(result.tddft_blocks) == 1
        assert result.tddft_blocks[0].spectrum_type == "spin_free"
        assert result.tddft_blocks[0].isf == 0
        assert len(result.excited_states) == 3
        for state, energy, oscillator in zip(
            result.excited_states, [11.8857, 14.1161, 14.7263], [0.0025, 0.0, 0.0639],
        ):
            assert state.Te == pytest.approx(energy)
            assert state.energy_ev == pytest.approx(energy)
            assert state.omega == pytest.approx(energy)
            assert state.oscillator_strength == pytest.approx(oscillator)
            assert state.wavelength_nm == round(1239.84193 / energy, 2)
            assert state.total_energy_au is not None
            assert state.cv_transitions
            assert state.field_sources["Te"].unit == "eV"
            assert state.field_sources["omega"].unit == "eV"
            assert state.field_sources["oscillator_strength"].unit == "dimensionless"
            assert "1239.84193" in state.field_sources["Te"].note
            assert "soc_splitting" not in state.model_dump(exclude_none=True)
            assert "soc_splitting" not in state.field_sources

    def test_field_sources_are_exact_lines(self, parser, solvent_output):
        lines = solvent_output.splitlines()
        for state in parser.parse(solvent_output).excited_states:
            for source in state.field_sources.values():
                assert source.raw_line == lines[source.line_number - 1]
                assert source.pattern
                assert source.section
                assert source.task_types == ["absorption", "fluorescence", "ecd"]
                assert source.source_file is None

    def test_parse_file_sources(self, parser):
        path = FIXTURES / "solvent_h2o_tddft.out"
        result = parser.parse_file(path)
        assert result.source_file == str(path)
        for state in result.excited_states:
            for source in state.field_sources.values():
                assert source.source_file == str(path)

    @pytest.mark.parametrize("root_line", [
        " No. 1 w= 4.2000 eV -76.0000 a.u.",
        " No. 1 w= 4.2000 eV",
        " No. 1 w= 4.2000 eV -76.0000 a.u. f= ********",
    ])
    def test_missing_oscillator_is_absent(self, parser, root_line):
        result = parser.parse(root_line)
        state = result.excited_states[0]
        assert state.Te == pytest.approx(4.2)
        assert "oscillator_strength" not in state.model_dump(exclude_none=True)
        assert "oscillator_strength" not in state.field_sources
        assert "soc_splitting" not in state.model_dump(exclude_none=True)
        assert MarkdownReporter().render(result)

    def test_table_has_no_printed_omega(self, parser, tddft_output):
        result = parser.parse(tddft_output)
        for state in result.excited_states:
            payload = state.model_dump(exclude_none=True)
            assert payload["Te"] == state.energy_ev
            assert "omega" not in payload
            assert "omega" not in state.field_sources
            assert "soc_splitting" not in payload
            source = state.field_sources["Te"]
            assert source.raw_line == tddft_output.splitlines()[source.line_number - 1]
        assert result.excited_states[0].wavelength_nm == 118.22

    def test_missing_all_contract_fields_on_model(self):
        payload = ExcitedState(index=1, energy_ev=4.2, wavelength_nm=295.2).model_dump(exclude_none=True)
        for name in ["Te", "omega", "oscillator_strength", "soc_splitting"]:
            assert name not in payload

    def test_fortran_exponents(self, parser):
        state = parser.parse(" No. 1 w= 4.2D+00 eV -7.6D+01 a.u. f= 1.0d-03").excited_states[0]
        assert state.Te == pytest.approx(4.2)
        assert state.total_energy_au == pytest.approx(-76.0)
        assert state.oscillator_strength == pytest.approx(0.001)

    def test_legacy_alternative_format_keeps_oscillator(self, parser):
        state = parser.parse(" No. 1 w= 4.2 eV extra columns f= 0.03").excited_states[0]
        assert state.oscillator_strength == pytest.approx(0.03)
        assert state.field_sources["oscillator_strength"].unit == "dimensionless"

    def test_table_missing_oscillator_is_absent(self, parser):
        content = """
 No. Pair ExSym ExEnergies Wavelengths f
 1 A 2 A 4.2 eV 295.20 nm
"""
        state = parser.parse(content).excited_states[0]
        assert state.Te == pytest.approx(4.2)
        assert "oscillator_strength" not in state.model_dump(exclude_none=True)
        assert "omega" not in state.model_dump(exclude_none=True)

    def test_soc_keyword_alone_does_not_supply_splitting(self, parser, solvent_output):
        result = parser.parse("isoc = 2\nSOC calculation requested\n" + solvent_output)
        for state in result.excited_states:
            assert "soc_splitting" not in state.model_dump(exclude_none=True)

    def test_unified_json_omits_missing_values(self, parser, tmp_path, solvent_output):
        path = tmp_path / "solvent.out"
        path.write_text(solvent_output)
        result = parser.read(out_path=path)
        payload = json.loads(result.model_dump_json())["results"]["tddft"]
        for state in payload["excited_states"] + payload["blocks"][0]["states"]:
            assert "soc_splitting" not in state
            assert state["field_sources"]["Te"]["source_file"] == str(path)


class TestSolventSOC:
    def test_real_soc_print(self, parser, soc_output):
        result = parser.parse(soc_output)
        assert len(result.tddft_blocks) == 1
        assert result.tddft_blocks[0].spectrum_type == "soc_si"
        assert len(result.excited_states) == 12
        for state, splitting in zip(result.excited_states, [
            0.00, 0.02, 0.21, 0.53, 189.67, 189.68, 189.71, 189.78,
            4077.12, 4077.12, 4077.12, 5317.43,
        ]):
            assert state.soc_splitting == pytest.approx(splitting)
            assert "soc_splitting" in state.model_dump(exclude_none=True)
            assert "oscillator_strength" not in state.model_dump(exclude_none=True)
            assert state.Te == state.omega
            assert state.label == ""
            source = state.field_sources["soc_splitting"]
            assert source.unit == "cm^-1"
            assert "lowest root" in source.note
            for source in state.field_sources.values():
                assert source.raw_line == soc_output.splitlines()[source.line_number - 1]
        assert MarkdownReporter().render(result)

    def test_multiple_tddft_modules_keep_root_namespaces(self, parser, solvent_output, soc_output):
        content = (
            "Start running module tddft\n" + solvent_output
            + "\nStart running module tddft\n" + soc_output
        )
        result = parser.parse(content)
        assert [block.spectrum_type for block in result.tddft_blocks] == ["spin_free", "soc_si"]
        assert [len(block.states) for block in result.tddft_blocks] == [3, 12]
        assert "soc_splitting" not in result.tddft_blocks[0].states[0].model_dump(exclude_none=True)
        assert result.tddft_blocks[1].states[1].soc_splitting == pytest.approx(0.02)
        for state in result.excited_states:
            for source in state.field_sources.values():
                assert source.raw_line == content.splitlines()[source.line_number - 1]

    def test_summary_only_does_not_invent_omega(self, parser, soc_output):
        content = soc_output[soc_output.index("*** List of SOC-SI results ***"):]
        state = parser.parse(content).excited_states[1]
        assert state.Te == pytest.approx(1.4821)
        assert state.soc_splitting == pytest.approx(0.02)
        assert "omega" not in state.model_dump(exclude_none=True)

    def test_missing_cm_column_is_absent(self, parser):
        content = """
 *** List of SOC-SI results ***
 No. ExEnergies Dominant Excitations Esf dE Eex(eV) (cm^-1)
 1 1.4821 eV 41.9% Spin: |S+,1> 1-th A 1.4859 -0.0039 0.0000
"""
        state = parser.parse(content).excited_states[0]
        assert state.Te == pytest.approx(1.4821)
        assert "soc_splitting" not in state.model_dump(exclude_none=True)
        assert "soc_splitting" not in state.field_sources

    def test_missing_cm_unit_does_not_claim_splitting(self, parser, soc_output):
        state = parser.parse(soc_output.replace("(cm^-1)", "(unknown)")).excited_states[0]
        assert "soc_splitting" not in state.model_dump(exclude_none=True)

    def test_symmetry_resolved_soc_format(self, parser):
        content = """
 *** List of SOC-SI results ***
 Total No. of States: 1
 No. ExSym ExEnergies Dominant Excitations Esf dE Eex(eV) (cm^-1)
 1 2 A1 1.4821 eV 41.9% 1 S+ A A1 1.4859 -0.0039 0.0000 0.00
"""
        state = parser.parse(content).excited_states[0]
        assert state.symmetry == "A1"
        assert state.Te == pytest.approx(1.4821)
        assert state.soc_splitting == 0.0
