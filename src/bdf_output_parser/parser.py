"""
BDF Output Parser — 主解析器

合并 BDFAssistant、BDFExecuteAgent、BDFEasyInput 三套解析器的最优逻辑。
自动检测 task_type，无需调用方传入。

权威源策略（关键数据权威源治理任务书 v1，路径①交付）：
  HDF5-first, text-fallback ——
    1) 已入 HDF5 注册表的关键量：HDF5 为唯一权威；
    2) HDF5 缺席的量（B 类）：文本通道是**优先级 fallback**，不是调和；
    3) output 打印永不作数值权威（展示层）；
    4) HDF5 mirror-write 失败（ierr≠0）必须告警——否则 HDF5-first
       会静默退化回 text，权威层名存实亡（见 MirrorWriteEvent）。
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any, Optional

from .derivatives import (
    has_calibration,
    parse_forces,
    parse_hessian,
    parse_thermo_calibration,
)
from .models import (
    AOLabel,
    Atom,
    BDFParseResult,
    BDFUnifiedResult,
    ConsistencyWarning,
    EnergyData,
    ExcitedState,
    ExcitedStateFieldSource,
    ForcesData,
    FrequencyData,
    GeometryData,
    HessianData,
    IrrepSAO,
    MirrorWriteEvent,
    OptimizationData,
    ParseStatus,
    SAOLine,
    SAOParseResult,
    SCFData,
    TaskType,
    TDDFTBlock,
    ThermochemistryData,
    UnifiedParseStatus,
    UnifiedResultStatus,
    UnifiedRunStatus,
)
from . import patterns as P

# 权威源策略标识（与 BDFUnifiedResult.authority_policy 默认值一致）
AUTHORITY_POLICY = "hdf5-first-text-fallback"

# HDF5 mirror-write 失败的用户可读告警模板
_MIRROR_WARNING_TEMPLATE = (
    "HDF5 mirror write failed: {module} ierr={ierr}"
    "{quantity_suffix}; affected quantities degrade to text channel "
    "(HDF5-first fallback, not reconciliation)"
)


class BDFOutputParser:
    """
    统一 BDF 输出解析器。

    Usage:
        parser = BDFOutputParser()
        result = parser.parse(bdf_output_text)
        # or
        result = parser.parse_file("bdf.out")

        # Schema JSON
        json_str = result.model_dump_json(exclude_none=True, indent=2)

        # Markdown
        from bdf_output_parser.reporters.markdown import MarkdownReporter
        md = MarkdownReporter().render(result)
    """

    def parse(self, content: str) -> BDFParseResult:
        """解析 BDF 输出文本，自动检测 task_type。"""
        if not content or not content.strip():
            return BDFParseResult(status=ParseStatus.EMPTY)

        task_type = self._detect_task_type(content)
        errors = self._extract_errors(content)
        warnings = self._extract_warnings(content)
        mirror_write_events = self._extract_mirror_write_events(content)
        for message in self._mirror_warning_messages(mirror_write_events):
            if message not in warnings:
                warnings.append(message)

        has_data = False

        energies = self._extract_energies(content, task_type)
        if energies.total_energy is not None:
            has_data = True

        geometry = self._extract_geometry(content)
        if geometry.atoms:
            has_data = True

        frequencies = self._extract_frequencies(content)
        if frequencies.frequencies:
            has_data = True

        thermochemistry = self._extract_thermochemistry(content)

        forces = parse_forces(content)
        if forces.gradients or forces.max_force is not None:
            has_data = True

        hessian = parse_hessian(content)
        if hessian.matrix:
            has_data = True

        tddft_blocks = self._extract_tddft(content)
        if tddft_blocks:
            has_data = True

        optimization = self._extract_optimization(content)
        if optimization.n_steps > 0:
            has_data = True

        scf = self._extract_scf(content)

        if errors:
            status = ParseStatus.PARSE_ERROR
        elif has_data:
            status = ParseStatus.SUCCESS
        else:
            status = ParseStatus.PARTIAL

        return BDFParseResult(
            status=status,
            task_type=task_type,
            energies=energies,
            geometry=geometry,
            frequencies=frequencies,
            thermochemistry=thermochemistry,
            tddft_blocks=tddft_blocks,
            optimization=optimization,
            scf=scf,
            forces=forces,
            hessian=hessian,
            warnings=warnings,
            errors=errors,
            mirror_write_events=mirror_write_events,
        )

    def parse_file(self, path: str | Path) -> BDFParseResult:
        """从文件解析 BDF 输出。"""
        p = Path(path)
        if not p.exists():
            return BDFParseResult(status=ParseStatus.EMPTY, source_file=str(path))

        content = p.read_text(encoding="utf-8", errors="ignore")
        result = self.parse(content)
        result.source_file = str(path)
        self._set_excited_state_source_file(result, str(path))
        return result

    @staticmethod
    def _set_excited_state_source_file(result: BDFParseResult, path: str) -> None:
        for state in result.excited_states:
            for source in state.field_sources.values():
                source.source_file = path

    def read(
        self,
        *,
        out_path: str | Path | None = None,
        out_tmp_path: str | Path | None = None,
        hdf5_path: str | Path | None = None,
        artifact_paths: dict[str, str] | None = None,
        artifact_manifest: dict[str, Any] | None = None,
    ) -> BDFUnifiedResult:
        """Read BDF output artifacts into one parser-owned result model.

        This first slice deliberately wraps existing readers:
        ``parse(text)`` for ``.out`` and ``BDFCoreStateInspector`` for
        ``.bdfh5``.  Missing optional files are recorded in ``raw_refs`` rather
        than raised as exceptions.
        """

        output_text = self._read_optional_text(out_path)
        out_tmp_text = self._read_optional_text(out_tmp_path)
        parse_result = self.parse(output_text) if output_text is not None else None
        if parse_result is not None and out_path is not None:
            self._set_excited_state_source_file(parse_result, str(out_path))
        core_summary = self._read_core_state(hdf5_path)
        hdf5_scf_result = self._extract_hdf5_scf_result(core_summary)
        hdf5_opt_result = self._extract_hdf5_opt_result(core_summary)
        hdf5_frequency_result = self._extract_hdf5_frequency_result(core_summary)
        hdf5_tddft_result = self._extract_hdf5_tddft_result(core_summary)

        parse_status = self._unified_parse_status(parse_result, out_path)
        output_run_status = self._run_status_from_output(parse_result, output_text)
        hdf5_run_status = self._run_status_from_core_state(core_summary)

        diagnostics = self._build_unified_diagnostics(
            parse_result,
            core_summary,
            output_text,
            out_tmp_text,
        )
        run_status = (
            hdf5_run_status
            or self._run_status_from_diagnostics(diagnostics)
            or output_run_status
            or UnifiedRunStatus.UNKNOWN
        )
        restart = self._build_unified_restart(
            core_summary,
            artifact_paths,
            artifact_manifest,
        )
        consistency_warnings = self._build_consistency_warnings(
            hdf5_run_status=hdf5_run_status,
            output_run_status=output_run_status,
            parse_result=parse_result,
            hdf5_scf_result=hdf5_scf_result,
            hdf5_frequency_result=hdf5_frequency_result,
            hdf5_tddft_result=hdf5_tddft_result,
        )
        result_status = self._unified_result_status(
            run_status,
            parse_status,
            diagnostics,
            restart,
        )

        field_sources = self._build_field_sources(
            parse_result,
            core_summary,
            diagnostics,
            restart,
            hdf5_scf_result,
            hdf5_opt_result,
            hdf5_frequency_result,
            hdf5_tddft_result,
        )
        raw_refs = self._build_raw_refs(out_path, out_tmp_path, hdf5_path)
        results = self._build_results(
            parse_result,
            hdf5_scf_result,
            hdf5_opt_result,
            hdf5_frequency_result,
            hdf5_tddft_result,
        )

        return BDFUnifiedResult(
            task_type=str(parse_result.task_type.value) if parse_result else None,
            run_status=run_status,
            parse_status=parse_status,
            result_status=result_status,
            success=result_status
            in {UnifiedResultStatus.USABLE, UnifiedResultStatus.USABLE_WITH_WARNINGS},
            execution=self._build_execution(core_summary),
            results=results,
            diagnostics=diagnostics,
            restart=restart,
            artifacts={
                "paths": artifact_paths or {},
                "manifest": artifact_manifest or {},
            },
            quality=self._build_quality(
                parse_result,
                diagnostics,
                consistency_warnings,
                hdf5_frequency_result,
                hdf5_tddft_result,
            ),
            field_sources=field_sources,
            consistency_warnings=consistency_warnings,
            raw_refs=raw_refs,
        )

    @staticmethod
    def _read_optional_text(path: str | Path | None) -> str | None:
        if path is None:
            return None
        p = Path(path)
        if not p.exists() or not p.is_file():
            return None
        return p.read_text(encoding="utf-8", errors="replace")

    @staticmethod
    def _read_core_state(path: str | Path | None) -> dict[str, Any] | None:
        if path is None:
            return None
        p = Path(path)
        if not p.exists() or not p.is_file():
            return None
        from .core_state import BDFCoreStateInspector

        summary = BDFCoreStateInspector().read(str(p))
        return summary.model_dump(mode="json")

    @staticmethod
    def _unified_parse_status(
        parse_result: BDFParseResult | None,
        out_path: str | Path | None,
    ) -> UnifiedParseStatus:
        if parse_result is None:
            return UnifiedParseStatus.UNAVAILABLE
        if parse_result.status == ParseStatus.SUCCESS:
            return UnifiedParseStatus.COMPLETE
        if parse_result.status == ParseStatus.PARTIAL:
            return UnifiedParseStatus.PARTIAL
        if parse_result.status == ParseStatus.PARSE_ERROR:
            return UnifiedParseStatus.FAILED
        return UnifiedParseStatus.EMPTY

    @staticmethod
    def _run_status_from_core_state(
        core_summary: dict[str, Any] | None,
    ) -> UnifiedRunStatus | None:
        if not core_summary or not core_summary.get("available"):
            return None
        raw = str(core_summary.get("status") or "").lower()
        if raw in {item.value for item in UnifiedRunStatus}:
            return UnifiedRunStatus(raw)
        return None

    @staticmethod
    def _run_status_from_output(
        parse_result: BDFParseResult | None,
        output_text: str | None,
    ) -> UnifiedRunStatus | None:
        if output_text and P.CONVERGENCE_BDF.search(output_text):
            return UnifiedRunStatus.COMPLETED
        if parse_result is None:
            return None
        if parse_result.status == ParseStatus.SUCCESS:
            return UnifiedRunStatus.COMPLETED
        if parse_result.status == ParseStatus.PARSE_ERROR:
            return UnifiedRunStatus.FAILED
        return None

    @staticmethod
    def _run_status_from_diagnostics(
        diagnostics: dict[str, Any],
    ) -> UnifiedRunStatus | None:
        if diagnostics.get("primary_failure"):
            return UnifiedRunStatus.FAILED
        return None

    @staticmethod
    def _unified_result_status(
        run_status: UnifiedRunStatus,
        parse_status: UnifiedParseStatus,
        diagnostics: dict[str, Any],
        restart: dict[str, Any],
    ) -> UnifiedResultStatus:
        has_warnings = bool(diagnostics.get("warnings"))
        has_restart = bool(
            restart.get("assets")
            or restart.get("scratch")
            or restart.get("modules")
        )
        if run_status == UnifiedRunStatus.COMPLETED:
            if parse_status in {
                UnifiedParseStatus.COMPLETE,
                UnifiedParseStatus.PARTIAL,
            }:
                if has_warnings:
                    return UnifiedResultStatus.USABLE_WITH_WARNINGS
                return UnifiedResultStatus.USABLE
            return UnifiedResultStatus.UNKNOWN
        if run_status in {UnifiedRunStatus.FAILED, UnifiedRunStatus.INTERRUPTED}:
            if has_restart:
                return UnifiedResultStatus.INCOMPLETE_RESTARTABLE
            return UnifiedResultStatus.NOT_USABLE
        return UnifiedResultStatus.UNKNOWN

    @staticmethod
    def _build_results(
        parse_result: BDFParseResult | None,
        hdf5_scf_result: dict[str, Any] | None = None,
        hdf5_opt_result: dict[str, Any] | None = None,
        hdf5_frequency_result: dict[str, Any] | None = None,
        hdf5_tddft_result: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        if parse_result is None:
            results: dict[str, Any] = {}
        else:
            results = {
                "energies": parse_result.energies.model_dump(mode="json"),
                "scf": parse_result.scf.model_dump(mode="json"),
                "geometry": parse_result.geometry.model_dump(mode="json"),
                "optimization": parse_result.optimization.model_dump(mode="json"),
                "frequency": parse_result.frequencies.model_dump(mode="json"),
                "thermochemistry": parse_result.thermochemistry.model_dump(mode="json"),
                "tddft": {
                    "blocks": [
                        block.model_dump(mode="json", exclude_none=True)
                        for block in parse_result.tddft_blocks
                    ],
                    "excited_states": [
                        state.model_dump(mode="json", exclude_none=True)
                        for state in parse_result.excited_states
                    ],
                },
            }

        if hdf5_scf_result:
            energies = results.setdefault("energies", {})
            scf = results.setdefault("scf", {})
            if hdf5_scf_result.get("total_energy") is not None:
                energies["total_energy"] = hdf5_scf_result["total_energy"]
            if hdf5_scf_result.get("scf_energy") is not None:
                energies["scf_energy"] = hdf5_scf_result["scf_energy"]
                scf["final_energy"] = hdf5_scf_result["scf_energy"]
            if hdf5_scf_result.get("converged") is not None:
                scf["converged"] = hdf5_scf_result["converged"]
            if hdf5_scf_result.get("n_iterations") is not None:
                scf["n_iterations"] = hdf5_scf_result["n_iterations"]
            if hdf5_scf_result.get("latest"):
                scf["latest"] = hdf5_scf_result["latest"]
            if hdf5_scf_result.get("contexts"):
                scf["contexts"] = hdf5_scf_result["contexts"]

        if hdf5_opt_result:
            hdf5_geometry = hdf5_opt_result.get("geometry") or {}
            hdf5_optimization = hdf5_opt_result.get("optimization") or {}
            geometry = results.setdefault("geometry", {})
            optimization = results.setdefault("optimization", {})

            if isinstance(hdf5_geometry, dict):
                current = hdf5_geometry.get("current")
                final = hdf5_geometry.get("final")
                if current:
                    geometry["current"] = current
                if final:
                    geometry["final"] = final
                    if final.get("atoms"):
                        geometry["atoms"] = final["atoms"]
                elif current and not geometry.get("atoms"):
                    # Current geometry is restart-ready, but it is not the
                    # public final geometry. Keep it under geometry.current.
                    geometry.setdefault("atoms", [])

            if isinstance(hdf5_optimization, dict) and hdf5_optimization:
                optimization.update(hdf5_optimization)

        if hdf5_frequency_result:
            frequency = results.setdefault("frequency", {})
            if hdf5_frequency_result.get("frequencies_cm1") is not None:
                frequency["frequencies"] = hdf5_frequency_result["frequencies_cm1"]
            if hdf5_frequency_result.get("ir_intensities_km_mol") is not None:
                frequency["ir_intensities"] = hdf5_frequency_result["ir_intensities_km_mol"]
            if hdf5_frequency_result.get("reduced_masses_amu") is not None:
                frequency["reduced_masses"] = hdf5_frequency_result["reduced_masses_amu"]
            if hdf5_frequency_result.get("force_constants_mdyn_angstrom") is not None:
                frequency["force_constants"] = hdf5_frequency_result["force_constants_mdyn_angstrom"]
            for key in (
                "n_atoms",
                "n_modes",
                "imaginary_count",
                "converged",
                "has_ir",
                "has_raman",
                "raman_activities_a4_amu",
                "depolarization_ratios",
                "normal_modes_cartesian",
                "atomic_numbers",
                "coordinates_bohr",
                "attrs",
            ):
                if hdf5_frequency_result.get(key) is not None:
                    frequency[key] = hdf5_frequency_result[key]
            frequencies = frequency.get("frequencies") or []
            if frequencies:
                imaginary = [value for value in frequencies if value < 0]
                frequency["imaginary_frequencies"] = imaginary
                frequency["n_imaginary"] = int(hdf5_frequency_result.get("imaginary_count", len(imaginary)))
                frequency["is_stable"] = frequency["n_imaginary"] == 0

        if hdf5_tddft_result:
            tddft = results.setdefault("tddft", {})
            states = hdf5_tddft_result.get("states") or []
            for key in (
                "itda",
                "tda",
                "isf",
                "n_roots_requested",
                "n_roots_found",
                "imaginary_complex_count",
                "negative_excitation_count",
            ):
                if hdf5_tddft_result.get(key) is not None:
                    tddft[key] = hdf5_tddft_result[key]
            tddft["excited_states"] = states
            tddft["blocks"] = [
                {
                    "isf": hdf5_tddft_result.get("isf"),
                    "itda": hdf5_tddft_result.get("itda"),
                    "tda": hdf5_tddft_result.get("tda"),
                    "states": states,
                }
            ]

        return results

    @staticmethod
    def _build_execution(core_summary: dict[str, Any] | None) -> dict[str, Any]:
        if not core_summary:
            return {}
        return {
            "core_state_summary": core_summary,
            "run": {
                "status": core_summary.get("status"),
                "current_module": core_summary.get("current_module"),
                "last_successful_module": core_summary.get("last_successful_module"),
                "failed_module": core_summary.get("failed_module"),
                "interrupted_module": core_summary.get("interrupted_module"),
                "restartable": core_summary.get("restartable"),
                "elapsed_sec": core_summary.get("elapsed_sec"),
            },
            "workflow": core_summary.get("workflow") or {},
            "provenance": core_summary.get("provenance") or {},
        }

    def _build_unified_diagnostics(
        self,
        parse_result: BDFParseResult | None,
        core_summary: dict[str, Any] | None,
        output_text: str | None,
        out_tmp_text: str | None,
    ) -> dict[str, Any]:
        diagnostics = {
            "status": None,
            "primary_failure": None,
            "warnings": [],
            "secondary_diagnostics": [],
            "evidence": [],
            "recoverable": None,
            "suggested_actions": [],
        }

        if core_summary:
            diagnostics["status"] = core_summary.get("status")
            self._add_core_state_diagnostics(diagnostics, core_summary)

        if parse_result:
            for error in parse_result.errors:
                diagnostics["secondary_diagnostics"].append(
                    {"source": "output", "message": error, "severity": "error"}
                )
            for warning in parse_result.warnings:
                diagnostics["warnings"].append(
                    {"source": "output", "message": warning, "severity": "warning"}
                )
            if parse_result.mirror_write_events:
                # 治理路径①：mirror-write 失败结构化上报——HDF5-first
                # 静默退化回 text 的显式证据，消费方据此降级信任。
                diagnostics["mirror_write"] = [
                    event.model_dump(mode="json", exclude_none=True)
                    for event in parse_result.mirror_write_events
                ]

        for source, text in (
            ("output", output_text),
            ("output_tmp", out_tmp_text),
        ):
            if not text:
                continue
            blocks = self._extract_structured_blocks(text, "BDF_ERROR")
            for body in blocks:
                record = self._structured_block_to_record(
                    body,
                    source=source,
                    default_severity="fatal",
                )
                if diagnostics["primary_failure"] is None:
                    diagnostics["primary_failure"] = record
                else:
                    diagnostics["secondary_diagnostics"].append(record)
            for body in self._extract_structured_blocks(text, "BDF_WARNING"):
                diagnostics["warnings"].append(
                    self._structured_block_to_record(
                        body,
                        source=source,
                        default_severity="warning",
                    )
                )

        primary = diagnostics.get("primary_failure")
        if isinstance(primary, dict):
            diagnostics["recoverable"] = primary.get("recoverable")
            suggestion = primary.get("suggestion")
            if suggestion:
                diagnostics["suggested_actions"].append(suggestion)
        return diagnostics

    def _add_core_state_diagnostics(
        self,
        diagnostics: dict[str, Any],
        core_summary: dict[str, Any],
    ) -> None:
        records = core_summary.get("diagnostics") or {}
        if not isinstance(records, dict):
            return
        for module, module_data in records.items():
            if not isinstance(module_data, dict):
                continue
            failure = self._latest_diagnostic_record(module_data, "failure")
            if failure:
                normalized = dict(failure)
                normalized.setdefault("module", module)
                normalized.setdefault("source", "hdf5")
                diagnostics["primary_failure"] = normalized
                diagnostics["evidence"].append(f"core_state:/diagnostics/{module}/last_failure")
            warning = self._latest_diagnostic_record(module_data, "warning")
            if warning:
                normalized_warning = dict(warning)
                normalized_warning.setdefault("module", module)
                normalized_warning.setdefault("source", "hdf5")
                diagnostics["warnings"].append(normalized_warning)
                diagnostics["evidence"].append(f"core_state:/diagnostics/{module}/last_warning")

    @staticmethod
    def _latest_diagnostic_record(
        module_data: dict[str, Any],
        kind: str,
    ) -> dict[str, Any] | None:
        last = module_data.get(f"last_{kind}")
        if isinstance(last, dict) and last:
            return last
        records = module_data.get(f"{kind}s")
        if not isinstance(records, dict) or not records:
            return None
        latest_key = sorted(str(key) for key in records)[-1]
        latest = records.get(latest_key)
        return latest if isinstance(latest, dict) else None

    @staticmethod
    def _extract_structured_blocks(text: str, tag: str) -> list[str]:
        pattern = re.compile(rf"\[{tag}\](.*?)\[/{tag}\]", re.IGNORECASE | re.DOTALL)
        return [match.group(1) for match in pattern.finditer(text)]

    @staticmethod
    def _structured_block_to_record(
        body: str,
        *,
        source: str,
        default_severity: str,
    ) -> dict[str, Any]:
        record: dict[str, Any] = {
            "source": source,
            "message": body.strip(),
            "severity": default_severity,
        }
        for raw_line in body.splitlines():
            line = raw_line.strip()
            if not line or ":" not in line:
                continue
            key, value = line.split(":", 1)
            normalized_key = key.strip().lower()
            if not normalized_key:
                continue
            record[normalized_key] = value.strip()
        if record.get("primary") is not None:
            record["primary"] = str(record["primary"]).lower() in {"yes", "true", "1"}
        record["severity"] = record.get("severity") or default_severity
        return record

    @staticmethod
    def _build_unified_restart(
        core_summary: dict[str, Any] | None,
        artifact_paths: dict[str, str] | None,
        artifact_manifest: dict[str, Any] | None,
    ) -> dict[str, Any]:
        restart = {}
        if core_summary and isinstance(core_summary.get("restart"), dict):
            restart.update(core_summary["restart"])
        if artifact_paths:
            restart.setdefault("artifact_paths", artifact_paths)
        if artifact_manifest:
            restart.setdefault("artifact_manifest", artifact_manifest)
        return restart

    @staticmethod
    def _build_field_sources(
        parse_result: BDFParseResult | None,
        core_summary: dict[str, Any] | None,
        diagnostics: dict[str, Any],
        restart: dict[str, Any],
        hdf5_scf_result: dict[str, Any] | None = None,
        hdf5_opt_result: dict[str, Any] | None = None,
        hdf5_frequency_result: dict[str, Any] | None = None,
        hdf5_tddft_result: dict[str, Any] | None = None,
    ) -> dict[str, str]:
        sources = {}
        if core_summary and core_summary.get("available"):
            sources["run_status"] = "hdf5"
            if core_summary.get("diagnostics"):
                sources["diagnostics.primary_failure"] = "hdf5"
        elif parse_result:
            sources["run_status"] = "output"
        primary = diagnostics.get("primary_failure") if isinstance(diagnostics, dict) else None
        if isinstance(primary, dict) and primary.get("source"):
            sources.setdefault("diagnostics.primary_failure", str(primary["source"]))
        warning_sources = {
            str(warning.get("source"))
            for warning in diagnostics.get("warnings", [])
            if isinstance(warning, dict) and warning.get("source")
        }
        if warning_sources:
            sources["diagnostics.warnings"] = (
                next(iter(warning_sources)) if len(warning_sources) == 1 else "mixed"
            )
        if parse_result:
            if parse_result.energies.total_energy is not None:
                sources["results.energies.total_energy"] = "output"
            if parse_result.energies.scf_energy is not None:
                sources["results.energies.scf_energy"] = "output"
            if parse_result.scf:
                sources["results.scf.converged"] = "output"
            if parse_result.geometry.atoms:
                sources["results.geometry.final"] = "output"
            if parse_result.optimization.n_steps > 0:
                sources["results.optimization.converged"] = "output"
            if parse_result.frequencies.frequencies:
                sources["results.frequency.frequencies"] = "output"
            if parse_result.tddft_blocks:
                sources["results.tddft.states"] = "output"
        if hdf5_scf_result:
            if hdf5_scf_result.get("total_energy") is not None:
                sources["results.energies.total_energy"] = "hdf5"
            if hdf5_scf_result.get("scf_energy") is not None:
                sources["results.energies.scf_energy"] = "hdf5"
            if hdf5_scf_result.get("converged") is not None:
                sources["results.scf.converged"] = "hdf5"
            if hdf5_scf_result.get("n_iterations") is not None:
                sources["results.scf.n_iterations"] = "hdf5"
            if hdf5_scf_result.get("contexts"):
                sources["results.scf.contexts"] = "hdf5"
        if hdf5_opt_result:
            geometry = hdf5_opt_result.get("geometry") or {}
            optimization = hdf5_opt_result.get("optimization") or {}
            if isinstance(geometry, dict):
                if geometry.get("current"):
                    source = str(geometry["current"].get("source") or "hdf5")
                    sources["results.geometry.current"] = source
                if geometry.get("final"):
                    sources["results.geometry.final"] = "hdf5"
            if isinstance(optimization, dict):
                if optimization.get("converged") is not None:
                    sources["results.optimization.converged"] = "hdf5"
                if optimization.get("n_steps") is not None:
                    sources["results.optimization.n_steps"] = "hdf5"
        if hdf5_frequency_result:
            if hdf5_frequency_result.get("frequencies_cm1") is not None:
                sources["results.frequency.frequencies"] = "hdf5"
            if hdf5_frequency_result.get("imaginary_count") is not None:
                sources["quality.n_imaginary_frequencies"] = "hdf5"
        if hdf5_tddft_result:
            if hdf5_tddft_result.get("states"):
                sources["results.tddft.states"] = "hdf5"
            if hdf5_tddft_result.get("n_roots_found") is not None:
                sources["results.tddft.n_roots_found"] = "hdf5"
        if restart:
            if core_summary and core_summary.get("restart"):
                sources["restart.assets"] = "hdf5"
            else:
                sources["restart.assets"] = "assistant_manifest"
        return sources

    @staticmethod
    def _build_raw_refs(
        out_path: str | Path | None,
        out_tmp_path: str | Path | None,
        hdf5_path: str | Path | None,
    ) -> dict[str, Any]:
        def ref(path: str | Path | None) -> dict[str, Any]:
            if path is None:
                return {"path": None, "exists": False}
            p = Path(path)
            return {
                "path": str(p),
                "exists": p.exists(),
                "size": p.stat().st_size if p.exists() else None,
            }

        return {
            "out": ref(out_path),
            "out_tmp": ref(out_tmp_path),
            "hdf5": ref(hdf5_path),
        }

    @staticmethod
    def _build_consistency_warnings(
        *,
        hdf5_run_status: UnifiedRunStatus | None,
        output_run_status: UnifiedRunStatus | None,
        parse_result: BDFParseResult | None,
        hdf5_scf_result: dict[str, Any] | None = None,
        hdf5_frequency_result: dict[str, Any] | None = None,
        hdf5_tddft_result: dict[str, Any] | None = None,
    ) -> list[ConsistencyWarning]:
        warnings = []
        if (
            hdf5_run_status
            and output_run_status
            and hdf5_run_status != output_run_status
        ):
            warnings.append(
                ConsistencyWarning(
                    field="run_status",
                    hdf5_value=hdf5_run_status.value,
                    output_value=output_run_status.value,
                    severity="warning",
                    message="HDF5 run status and output-derived status disagree.",
                )
            )
        if parse_result and parse_result.scf.final_energy is not None:
            total = parse_result.energies.total_energy
            scf = parse_result.scf.final_energy
            if total is not None and abs(total - scf) > 1e-8:
                warnings.append(
                    ConsistencyWarning(
                        field="results.energies.scf_energy",
                        hdf5_value=None,
                        output_value=scf,
                        tolerance=1e-8,
                        severity="info",
                        message="Output total energy and SCF final energy differ.",
                    )
                )
        if parse_result and hdf5_scf_result:
            output_scf = parse_result.energies.scf_energy or parse_result.scf.final_energy
            hdf5_scf = hdf5_scf_result.get("scf_energy")
            if output_scf is not None and hdf5_scf is not None and abs(output_scf - hdf5_scf) > 1e-8:
                warnings.append(
                    ConsistencyWarning(
                        field="results.energies.scf_energy",
                        hdf5_value=hdf5_scf,
                        output_value=output_scf,
                        tolerance=1e-8,
                        severity="warning",
                        message="HDF5 SCF energy and output-derived SCF energy disagree.",
                    )
                )
        if parse_result and hdf5_tddft_result:
            warnings.extend(
                BDFOutputParser._build_tddft_consistency_warnings(
                    parse_result,
                    hdf5_tddft_result,
                )
            )
        if parse_result and hdf5_frequency_result:
            warnings.extend(
                BDFOutputParser._build_frequency_consistency_warnings(
                    parse_result,
                    hdf5_frequency_result,
                )
            )
        return warnings

    @staticmethod
    def _build_frequency_consistency_warnings(
        parse_result: BDFParseResult,
        hdf5_frequency_result: dict[str, Any],
    ) -> list[ConsistencyWarning]:
        warnings: list[ConsistencyWarning] = []
        output_freqs = parse_result.frequencies.frequencies
        hdf5_freqs = hdf5_frequency_result.get("frequencies_cm1") or []
        if not output_freqs or not hdf5_freqs:
            return warnings

        if len(output_freqs) != len(hdf5_freqs):
            warnings.append(
                ConsistencyWarning(
                    field="results.frequency.frequencies",
                    hdf5_value=len(hdf5_freqs),
                    output_value=len(output_freqs),
                    severity="warning",
                    message="HDF5 frequency count and output-derived frequency count disagree.",
                )
            )

        for idx, (output_freq, hdf5_freq) in enumerate(zip(output_freqs, hdf5_freqs), start=1):
            if abs(float(hdf5_freq) - output_freq) > 1e-3:
                warnings.append(
                    ConsistencyWarning(
                        field=f"results.frequency.frequencies[{idx}]",
                        hdf5_value=float(hdf5_freq),
                        output_value=output_freq,
                        tolerance=1e-3,
                        severity="warning",
                        message="HDF5 frequency and output-derived frequency disagree.",
                    )
                )
                break

        output_imaginary = parse_result.frequencies.n_imaginary
        hdf5_imaginary = hdf5_frequency_result.get("imaginary_count")
        if hdf5_imaginary is not None and int(hdf5_imaginary) != output_imaginary:
            warnings.append(
                ConsistencyWarning(
                    field="quality.n_imaginary_frequencies",
                    hdf5_value=int(hdf5_imaginary),
                    output_value=output_imaginary,
                    severity="warning",
                    message="HDF5 imaginary-frequency count and output-derived count disagree.",
                )
            )

        return warnings

    @staticmethod
    def _build_tddft_consistency_warnings(
        parse_result: BDFParseResult,
        hdf5_tddft_result: dict[str, Any],
    ) -> list[ConsistencyWarning]:
        warnings: list[ConsistencyWarning] = []
        output_states = parse_result.excited_states
        hdf5_states = hdf5_tddft_result.get("states") or []
        if not output_states or not hdf5_states:
            return warnings

        if len(output_states) != len(hdf5_states):
            warnings.append(
                ConsistencyWarning(
                    field="results.tddft.states",
                    hdf5_value=len(hdf5_states),
                    output_value=len(output_states),
                    severity="warning",
                    message="HDF5 TDDFT root count and output-derived root count disagree.",
                )
            )

        for idx, (output_state, hdf5_state) in enumerate(zip(output_states, hdf5_states), start=1):
            hdf5_energy = hdf5_state.get("energy_ev") if isinstance(hdf5_state, dict) else None
            output_energy = output_state.energy_ev
            if hdf5_energy is not None and abs(float(hdf5_energy) - output_energy) > 1e-4:
                warnings.append(
                    ConsistencyWarning(
                        field=f"results.tddft.states[{idx}].energy_ev",
                        hdf5_value=float(hdf5_energy),
                        output_value=output_energy,
                        tolerance=1e-4,
                        severity="warning",
                        message="HDF5 TDDFT root energy and output-derived energy disagree.",
                    )
                )
                break

            hdf5_osc = hdf5_state.get("oscillator_strength") if isinstance(hdf5_state, dict) else None
            output_osc = output_state.oscillator_strength
            if hdf5_osc is not None and abs(float(hdf5_osc) - output_osc) > 1e-5:
                warnings.append(
                    ConsistencyWarning(
                        field=f"results.tddft.states[{idx}].oscillator_strength",
                        hdf5_value=float(hdf5_osc),
                        output_value=output_osc,
                        tolerance=1e-5,
                        severity="warning",
                        message="HDF5 TDDFT oscillator strength and output-derived value disagree.",
                    )
                )
                break

        return warnings

    @staticmethod
    def _extract_hdf5_scf_result(core_summary: dict[str, Any] | None) -> dict[str, Any] | None:
        if not core_summary or not core_summary.get("available"):
            return None
        hdf5_results = core_summary.get("results") or {}
        if not isinstance(hdf5_results, dict):
            return None

        energy = hdf5_results.get("energy") or {}
        scf = hdf5_results.get("scf") or {}
        contexts = hdf5_results.get("contexts") or {}
        if not energy and not scf and not contexts:
            return None

        result: dict[str, Any] = {}
        if isinstance(energy, dict) and energy.get("total_energy_hartree") is not None:
            result["total_energy"] = energy.get("total_energy_hartree")
        if isinstance(scf, dict):
            if scf.get("scf_energy_hartree") is not None:
                result["scf_energy"] = scf.get("scf_energy_hartree")
            if scf.get("converged") is not None:
                result["converged"] = scf.get("converged")
            if scf.get("n_iterations") is not None:
                result["n_iterations"] = scf.get("n_iterations")
            if scf:
                result["latest"] = {"energy": energy, "scf": scf}
        if isinstance(contexts, dict) and contexts:
            result["contexts"] = contexts

        return result or None

    @staticmethod
    def _extract_hdf5_opt_result(core_summary: dict[str, Any] | None) -> dict[str, Any] | None:
        if not core_summary or not core_summary.get("available"):
            return None
        hdf5_results = core_summary.get("results") or {}
        if not isinstance(hdf5_results, dict):
            return None

        geometry = hdf5_results.get("geometry") or {}
        optimization = hdf5_results.get("optimization") or {}
        result: dict[str, Any] = {}
        if isinstance(geometry, dict) and geometry:
            result["geometry"] = geometry
        if isinstance(optimization, dict) and optimization:
            result["optimization"] = optimization
        return result or None

    @staticmethod
    def _extract_hdf5_frequency_result(core_summary: dict[str, Any] | None) -> dict[str, Any] | None:
        if not core_summary or not core_summary.get("available"):
            return None
        hdf5_results = core_summary.get("results") or {}
        if not isinstance(hdf5_results, dict):
            return None
        frequency = hdf5_results.get("frequency") or {}
        return frequency if isinstance(frequency, dict) and frequency else None

    @staticmethod
    def _extract_hdf5_tddft_result(core_summary: dict[str, Any] | None) -> dict[str, Any] | None:
        if not core_summary or not core_summary.get("available"):
            return None
        hdf5_results = core_summary.get("results") or {}
        if not isinstance(hdf5_results, dict):
            return None
        tddft = hdf5_results.get("tddft") or {}
        return tddft if isinstance(tddft, dict) and tddft else None

    @staticmethod
    def _build_quality(
        parse_result: BDFParseResult | None,
        diagnostics: dict[str, Any],
        consistency_warnings: list[ConsistencyWarning],
        hdf5_frequency_result: dict[str, Any] | None = None,
        hdf5_tddft_result: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        quality = {
            "warnings_count": len(diagnostics.get("warnings") or []),
            "consistency_warnings_count": len(consistency_warnings),
            # 治理路径①：mirror-write 失败计数（0=HDF5-first 未静默退化）
            "mirror_write_failures": len(diagnostics.get("mirror_write") or []),
        }
        if parse_result:
            quality["n_imaginary_frequencies"] = parse_result.frequencies.n_imaginary
            quality["frequency_stable"] = parse_result.frequencies.is_stable
        if hdf5_frequency_result:
            if hdf5_frequency_result.get("imaginary_count") is not None:
                quality["n_imaginary_frequencies"] = int(hdf5_frequency_result["imaginary_count"])
                quality["frequency_stable"] = quality["n_imaginary_frequencies"] == 0
            if hdf5_frequency_result.get("n_modes") is not None:
                quality["frequency_n_modes"] = int(hdf5_frequency_result["n_modes"])
        if hdf5_tddft_result:
            imaginary = hdf5_tddft_result.get("imaginary_complex_count") or 0
            negative = hdf5_tddft_result.get("negative_excitation_count") or 0
            quality["tddft_imaginary_complex_count"] = int(imaginary)
            quality["tddft_negative_excitation_count"] = int(negative)
            quality["tddft_unstable_reference"] = int(imaginary) > 0 or int(negative) > 0
        return quality

    # =========================================================================
    # Task type detection
    # =========================================================================

    def _detect_task_type(self, content: str) -> TaskType:
        has_opt = bool(P.TASK_TYPE_OPT.search(content))
        has_freq = bool(P.TASK_TYPE_FREQ.search(content))
        has_tddft = bool(P.TASK_TYPE_TDDFT.search(content))

        if has_opt and has_freq:
            return TaskType.OPT_FREQ
        if has_tddft:
            return TaskType.TDDFT
        if has_opt:
            return TaskType.GEOMETRY_OPT
        if has_freq:
            return TaskType.FREQUENCY
        return TaskType.SINGLE_POINT

    # =========================================================================
    # Energy
    # =========================================================================

    def _extract_energies(self, content: str, task_type: TaskType) -> EnergyData:
        # 优化任务取最后出现的能量（最终几何），否则取第一个
        if task_type == TaskType.GEOMETRY_OPT:
            total = self._find_last_match(content, P.ENERGY_TOTAL)
        else:
            total = self._find_first_match(content, P.ENERGY_TOTAL)

        electronic = self._match_float(content, P.ENERGY_ELECTRONIC)
        nuclear = self._match_float(content, P.ENERGY_NUCLEAR_REPULSION)
        exchange = self._match_float(content, P.ENERGY_EXCHANGE)
        correlation = self._match_float(content, P.ENERGY_CORRELATION)
        mp2 = self._match_float(content, P.ENERGY_MP2)
        kinetic = self._match_float(content, P.ENERGY_KINETIC)
        potential = self._match_float(content, P.ENERGY_POTENTIAL)
        scf = self._extract_scf_energy(content, task_type)

        return EnergyData(
            total_energy=total,
            scf_energy=scf,
            electronic_energy=electronic,
            nuclear_repulsion=nuclear,
            exchange=exchange,
            correlation=correlation,
            mp2_energy=mp2,
            kinetic_energy=kinetic,
            potential_energy=potential,
        )

    # =========================================================================
    # Geometry
    # =========================================================================

    def _extract_geometry(self, content: str) -> GeometryData:
        atoms = self._extract_atoms(content)
        charge = self._match_float(content, P.CHARGE)
        mult_m = P.MULTIPLICITY.search(content)
        multiplicity = int(mult_m.group(1)) if mult_m else None
        pg = self._match_str(content, P.POINT_GROUP)

        return GeometryData(
            atoms=atoms,
            charge=charge,
            multiplicity=multiplicity,
            point_group=pg,
        )

    def _select_bohr_section(
        self, content: str, matches: list[re.Match[str]]
    ) -> str:
        """在多个 Cartcoord(Bohr) 块中选取“最后一次真实计算输出的几何”。

        真算例（WP2_H5_REPORT.md）实证同一输出里并存三种同头块：

        - punch 读回块：块头前数行有 "Read molecular geometry from punch
          file" 锚点，内容是 bdfopt/grad 写入 punch 的最新计算几何
          （与 run.optgeom / HDF5 legacy optgeom current 同源）；
        - 对称化打印块：xuanyuan 标准取向处理后的几何打印（可为 rotated
          坐标，非持久化几何）；
        - 模块输入回显块：块头前数行是模块边界横幅 ``|****…****|``，
          内容是下一步模块的输入快照 —— 语义缺陷根源（旧逻辑取末块
          会落入此块）。

        选取优先级：最后一个 punch 读回块 > 最后一个非回显块 >
        末块（无任何结构锚点时的旧行为回退，覆盖纯合成样本）。
        判别只用块头上下文的结构锚点，不用“位置第几”启发式。
        """
        punch_reads: list[re.Match[str]] = []
        computed: list[re.Match[str]] = []
        for match in matches:
            prefix = content[: match.start()].splitlines()
            context = prefix[-P.BOHR_CONTEXT_LINES :] if prefix else []
            if any(P.BOHR_PUNCH_MARKER.search(line) for line in context):
                punch_reads.append(match)
            elif not any(
                P.BOHR_MODULE_BANNER.search(line) for line in context
            ):
                computed.append(match)
        for candidates in (punch_reads, computed):
            if candidates:
                return candidates[-1].group(0)
        return matches[-1].group(0)

    def _extract_atoms(self, content: str) -> list[Atom]:
        # 策略 0: 取最后一个 Angstrom 坐标块（优化最终结构）
        angstrom_matches = list(P.GEOMETRY_ANGSTROM_HEADER.finditer(content))
        if angstrom_matches:
            # 从最后一个 header 之后提取，直到遇到下一个非坐标 section
            start = angstrom_matches[-1].end()
            tail = content[start:start + 100000]  # 足够容纳大分子坐标
            atoms = self._parse_coord_lines(tail, "angstrom")
            if atoms:
                return atoms

        # 策略 1: Bohr (Cartcoord) — BDF 输出格式: elem, x, y, z[, charge]
        # 块选取语义: 最后一次真实计算输出的几何（punch 读回块优先，
        # 排除下步模块的输入回显块），详见 _select_bohr_section。
        bohr_matches = list(P.GEOMETRY_BOHR.finditer(content))
        if bohr_matches:
            section = self._select_bohr_section(content, bohr_matches)
            atoms = self._parse_coord_lines(section, "bohr", charge_last=True)
            if atoms:
                return atoms

        # 策略 2: Final/Optimized geometry
        final_m = P.GEOMETRY_FINAL.search(content)
        if final_m:
            atoms = self._parse_coord_lines(final_m.group(0), "bohr")
            if atoms:
                return atoms

        # 策略 3: Geometry ... End geometry
        input_m = P.GEOMETRY_INPUT_BLOCK.search(content)
        if input_m:
            atoms = self._parse_coord_lines(input_m.group(1), "bohr")
            if atoms:
                return atoms

        return []

    def _parse_coord_lines(self, section: str, units: str,
                           charge_last: bool = False) -> list[Atom]:
        """从文本区段中解析原子坐标行。

        charge_last: BDF 输出 Bohr 格式 (elem, x, y, z, charge)
                     未设置时按 BDFEasyInput 格式 (elem, charge, x, y, z)
        """
        atoms = []
        skip_words = {
            "molecular", "cartesian", "coordinates", "angstrom", "bohr",
            "atom", "cartcoord", "charge", "basis", "optimized", "final",
            "converged", "geometry", "end", "no.", "frequencies", "results",
            "reduced", "masses", "force", "constants", "ir", "intensities",
            "irreps", "normal",
        }

        def _is_skip(elem: str) -> bool:
            if not elem or elem[0].isdigit():
                return True
            return elem.lower() in skip_words

        # 带电荷列的格式 (elem + 4 values)
        for m in P.COORD_LINE_WITH_CHARGE.finditer(section):
            elem = m.group(1).strip()
            if _is_skip(elem):
                continue
            try:
                if m.group(5) is not None:
                    if charge_last:
                        # BDF 输出: elem, x, y, z, charge → 取 2,3,4
                        atoms.append(Atom(
                            element=elem,
                            x=float(m.group(2)),
                            y=float(m.group(3)),
                            z=float(m.group(4)),
                            units=units,
                        ))
                    else:
                        # BDFEasyInput 格式: elem, charge, x, y, z → 取 3,4,5
                        atoms.append(Atom(
                            element=elem,
                            x=float(m.group(3)),
                            y=float(m.group(4)),
                            z=float(m.group(5)),
                            units=units,
                        ))
                else:
                    # 标准格式: elem, x, y, z
                    atoms.append(Atom(
                        element=elem,
                        x=float(m.group(2)),
                        y=float(m.group(3)),
                        z=float(m.group(4)),
                        units=units,
                    ))
            except ValueError:
                continue

        if atoms:
            return atoms

        # 回退: BDF 编号格式 "1  O  0.0  0.0  0.0"
        for m in P.COORD_LINE_NUMBERED.finditer(section):
            elem = m.group(1).strip()
            if _is_skip(elem):
                continue
            try:
                atoms.append(Atom(
                    element=elem,
                    x=float(m.group(2)),
                    y=float(m.group(3)),
                    z=float(m.group(4)),
                    units=units,
                ))
            except ValueError:
                continue

        if atoms:
            return atoms

        # 最后回退: "O  0.0  0.0  0.0"
        for m in P.COORD_LINE.finditer(section):
            elem = m.group(1).strip()
            if _is_skip(elem):
                continue
            try:
                atoms.append(Atom(
                    element=elem,
                    x=float(m.group(2)),
                    y=float(m.group(3)),
                    z=float(m.group(4)),
                    units=units,
                ))
            except ValueError:
                continue

        return atoms

    # =========================================================================
    # Frequency
    # =========================================================================

    def _extract_frequencies(self, content: str) -> FrequencyData:
        frequencies: list[float] = []
        ir_intensities: list[float] = []
        reduced_masses: list[float] = []
        force_constants: list[float] = []
        irreps: list[str] = []

        # 优先从 vibrations 区段提取
        vib_m = P.VIB_SECTION.search(content)
        section = vib_m.group(0) if vib_m else content

        frequencies = self._extract_number_lines(section, P.FREQUENCY_LINE)
        ir_intensities = self._extract_number_lines(section, P.IR_INTENSITY_LINE)
        reduced_masses = self._extract_number_lines(section, P.REDUCED_MASS_LINE)
        force_constants = self._extract_number_lines(section, P.FORCE_CONSTANT_LINE)
        irreps = self._extract_string_lines(section, P.IRREP_LINE)

        # 平动/转动频率
        tr_m = P.TRANS_ROT_SECTION.search(content)
        translations_rotations = []
        if tr_m:
            translations_rotations = self._extract_number_lines(tr_m.group(0), P.FREQUENCY_LINE)

        # 热力学 ("=" 风格优先，UniMoVib ":" 风格兜底)
        zpe = self._match_float(content, P.ZERO_POINT_ENERGY)
        if zpe is None:
            zpe = self._match_float(content, P.UNIMOVIB_ZPE)
        thermal = self._match_float(content, P.THERMAL_CORRECTION)
        if thermal is None:
            thermal = self._match_float(content, P.UNIMOVIB_THERMAL_ENERGY)
        entropy = self._match_float(content, P.ENTROPY)
        enthalpy = self._match_float(content, P.ENTHALPY)
        if enthalpy is None:
            enthalpy = self._match_float(content, P.UNIMOVIB_THERMAL_ENTHALPY)
        gibbs = self._match_float(content, P.GIBBS_FREE_ENERGY)
        if gibbs is None:
            gibbs = self._match_float(content, P.UNIMOVIB_THERMAL_GIBBS)

        # 频率校准因子 (UniMoVib)
        scale_factor = self._match_float(content, P.FREQ_SCALE_FACTOR)
        scale_tol = self._match_float(content, P.FREQ_SCALE_TOLERANCE)

        return FrequencyData(
            frequencies=frequencies,
            ir_intensities=ir_intensities,
            reduced_masses=reduced_masses,
            force_constants=force_constants,
            irreps=irreps,
            translations_rotations=translations_rotations,
            zero_point_energy=zpe,
            thermal_correction=thermal,
            entropy=entropy,
            enthalpy=enthalpy,
            gibbs_free_energy=gibbs,
            frequency_scale_factor=scale_factor,
            scaling_tolerance_cm1=scale_tol,
        )

    # =========================================================================
    # Thermochemistry
    # =========================================================================

    def _extract_thermochemistry(self, content: str) -> ThermochemistryData:
        ezpe = self._match_float(content, P.THERMO_E_ZPE)
        ethermal = self._match_float(content, P.THERMO_E_THERMAL)
        eenthalpy = self._match_float(content, P.THERMO_E_ENTHALPY)
        egibbs = self._match_float(content, P.THERMO_E_GIBBS)

        # UniMoVib "Thermal Contributions to Energies" 区段 (":" 风格) 兜底
        uni = parse_thermo_calibration(content)
        if ezpe is None:
            ezpe = uni.electronic_plus_zpe
        if ethermal is None:
            ethermal = uni.electronic_plus_thermal
        if eenthalpy is None:
            eenthalpy = uni.electronic_plus_enthalpy
        if egibbs is None:
            egibbs = uni.electronic_plus_gibbs

        if all(v is None for v in (ezpe, ethermal, eenthalpy, egibbs)) and \
                not has_calibration(uni):
            return ThermochemistryData()

        return ThermochemistryData(
            temperature=uni.temperature,
            pressure=uni.pressure,
            electronic_plus_zpe=ezpe,
            electronic_plus_thermal=ethermal,
            electronic_plus_enthalpy=eenthalpy,
            electronic_plus_gibbs=egibbs,
            zero_point_energy=uni.zero_point_energy,
            thermal_correction_energy=uni.thermal_correction_energy,
            thermal_correction_enthalpy=uni.thermal_correction_enthalpy,
            thermal_correction_gibbs=uni.thermal_correction_gibbs,
            molecular_mass_amu=uni.molecular_mass_amu,
            degeneracy=uni.degeneracy,
            rotational_symmetry_number=uni.rotational_symmetry_number,
        )

    # =========================================================================
    # TDDFT
    # =========================================================================

    def _extract_tddft(self, content: str) -> list[TDDFTBlock]:
        module_matches = list(P.TDDFT_MODULE_START.finditer(content))
        if not module_matches:
            return self._extract_tddft_section(content)

        blocks: list[TDDFTBlock] = []
        for position, match in enumerate(module_matches):
            end = module_matches[position + 1].start() if position + 1 < len(module_matches) else len(content)
            module_content = content[match.start():end]
            header = self._read_tddft_module_header(content, match.start(), module_content)
            module_blocks = self._extract_tddft_section(
                module_content, content.count("\n", 0, match.start()),
                module_isf=header.get("isf"),
                module_nfiles=header.get("nfiles"),
                module_isoc=header.get("isoc"),
            )
            for block in module_blocks:
                if block.spectrum_type == "soc_si":
                    if block.nfiles is None and header.get("nfiles") is not None:
                        block.nfiles = header["nfiles"]
                    if block.isoc is None and header.get("isoc") is not None:
                        block.isoc = header["isoc"]
            blocks.extend(module_blocks)
        self._sort_tddft_blocks([block for block in blocks if block.spectrum_type == "spin_free"])
        return blocks

    @staticmethod
    def _read_tddft_module_header(content: str, module_start: int, module_content: str) -> dict[str, Optional[int]]:
        """读取单个 'Start running module tddft' 模块的 $TDDFT 头部值。

        优先级：模块切片内带 '=' 的打印（[method] 的 "isf= 0"、
        "Open: tdinfo1 ... isf= 0 itda= 0"）> 模块启动前紧邻的
        $tddft 输入回显（"isf" 换行 "1" 的 keyword/value 形态）。
        注意不能像旧逻辑那样在整块切片里取 *最后一个* isf 匹配——
        那会命中下一个模块的 $tddft 输入回显（isf=0 模块被误读成 1）。
        """
        header: dict[str, Optional[int]] = {"isf": None, "nfiles": None, "isoc": None}
        for key, pattern in (
            ("isf", P.TDDFT_MODULE_ISF),
            ("nfiles", P.TDDFT_MODULE_NFILES),
            ("isoc", P.TDDFT_MODULE_ISOC),
        ):
            m = pattern.search(module_content)
            if m:
                header[key] = int(m.group(1))
        if all(v is not None for v in header.values()):
            return header

        # 兜底：模块启动前 ~40 行内的最后一个 $tddft...$end 输入回显段
        window_start = max(0, module_start - 4000)
        window = content[window_start:module_start]
        segments = list(re.finditer(r'\$tddft\b(.*?)\$end', window, re.DOTALL | re.IGNORECASE))
        if segments:
            segment = segments[-1]
            if window.count("\n", segment.end()) <= 60:
                for line in segment.group(1).splitlines():
                    token = line.strip().lower()
                    nxt = None
                    if token in header and header[token] is None:
                        idx = segment.group(1).splitlines().index(line)
                        follow = segment.group(1).splitlines()
                        if idx + 1 < len(follow):
                            try:
                                nxt = int(follow[idx + 1].strip())
                            except ValueError:
                                nxt = None
                        if nxt is not None:
                            header[token] = nxt
        return header

    def _extract_tddft_section(
        self,
        content: str,
        line_offset: int = 0,
        module_isf: Optional[int] = None,
        module_nfiles: Optional[int] = None,
        module_isoc: Optional[int] = None,
    ) -> list[TDDFTBlock]:
        soc_section = P.TDDFT_SOC_SECTION.search(content)
        if soc_section:
            states = self._parse_tddft_soc_format(content, line_offset)
            soc_me = self._parse_tddft_socme(content, line_offset)
            if states or soc_me.pairs:
                return [TDDFTBlock(
                    spectrum_type="soc_si",
                    states=states,
                    isoc=module_isoc,
                    nfiles=module_nfiles,
                    soc_me_pairs=soc_me.pairs,
                    soc_me_sf_states=soc_me.sf_states,
                    soc_me_sf_pairs=soc_me.sf_pairs,
                )]
            return []

        # isoc=3（只出 [tddft_soc_matsoc] 矩阵元、不做 SOC-SI 对角化）：
        # 无 "List of SOC-SI results" 表，但矩阵元表本身要成块输出。
        soc_me_only = self._parse_tddft_socme(content, line_offset)
        if soc_me_only.pairs:
            return [TDDFTBlock(
                spectrum_type="soc_si",
                states=[],
                isoc=module_isoc,
                nfiles=module_nfiles,
                soc_me_pairs=soc_me_only.pairs,
                soc_me_sf_states=soc_me_only.sf_states,
                soc_me_sf_pairs=soc_me_only.sf_pairs,
            )]

        # 详细格式优先: "No. 1 w= ... a.u. f= ... Ova= ..."
        detail_states = self._parse_tddft_detail_format(content, line_offset)
        if detail_states:
            self._sort_and_label(detail_states)
            isf = module_isf if module_isf is not None else \
                self._find_int_before(content, len(content), P.TDDFT_ISF)
            return [TDDFTBlock(
                isf=isf,
                ialda=self._find_int_before(content, len(content), P.TDDFT_IALDA),
                itda=self._find_int_before(content, len(content), P.TDDFT_ITDA),
                states=detail_states,
            )]

        # 备选格式: "No.  1   w=  9.8445 eV ... f=  0.0906"
        alt_states = self._parse_tddft_alt_format(content, line_offset)
        if alt_states:
            self._sort_and_label(alt_states)
            return [TDDFTBlock(states=alt_states)]

        spin_matches = list(P.TDDFT_SPIN_CHANGE.finditer(content))
        if not spin_matches:
            # fallback: 检查是否有 TDDFT header
            if P.TDDFT_HEADER.search(content):
                states = self._parse_excited_states_block(content, line_offset)
                if states:
                    self._sort_and_label(states)
                    return [TDDFTBlock(states=states)]
            return []

        blocks: list[TDDFTBlock] = []
        for idx, match in enumerate(spin_matches):
            start = match.start()
            end = spin_matches[idx + 1].start() if idx + 1 < len(spin_matches) else len(content)
            block = content[start:end]

            # 提取 isf：优先取当前 Spin-change 标记行自身的 "isf= N"（BDF 真实
            # 打印形态），否则在标记前回溯最近一次 isf（兼容 isf 独立成行的
            # 打印形态），最后退回模块级 isf。注意不能在整个块内向前搜——
            # 会命中下一个 block 的 isf 头部。
            line_end = content.find("\n", start)
            marker_line = content[start:line_end] if line_end != -1 else content[start:]
            in_block_isf = P.TDDFT_ISF.search(marker_line)
            if in_block_isf:
                try:
                    isf = int(in_block_isf.group(1))
                except ValueError:
                    isf = None
            else:
                isf = self._find_int_before(content, start, P.TDDFT_ISF)
            if isf is None:
                isf = module_isf
            ialda = self._find_int_before(content, start, P.TDDFT_IALDA)
            itda = self._find_int_before(content, start, P.TDDFT_ITDA)

            states = self._parse_excited_states_block(block, line_offset + content.count("\n", 0, start))
            blocks.append(TDDFTBlock(
                isf=isf,
                ialda=ialda,
                itda=itda,
                states=states,
            ))

        # 跨 block 全局排序
        self._sort_tddft_blocks(blocks)
        return blocks

    @staticmethod
    def _sort_and_label(states: list[ExcitedState]) -> None:
        """按能量升序排列激发态，分配 S1/S2/T1/T2 标签。

        如果状态没有 isf 信息（单块单重态），默认全部标 S。
        """
        states.sort(key=lambda s: s.energy_ev)
        for i, s in enumerate(states):
            # 无 isf 的默认标 S（单重态）
            s.index = i + 1
            s.label = f"S{i + 1}"

    @staticmethod
    def _sort_tddft_blocks(blocks: list[TDDFTBlock]) -> None:
        """跨 TDDFT block 全局排序：按 isf 分组，每组内按能量排序并标 S1/S2/T1/T2。"""
        # 收集所有 (isf, state) 对
        pairs: list[tuple[Optional[int], ExcitedState]] = []
        for block in blocks:
            for s in block.states:
                pairs.append((block.isf, s))

        # 按 isf 分组，每组内按能量升序
        singlets = [(i, s) for i, s in pairs if i in (0, None)]
        triplets = [(i, s) for i, s in pairs if i == 1]

        singlets.sort(key=lambda x: x[1].energy_ev)
        triplets.sort(key=lambda x: x[1].energy_ev)

        # 分配全局标签
        for idx, (_, s) in enumerate(singlets):
            s.label = f"S{idx + 1}"
        for idx, (_, s) in enumerate(triplets):
            s.label = f"T{idx + 1}"

        # 更新 block 内排序
        for block in blocks:
            block.states.sort(key=lambda s: s.energy_ev)

    def _parse_excited_states_block(self, block: str, line_offset: int = 0) -> list[ExcitedState]:
        """解析单个 TDDFT 块中的激发态表"""
        states: list[ExcitedState] = []
        header_m = P.TDDFT_HEADER.search(block)
        if not header_m:
            # 尝试备选格式: "No.  1   w=  9.8445 eV  ...  f=  0.0906"
            states = self._parse_tddft_alt_format(block, line_offset)
            return states

        lines = block[header_m.end():].splitlines()
        started = False
        first_line = line_offset + block.count("\n", 0, header_m.end()) + 1
        for line_number, line in enumerate(lines, start=first_line):
            if not line.strip() or line.strip().startswith('***'):
                if started:
                    break
                continue
            started = True
            parts = line.split()
            if len(parts) < 8:
                continue
            try:
                idx = int(parts[0])
                # BDF header: No. Pair ExSym ExEnergies Wavelengths f dS2 Dominant
                # parts: [idx, sym1, n1, sym2, energy_ev, "eV", wavelength_nm, "nm", f, dS2, ...]
                symmetry = parts[3]  # ExSym label (e.g. "A1")
                energy_ev = float(parts[4])
                wavelength_nm = float(parts[6])
                osc = float(parts[8]) if len(parts) > 8 and parts[8] != "-" else None
                d_s2 = float(parts[9]) if len(parts) > 9 else None
                dominant = " ".join(parts[10:]).strip() if len(parts) > 10 else None
                state = ExcitedState(
                    index=idx,
                    symmetry=symmetry,
                    energy_ev=energy_ev,
                    wavelength_nm=wavelength_nm,
                    oscillator_strength=osc,
                    delta_s2=d_s2,
                    dominant_transition=dominant or None,
                )
                self._set_excited_state_sources(
                    state, line, line_number, "List of excitations", "TDDFT_HEADER: ExEnergies/eV, f",
                )
                states.append(state)
            except (ValueError, IndexError):
                continue

        return states

    @staticmethod
    def _parse_tddft_detail_format(content: str, line_offset: int = 0) -> list[ExcitedState]:
        """详细 TDDFT 格式: 'No. 1 w= ... a.u. f= ... Ova= ...' + CV lines."""
        from .models import CVTransition
        lines = content.splitlines()
        states: list[ExcitedState] = []
        current_state: Optional[ExcitedState] = None

        for line_number, line in enumerate(lines, start=line_offset + 1):
            # Match detailed per-state header
            dm = P.TDDFT_DETAIL_LINE.search(line)
            if dm:
                try:
                    idx = int(dm.group(1))
                    energy_ev = float(dm.group(2).replace("D", "E").replace("d", "e"))
                    total_au = float(dm.group(3).replace("D", "E").replace("d", "e")) if dm.group(3) else None
                    oscillator_match = P.TDDFT_OSCILLATOR.search(line)
                    osc = (
                        float(oscillator_match.group(1).replace("D", "E").replace("d", "e"))
                        if oscillator_match else None
                    )
                    wl = 1239.84193 / energy_ev if energy_ev > 0 else 0.0
                    state = ExcitedState(
                        index=idx,
                        energy_ev=energy_ev,
                        wavelength_nm=round(wl, 2),
                        oscillator_strength=osc,
                        total_energy_au=total_au,
                        ova=float(dm.group(6).replace("D", "E").replace("d", "e")) if dm.group(6) else None,
                        delta_s2=float(dm.group(5).replace("D", "E").replace("d", "e")) if dm.group(5) else None,
                    )
                    BDFOutputParser._set_excited_state_sources(
                        state, line, line_number, "TDDFT per-root results", "TDDFT_DETAIL_LINE: No. <root> w= <eV> [f= <f>]",
                        has_omega=True,
                    )
                    states.append(state)
                    current_state = state
                except (ValueError, IndexError):
                    continue
                continue

            # Match CV transition line (associated with current state)
            cv_m = P.TDDFT_CV_LINE.search(line)
            if cv_m and current_state:
                try:
                    cv = CVTransition(
                        from_orbital=f"{cv_m.group(1)}({int(cv_m.group(2))})",
                        to_orbital=f"{cv_m.group(3)}({int(cv_m.group(4))})",
                        coefficient=float(cv_m.group(5)),
                        percentage=float(cv_m.group(6)),
                        ipa_ev=float(cv_m.group(7)),
                        oai=float(cv_m.group(8)) if cv_m.group(8) else None,
                    )
                    current_state.cv_transitions.append(cv)
                    # Set dominant transition from first (largest) CV
                    if not current_state.dominant_transition and cv.percentage > 10:
                        current_state.dominant_transition = (
                            f"{cv.from_orbital}->{cv.to_orbital} ({cv.percentage:.0f}%)"
                        )
                except (ValueError, IndexError):
                    continue

        return states

    @staticmethod
    def _set_excited_state_sources(
        state: ExcitedState,
        line: str,
        line_number: int,
        section: str,
        pattern: str,
        has_omega: bool = False,
    ) -> None:
        state.Te = state.energy_ev
        fields = {"Te": "eV"}
        if state.oscillator_strength is not None:
            fields["oscillator_strength"] = "dimensionless"
        if has_omega:
            state.omega = state.energy_ev
            fields["omega"] = "eV"
        for name, unit in fields.items():
            state.field_sources[name] = ExcitedStateFieldSource(
                unit=unit, section=section, line_number=line_number, pattern=pattern, raw_line=line,
                note=(
                    "Read printed eV directly; wavelength_nm uses 1239.84193 / energy_ev only when nm is absent."
                    if name == "Te" else
                    "Printed w= in eV (energy representation), not Hz or a vibrational omega_e."
                    if name == "omega" else None
                ),
            )

    @staticmethod
    def _parse_tddft_soc_format(content: str, line_offset: int = 0) -> list[ExcitedState]:
        section_match = P.TDDFT_SOC_SECTION.search(content)
        if section_match is None:
            return []
        header = P.TDDFT_SOC_HEADER.search(content, section_match.end())
        if header is None:
            return []
        detailed = {
            state.index: state
            for state in BDFOutputParser._parse_tddft_detail_format(content[:section_match.start()], line_offset)
        }
        states: list[ExcitedState] = []
        first_line = line_offset + content.count("\n", 0, header.end()) + 1
        for line_number, line in enumerate(content[header.end():].splitlines(), start=first_line):
            match = P.TDDFT_SOC_ROW.match(line)
            if match is None:
                if states:
                    break
                continue
            try:
                index = int(match.group("index"))
                energy_ev = float(match.group("energy").replace("D", "E").replace("d", "e"))
                state = detailed.get(index) or ExcitedState(
                    index=index, energy_ev=energy_ev,
                    wavelength_nm=round(1239.84193 / energy_ev, 2) if energy_ev > 0 else 0.0,
                )
                state.energy_ev = energy_ev
                state.symmetry = match.group("symmetry")
                BDFOutputParser._set_excited_state_sources(
                    state, line, line_number, "List of SOC-SI results", "TDDFT_SOC_ROW: ExEnergies/eV",
                )
                # Esf / dE 列（tddft_soc_subs.F90 / tddft_soc_closed.F90 行格式的 3f10.4）
                if match.group("esf") is not None:
                    state.soc_esf_ev = float(match.group("esf").replace("D", "E").replace("d", "e"))
                if match.group("de") is not None:
                    state.soc_de_ev = float(match.group("de").replace("D", "E").replace("d", "e"))
                # 自旋特征标签：nosym "Spin: |S+,1>"；闭壳层 labspin "|Gs>"/"|Tx>"
                spin_tag = P.TDDFT_SOC_SPIN_TAG.search(line)
                if spin_tag:
                    state.soc_spin_character = spin_tag.group("label")
                    if spin_tag.group("component") is not None:
                        state.soc_spin_component = int(spin_tag.group("component"))
                percent_tag = P.TDDFT_SOC_PERCENT_TAG.search(line)
                if percent_tag:
                    state.soc_contribution_percent = float(percent_tag.group("percent"))
                # 主导 spin-free 态对序号与空间对称性（nosym 格式 "1-th   A2"）
                pair_tag = P.TDDFT_SOC_PAIR_TAG.search(line)
                if pair_tag:
                    state.soc_sf_pair_index = int(pair_tag.group("pair"))
                    if state.symmetry is None:
                        state.symmetry = pair_tag.group("symmetry")
                if match.group("splitting") is not None and "(cm^-1)" in header.group():
                    state.soc_splitting = float(match.group("splitting").replace("D", "E").replace("d", "e"))
                    state.field_sources["soc_splitting"] = ExcitedStateFieldSource(
                        unit="cm^-1", section="List of SOC-SI results", line_number=line_number,
                        pattern="TDDFT_SOC_ROW: last (cm^-1) column", raw_line=line,
                        note="Printed (E_SOC(root) - E_SOC(lowest root)) in cm^-1; not dE=E_SOC-Esf or a SOC matrix element.",
                    )
                states.append(state)
            except (ValueError, IndexError):
                continue
        return states

    @staticmethod
    def _parse_tddft_socme(content: str, line_offset: int = 0):
        """解析 [tddft_soc_matsoc] 显式 SOC 矩阵元表。

        打印点：tddft_soc_subs.F90 ``tddft_soc_matsoc``（isoc=2 在 SOC-SI
        对角化之前、isoc=3 时为唯一产出）。返回一个轻量命名元组
        (pairs, sf_states, sf_pairs)，供 TDDFTBlock 挂载。
        """
        from .models import SOCMEElement, SOCMEPair
        from collections import namedtuple
        SocMEParse = namedtuple("SocMEParse", ["pairs", "sf_states", "sf_pairs"])

        section_match = P.TDDFT_SOCME_SECTION.search(content)
        if section_match is None:
            return SocMEParse(pairs=[], sf_states=None, sf_pairs=None)

        sf_states = None
        sf_pairs = None
        sf_states_m = P.TDDFT_SOCME_SF_STATES.search(content, section_match.end())
        if sf_states_m:
            sf_states = int(sf_states_m.group(1))
        sf_pairs_m = P.TDDFT_SOCME_SF_PAIRS.search(content, section_match.end())
        if sf_pairs_m:
            sf_pairs = int(sf_pairs_m.group(1))

        pairs: list[SOCMEPair] = []
        current: Optional[SOCMEPair] = None
        first_line = line_offset + content.count("\n", 0, section_match.end()) + 1
        for line_number, line in enumerate(content[section_match.end():].splitlines(), start=first_line):
            pair_match = P.TDDFT_SOCME_PAIR.search(line)
            if pair_match:
                current = SOCMEPair(
                    pair_index=int(pair_match.group("pair")),
                    bra_file=int(pair_match.group("bra_file")),
                    bra_irrep=int(pair_match.group("bra_irrep")),
                    bra_state=int(pair_match.group("bra_state")),
                    ket_file=int(pair_match.group("ket_file")),
                    ket_irrep=int(pair_match.group("ket_irrep")),
                    ket_state=int(pair_match.group("ket_state")),
                    dim_bra=int(pair_match.group("dim_bra")),
                    dim_ket=int(pair_match.group("dim_ket")),
                )
                pairs.append(current)
                continue
            if current is None:
                continue
            stripped = line.strip()
            if stripped.startswith('['):
                # 进入下一个区段（如 [tddft_soc_diag]）——矩阵元表结束
                current = None
                continue
            row_match = P.TDDFT_SOCME_ROW.match(line)
            if row_match:
                try:
                    current.elements.append(SOCMEElement(
                        mi=float(row_match.group("mi")),
                        mj=float(row_match.group("mj")),
                        re_au=float(row_match.group("re_au").replace("D", "E").replace("d", "e")),
                        re_cm1=float(row_match.group("re_cm1").replace("D", "E").replace("d", "e")),
                        im_au=float(row_match.group("im_au").replace("D", "E").replace("d", "e")),
                        im_cm1=float(row_match.group("im_cm1").replace("D", "E").replace("d", "e")),
                    ))
                except (ValueError, IndexError):
                    continue
        return SocMEParse(pairs=pairs, sf_states=sf_states, sf_pairs=sf_pairs)

    @staticmethod
    def _parse_tddft_alt_format(block: str, line_offset: int = 0) -> list[ExcitedState]:
        """备选 TDDFT 格式: 'No.  1   w=  9.8445 eV  ...  f=  0.0906'"""
        return BDFOutputParser._parse_tddft_detail_format(block, line_offset)

    # =========================================================================
    # Optimization
    # =========================================================================

    def _extract_optimization(self, content: str) -> OptimizationData:
        if not P.OPT_KEYWORD.search(content):
            return OptimizationData()

        converged = bool(P.OPT_CONVERGED.search(content))
        step_nums = [int(m.group(1)) for m in P.OPT_STEP.finditer(content)]
        n_steps = max(step_nums) if step_nums else 0

        energy_change = self._match_float(content, P.OPT_ENERGY_CHANGE)
        max_force = self._match_float(content, P.OPT_MAX_FORCE)
        rms_force = self._match_float(content, P.OPT_RMS_FORCE)
        max_disp = self._match_float(content, P.OPT_MAX_DISPLACEMENT)
        rms_disp = self._match_float(content, P.OPT_RMS_DISPLACEMENT)

        # 优化任务的 final_energy 取最后一个 E_tot
        final_energy = self._find_last_match(content, P.ENERGY_TOTAL)

        return OptimizationData(
            converged=converged,
            n_steps=n_steps,
            final_energy=final_energy,
            energy_change=energy_change,
            max_force=max_force,
            rms_force=rms_force,
            max_displacement=max_disp,
            rms_displacement=rms_disp,
        )

    # =========================================================================
    # SCF
    # =========================================================================

    def _extract_scf_energy(self, content: str, task_type: TaskType) -> Optional[float]:
        """Extract final SCF energy from BDF output.

        BDF simple HF/DFT energy jobs commonly print the converged SCF energy
        as ``E_tot = ...`` instead of a literal ``SCF energy = ...`` line.
        Keep explicit SCF-energy labels first, then fall back to ``E_tot``.
        """
        explicit = self._match_float(content, P.ENERGY_SCF)
        if explicit is not None:
            return explicit
        if task_type == TaskType.GEOMETRY_OPT:
            return self._find_last_match(content, [P.ENERGY_SCF_ETOT])
        return self._match_float(content, P.ENERGY_SCF_ETOT)

    def _extract_scf(self, content: str) -> SCFData:
        converged = bool(P.CONVERGENCE_NORMAL.search(content)) or \
                    bool(P.CONVERGENCE_BDF.search(content))

        # 检查 Final DeltaE/DeltaD
        delta_m = P.CONVERGENCE_FINAL_DELTA.search(content)
        if delta_m and not converged:
            try:
                de = abs(float(delta_m.group(1)))
                dd = abs(float(delta_m.group(2)))
                if de < 1e-6 and dd < 1e-4:
                    converged = True
            except ValueError:
                pass

        # SCF 迭代次数：取最后一个 diis closed
        scf_iters = list(P.SCF_ITERATION.finditer(content))
        n_iterations = int(scf_iters[-1].group(1)) if scf_iters else 0

        task_type = self._detect_task_type(content)
        final_energy = self._extract_scf_energy(content, task_type)
        diis_error = self._match_float(content, P.SCF_DIIS_ERROR)

        homo = self._match_float(content, P.HOMO_ENERGY)
        lumo = self._match_float(content, P.LUMO_ENERGY)
        gap = self._match_float(content, P.HOMO_LUMO_GAP)

        return SCFData(
            converged=converged,
            n_iterations=n_iterations,
            final_energy=final_energy,
            diis_error=diis_error,
            homo_energy=homo,
            lumo_energy=lumo,
            homo_lumo_gap=gap,
        )

    # =========================================================================
    # Warnings / Errors
    # =========================================================================

    def _extract_warnings(self, content: str) -> list[str]:
        warnings = []
        for pat in P.WARNING_PATTERNS:
            for m in pat.finditer(content):
                line = m.group(0).strip()
                if line and line not in warnings:
                    warnings.append(line)
        return warnings

    # =========================================================================
    # HDF5 mirror-write 失败提取（治理路径①交付：ierr≠0 必须告警）
    # =========================================================================

    @staticmethod
    def _extract_mirror_write_events(content: str) -> list[MirrorWriteEvent]:
        """从文本中提取全部 HDF5 mirror-write 失败/跳过行。

        覆盖两种实存形态（fixture 实证）：
          - run.out.tmp: "BDFH5-EGRAD: mirror write skipped, ierr=1001"
          - drv.log:     "Warning: UniMoVib failed to write BDF HDF5
                          frequency results, ierr=1"
        逐行记录（含 1-based 行号与原文），不去重——重复次数本身是
        运行审计信息（如 optgrad 6 个优化周期各失败一次）。
        """
        events: list[MirrorWriteEvent] = []
        for line_number, line in enumerate(content.splitlines(), start=1):
            stripped = line.strip()
            skip = P.MIRROR_WRITE_SKIP.search(line)
            if skip:
                events.append(
                    MirrorWriteEvent(
                        module=skip.group("module"),
                        ierr=int(skip.group("ierr")),
                        line_number=line_number,
                        raw_line=stripped,
                    )
                )
                continue
            fail = P.MIRROR_WRITE_FAIL.search(line)
            if fail:
                events.append(
                    MirrorWriteEvent(
                        module=fail.group("module"),
                        ierr=int(fail.group("ierr")),
                        quantity=fail.group("quantity").strip(),
                        line_number=line_number,
                        raw_line=stripped,
                    )
                )
        return events

    @staticmethod
    def _mirror_warning_messages(
        events: list[MirrorWriteEvent],
    ) -> list[str]:
        """按 (module, ierr, quantity) 去重的用户可读告警。"""
        messages: list[str] = []
        seen: set[tuple[str, int, str]] = set()
        for event in events:
            key = (event.module, event.ierr, event.quantity or "")
            if key in seen:
                continue
            seen.add(key)
            messages.append(
                _MIRROR_WARNING_TEMPLATE.format(
                    module=event.module,
                    ierr=event.ierr,
                    quantity_suffix=(
                        f" ({event.quantity})" if event.quantity else ""
                    ),
                )
            )
        return messages

    def _extract_errors(self, content: str) -> list[str]:
        errors = []
        for pat in P.ERROR_PATTERNS:
            for m in pat.finditer(content):
                line = m.group(0).strip()
                if line and line not in errors:
                    errors.append(line)
        return errors

    # =========================================================================
    # Helpers
    # =========================================================================

    @staticmethod
    def _match_float(content: str, pattern: re.Pattern) -> Optional[float]:
        m = pattern.search(content)
        if m:
            try:
                return float(m.group(1))
            except (ValueError, IndexError):
                pass
        return None

    @staticmethod
    def _match_str(content: str, pattern: re.Pattern) -> Optional[str]:
        m = pattern.search(content)
        return m.group(1).strip() if m else None

    @staticmethod
    def _find_first_match(content: str, patterns: list[re.Pattern]) -> Optional[float]:
        for pat in patterns:
            m = pat.search(content)
            if m:
                try:
                    return float(m.group(1))
                except (ValueError, IndexError):
                    continue
        return None

    @staticmethod
    def _find_last_match(content: str, patterns: list[re.Pattern]) -> Optional[float]:
        last: Optional[float] = None
        for pat in patterns:
            for m in pat.finditer(content):
                try:
                    last = float(m.group(1))
                except (ValueError, IndexError):
                    continue
        return last

    @staticmethod
    def _extract_number_lines(section: str, pattern: re.Pattern) -> list[float]:
        """从多行匹配中提取所有浮点数"""
        values: list[float] = []
        for m in pattern.finditer(section):
            line = m.group(1).strip()
            if "(cm" in line:
                continue
            for v in line.split():
                try:
                    values.append(float(v))
                except ValueError:
                    continue
        return values

    @staticmethod
    def _extract_string_lines(section: str, pattern: re.Pattern) -> list[str]:
        """从多行匹配中提取所有字符串"""
        values: list[str] = []
        for m in pattern.finditer(section):
            line = m.group(1).strip()
            values.extend(line.split())
        return values

    @staticmethod
    def _find_int_before(content: str, pos: int, pattern: re.Pattern) -> Optional[int]:
        """在 pos 之前回溯查找整数"""
        scope = content[max(0, pos - 100000):pos]
        matches = list(pattern.finditer(scope))
        if matches:
            try:
                return int(matches[-1].group(1))
            except (ValueError, IndexError):
                pass
        return None

    # =========================================================================
    # SAO — Symmetry Adapted Orbital 解析 (checksymm / COMPASS+godetail)
    # =========================================================================

    def parse_sao(self, content: str) -> SAOParseResult:
        """解析 checksymm 输出的 SAO 区块。

        从 COMPASS+godetail 输出中提取：
        - 点群名称
        - 每个不可约表示的轨道数和 SAO 组成
        - 每个 SAO 的 AO 组合与系数
        """
        pg = None
        pg_m = P.SAO_POINT_GROUP.search(content)
        if pg_m:
            pg = pg_m.group(1)

        n_basis = 0
        basis_m = P.SAO_NBASIS.search(content)
        if basis_m:
            n_basis = int(basis_m.group(1))

        # 找到 SAO 区段的起止位置
        sao_start = content.find("Symmetry adapted orbital")
        if sao_start == -1:
            return SAOParseResult(point_group=pg, n_basis=n_basis)

        # 找到 Irrep summary 行作为结尾
        irrep_summary_m = P.SAO_IRREP_NAMES.search(content, sao_start)
        sao_end = irrep_summary_m.start() if irrep_summary_m else len(content)

        section = content[sao_start:sao_end]

        # 解析每个 irrep 的 SAO
        irreps: list[IrrepSAO] = []
        irrep_headers = list(P.SAO_IRREP_HEADER.finditer(section))

        for idx, (hdr, next_hdr) in enumerate(zip(irrep_headers, irrep_headers[1:] + [None])):
            irrep_name = hdr.group(1)
            irrep_index = int(hdr.group(2))
            norb = int(hdr.group(3))

            hdr_start = hdr.end()
            hdr_end = next_hdr.start() if next_hdr else len(section)
            irrep_block = section[hdr_start:hdr_end]

            saos = self._parse_sao_lines(irrep_block, irrep_name, irrep_index)

            irreps.append(IrrepSAO(
                irrep=irrep_name,
                irrep_index=irrep_index,
                norb=norb,
                saos=saos,
            ))

        return SAOParseResult(
            point_group=pg,
            n_irreps=len(irreps),
            n_basis=n_basis,
            irreps=irreps,
        )

    def _parse_sao_lines(self, block: str, irrep: str, irrep_index: int) -> list[SAOLine]:
        """解析一个 irrep 区块内的 SAO 行"""
        saos: list[SAOLine] = []
        lines = block.splitlines()

        i = 0
        while i < len(lines):
            sao_label_m = P.SAO_LABEL_LINE.search(lines[i])
            if not sao_label_m:
                i += 1
                continue

            sao_label = sao_label_m.group(0).strip().split()[0]  # "A1|1C1"
            comp = int(sao_label_m.group(3))

            # 解析 AO 标签（在当前行和后续行都可能出现）
            ao_raw = sao_label_m.group(4).strip()
            ao_labels = self._parse_ao_labels(ao_raw)

            # 下一行是系数
            i += 1
            coeffs = []
            if i < len(lines):
                coeff_m = P.SAO_COEFF_LINE.search(lines[i])
                if coeff_m:
                    coeffs = [float(v) for v in coeff_m.group(1).split()]

            # 将系数绑定到各 AO
            for j, aol in enumerate(ao_labels):
                if j < len(coeffs):
                    aol.coeff = coeffs[j]

            saos.append(SAOLine(
                label=sao_label,
                irrep=irrep,
                irrep_index=irrep_index,
                component=comp,
                aos=ao_labels,
            ))

            i += 1

        return saos

    @staticmethod
    def _parse_ao_labels(ao_text: str) -> list[AOLabel]:
        """解析一行中所有 AO 标签: '1O1S0    1O2S0'"""
        labels: list[AOLabel] = []
        for m in P.SAO_AO_LABEL.finditer(ao_text):
            try:
                labels.append(AOLabel(
                    atom_index=int(m.group(1)),
                    element=m.group(2),
                    n=int(m.group(3)),
                    l=m.group(4),
                    m=int(m.group(5)),
                    coeff=0.0,  # 后续由系数行更新
                ))
            except (ValueError, IndexError):
                continue
        return labels
