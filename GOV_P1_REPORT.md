# GOV P1 REPORT — 治理路径①：HDF5-first 策略四件交付

分支: `feat/gov-p1-hdf5-first-20261223`（基 f621f10，本地提交 af5b61b，**未 push**）
工作树: /tmp/gov-p1 ｜ 任务书: 2026-12-23-关键数据权威源治理任务书-v1-BDFHerm.md
验证: `env -u PYTHONPATH PYTHONPATH=src /tmp/bda-test-venv/bin/python -m pytest tests/ -q`
→ **220 passed, 6 skipped**（基线 193P/6S + 新增 27，无回归、无新告警）

## 四件交付

### 1. HDF5-first 策略（parser 侧显式声明）
- `parser.py`: 模块 docstring 写明权威分层四条（HDF5 唯一权威 / text-fallback 是优先级不是调和 / output 永不作数值权威 / mirror 失败必须告警）。
- `AUTHORITY_POLICY = "hdf5-first-text-fallback"`（parser 模块常量 + `__init__` 导出）。
- `BDFUnifiedResult.authority_policy` 新字段（additive，默认同上）——消费方（BDFAssistant）可机读策略声明。
- 行为锚点已有实现保持并测试钉住：`_build_field_sources` HDF5 优先（`results.geometry.current → hdf5_legacy`）、HDF5 缺席时文本原样保留（不调和）。

### 2. 覆盖矩阵文档（唯一 home）
- 新增 `docs/key-quantity-authority-matrix.md` v1：声明唯一 home + 维护者（bdfherm，PR 维护）。
- A/B/C 三分类矩阵（A: geometry/orbitals；B: energy/gradient/hessian/freq/thermo/TDDFT/溶剂/IRC 按 opt→freq→TS→IRC 排序；C: irrep 标签），依据 WP2_H5_REPORT.md:73-76、WP1_REPORT.md:58-59、optgrad fixture 实测。
- 盘点纪律：写路径不存在 vs 存在但未触发/失败（EGRAD ierr=1001、UniMoVib ierr=1 属后者）单列。
- 含互证判据机制（parse_format_tolerance / 回显收紧 / 单位归一 / mirror 写成功 CI 断言 / rotated 两阶段标注现状=阶段一不依赖新标记）、legacy 回退规则、fallback 口径。
- 27 支新测试中 7 支对文档做存在性/结构断言（防"没有注册表，治理没有对象"）。

### 3. mirror ierr 提取告警
- `patterns.py`: `MIRROR_WRITE_SKIP`（`BDFH5-EGRAD: mirror write skipped, ierr=1001`）+ `MIRROR_WRITE_FAIL`（`UniMoVib failed to write BDF HDF5 frequency results, ierr=1`）。
- `models.py`: `MirrorWriteEvent`（module/ierr/quantity/line_number/raw_line）；`BDFParseResult.mirror_write_events` additive 字段。
- `parser.py`: `_extract_mirror_write_events`（逐行、含行号、不去重——重复次数是审计信息）+ `_mirror_warning_messages`（按 module/ierr/quantity 去重的可读告警，进 `parse().warnings`）；unified `read()` 上报 `diagnostics["mirror_write"]`（结构化逐条）+ `quality["mirror_write_failures"]` 计数。
- 实测：optgrad run.out.tmp 提取 6 条 BDFH5-EGRAD ierr=1001（首条行 751）；freq drv.log 提取 UniMoVib ierr=1（quantity="frequency results"）；告警文案明确 "degrade to text channel (HDF5-first fallback, not reconciliation)"。

### 4. parse_format_tolerance helper
- 新模块 `src/bdf_output_parser/tolerance.py`：`format_decimals` / `format_half_ulp` / `parse_format_tolerance`（tol = 两侧较粗格式半 ulp = 0.5×10⁻ᵈ；支持 Fortran F/ES/EN/E/D/G/1PE 与 C printf，整数格式半 ulp=0.5，无法解析抛 ValueError 不静默兜底）。
- 判据随格式走（任务书 §四.2）：`test_wp2_hdf5_xcheck.py` 的 `TEXT_PRINT_TOL = parse_format_tolerance("F12.6")`（=5e-7，与原硬编码恒等，实测最差 Δ 4.42e-7/2.19e-7 判据未变）。
- 实证锚点测试：`("%16.10f","%12.4f")→5e-5`（BDFOPT 4 位量级）、`("F20.14","F12.6")→5e-7`（较粗侧决定）。

## 测试
- 新增 `tests/test_gov_p1_authority.py`（27 支）：策略声明 4、mirror 告警 6、tolerance 11、覆盖矩阵文档 7（其中 tolerance 1 支参数化 4 例计 1）。
- 全量: **220 passed, 6 skipped**；未 push、未触碰主仓。

## 边界与后续
- rotated 标注属两阶段切换：BDF 打印侧未落地前 parser 不依赖新标记（阶段一现状，代码无需改动），落地后切换锚点优先级（阶段二，需 BDF 侧派单）。
- mirror-write 写路径本身（ierr=1001/1 的修复触发）属路径②，未动。
- 任务书 §四.1 后-②（step_id/producer staleness）待路径②落地，本路径仅实现预-②口径。

TASK_DONE
