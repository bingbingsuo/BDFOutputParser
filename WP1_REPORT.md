# WP1 REPORT — 解析三件套 (forces + Hessian + freq/thermo 校准)

分支: `feat/wp1-parsing-trio-20261223` (基 fddc0d3，本地提交 0a5cda1，未 push)
工作树: /tmp/wp1-parser
Fixture: tests/fixtures/wp1/{optgrad,freq} (H2O/cc-pvQZ RHF 真实计算产物)

## 交付内容

### 新模块 `src/bdf_output_parser/derivatives.py`

**1. Forces (梯度/力, a.u.)**
- `extract_gradient_blocks(text)`: 按出现顺序提取全部梯度块，覆盖 5 种格式:
  - `run.out.tmp`: `Gradient contribution from Tot-egrad` 全精度编号行；`CHECKDATA:GRAD:GS|TOT_GRAD` (6 位小数；`ERI_GRAD` 为分量贡献，明确忽略)
  - `drv.log`: UniMoVib `Cartesian gradients (a.u.)` 元素表
  - `run.egrad1`: `ENERGY=` + `GRADIENT` 编号行 (附能量)
  - `run.pes1`: `Energy=` + `Gradient=` 元素行 (逐优化周期，6 cycles)
- `parse_forces(text)`: 取最后一个全精度块 (无则退回 CHECKDATA)；`Cartesian Forces: Max/RMS` 取最后一次出现。
- `ForcesData`: max_force / rms_force / energy / gradients[] / source，computed `n_atoms`、`max_gradient_component`。

**2. Hessian (Hartree/Bohr^2，统一还原为完整对称 3N×3N 矩阵)**
- `run.hess` / `run.umv FFX`: 全矩阵行主序 (`parse_hess_file`，自动识别全矩阵/下三角打包，支持 Fortran D 指数)
- `CHECKDATA:HESS:GS` (out.tmp): 下三角原子块、行块主序、块内列主序
- `CHECKDATA:BDFOPT:HESSIAN` (drv.log): 3 列条带主序 (列块优先、条带内按行)
- 四种来源交叉验证一致: run.hess ↔ FFX 偏差 7e-10；↔ CHECKDATA 4.8e-7 (6 位舍入)；↔ BDFOPT 4.8e-5 (4 位舍入)
- `HessianData`: matrix / n_atoms / source，computed `n_dof`

**3. freq/thermo 校准 (UniMoVib)**
- `parse_thermo_calibration(text)`: 解析 `Thermal Contributions to Energies` 区段 —
  Scaling factor of Freq. (1.000000) / Tolerance of scaling (0.000000)、
  ZPE 及三项热校正 (Hartree 列)、Sum of electronic and {zero-point, thermal, Enthalpies, Free} 四量、
  Temperature (298.15 K) / Pressure (1.0 Atm) / Molecular mass (18.009463 AMU) /
  Degeneracy (1) / Rotational symmetry number (2)。
- 既存 `Electronic + ZPE =` 风格解析路径保持原样，UniMoVib `:` 风格仅作兜底补缺。

### 集成 (parser.py / models.py / patterns.py)
- `BDFParseResult` 新增 `forces: ForcesData`、`hessian: HessianData` (additive，缺省为空，不影响既存契约)
- `FrequencyData` 新增 `frequency_scale_factor`、`scaling_tolerance_cm1`
- `ThermochemistryData` 新增热校正分量与校准上下文字段 (temperature/pressure 为既存字段)
- `parse()` 自动填充 forces/hessian 并计入 has_data；UniMoVib 频率表/热校正兜底进 `_extract_frequencies`/`_extract_thermochemistry`
- `__init__.py` 导出上述函数与模型；新增 WP1 正则段于 `patterns.py` 尾部 (与 219–253 行既存 freq/thermo 模式并存，未改动)

### 测试 (43 支新增，全部对真实 fixture 数值断言)
- `tests/test_wp1_forces.py` (13): egrad 两份能量/梯度逐分量、pes1 六周期首末、out.tmp Max/RMS + tot_egrad 全精度、CHECKDATA 兜底、ERI_GRAD 排除、UniMoVib 表、积分 parse()
- `tests/test_wp1_hessian.py` (14): run.hess 形状/关键矩阵元 (H[0][0]=0.7609601413 等 9 处)/对称性 <1e-8、FFX↔run.hess <1e-9、CHECKDATA↔run.hess <5e-7、BDFOPT↔run.hess <5e-5、缺文件/无 Hessian 输出为空、JSON 序列化
- `tests/test_wp1_freq_thermo.py` (16): 频率 [1764.0437, 3889.6628, 4040.3039] + irreps [A1,A1,B2] + IR/约化质量/力常数、平动转动 6 值 (含负频)、校准因子 1.0、热校正与四个 Sum、T/P/质量/简并度/对称数、ZPE 自洽性、legacy "=" 风格回归、JSON/Markdown 集成

## 验证

```
tests/: 152 passed, 12 skipped (基线 109 passed + 新增 43，无回归)
新增三文件单独运行: 43 passed
运行方式: env -u PYTHONPATH PYTHONPATH=src /tmp/bda-test-venv/bin/python -m pytest tests/ -q
```

既存 solvent/TDDFT 测试契约未改动；未 push、未触碰主仓 ~/workspace/BDFOutputParser。

## 已知边界
- fixture 中 `run.out.tmp` 的 BDFH5-EGRAD mirror write 均 ierr=1001 (HDF5 镜像跳过)，forces 走文本路径，无影响
- UniMoVib 写 HDF5 失败 (ierr=1) 见于 drv.log，与文本解析无关
- ` Electronic total energy` 会命中既存 generic Total-energy 模式 ( drv.log total_energy = -75.585810, 4 位舍入)，属既存行为，未改动

TASK_DONE
