# 溶剂化激发态契约 v1

本契约供 BDFAssistant 等消费端读取 Parser 结构化结果，不要求消费端解析 BDF 文本。
沿用 Pydantic v2、可选字段默认 `None`、无法解析的行跳过、既有单位和序列化约定。
新增字段适用于溶剂或气相的同格式输出，不凭输入关键字推断未打印的结果。

## 入口与兼容性

- `parse(text)` / `parse_file(path)`：`result.tddft_blocks[].states[]`；
  `result.excited_states` 是既有展平视图。
- `read(out_path=path)`：`result.results["tddft"]["blocks"][].states[]`，
  以及 `result.results["tddft"]["excited_states"]`。
- 保留 `energy_ev`、`wavelength_nm`、`total_energy_au`、CV 和普通激发态排序标签。
  `Te` 大小写遵从本契约要求，其余新增属性沿用 snake_case。
- `TDDFTBlock.spectrum_type` 为 `spin_free`（默认）或 `soc_si`。
  按实际 `Start running module tddft` 分隔根命名空间；SOC 根不按同号根附到普通根上。
  SOC 根不冒用 `S1/T1` 标签；请以块位置、`spectrum_type` 和根 `index` 定位。

## 字段表

所有数值为 `float`，字段缺证据时不补零。

| 根字段 | 单位 | 来源节 / 行模式 | 适用任务 | 缺失语义 |
| --- | --- | --- | --- | --- |
| `Te` | eV | 逐根 `No. <root> w= <energy> eV ...`；或 `List of excitations` / `List of SOC-SI results` 表的 `ExEnergies` 列 | 吸收、荧光、ECD 的同格式跃迁能输出 | 无可读跃迁能不构造该根；手工构造模型时可省略 |
| `omega` | 原文单位；当前锚定格式为 eV | **仅**逐根 `No. <root> w= <value> eV ...` | 吸收、荧光、ECD 的同格式输出 | 只有汇总表而无 `w=` 时不存在，不从 `Te` 猜补 |
| `oscillator_strength` | dimensionless（无量纲） | 逐根 `f= <value>`，或普通激发态表的 `f` 列 | 吸收；荧光/ECD 若打印同一定义的 `f` 也适用 | 未打印/不可读时不存在；真实打印 `0.0000` 时保留 `0.0` |
| `soc_splitting` | cm^-1 | `*** List of SOC-SI results ***` 下表头带 `(cm^-1)` 的**末列** | 吸收、荧光、ECD 中的 SOC-SI 能级信息 | 没有实际 SOC 表、单位或末列值时不存在；打印 `0.00` 时保留 `0.0` |

### 科学含义边界

- 按任务要求把激发能称为 `Te`；它是相应几何处的垂直跃迁能，**不是**两个势能面
  极小值之差的绝热 `T_e`，也不是 0-0 能量。
- BDF 的 `w=` 以 eV 表示跃迁量（`ħω` 能量表示），不是 Hz 或 rad/s。
  **`omega` 绝不是振动谐频 `ωe`**；单次 TDDFT 吸收不能给出激发态振动常数。
  若 P4-D2 所指确为振动 `ωe`，还需激发态频率真值及后续契约，不能用此值代替。
- `Te` / `energy_ev` 直接读原文 eV，**不从已舍入的 nm 反推**。
  原文同时有 nm 时保留 `wavelength_nm`；只有逐根 eV 而无 nm 时沿用既有换算：
  `wavelength_nm = round(1239.84193 / energy_ev, 2)`（正跃迁能）。
  `field_sources.Te.note` 保存此来源/换算说明。
- `soc_splitting = E_SOC(root) - E_SOC(lowest root)`，直接取原文 cm^-1 列，
  不由仅四位小数的 eV 重算。它不是 `dE = E_SOC - Esf` 的 SOC 位移、
  不是 SOC 矩阵元，也不是自动识别的某多重态内部精细结构间距。
  需要指定两根之差时，消费端应先明确它们的块和物理归属。
- `task_types` 表示字段定义可适用的任务，**不是**本次任务的自动分类。
  当前真实运行验收覆盖吸收，不据此宣称荧光/ECD 工作流已验收。
  `f` 也不是荧光速率或 ECD 旋光强度。

## 每字段来源锚

存在的字段在同根 `field_sources[字段名]` 中带有 `ExcitedStateFieldSource`：

| 属性 | 含义 |
| --- | --- |
| `unit` | `eV` / `dimensionless` / `cm^-1` |
| `section` | `TDDFT per-root results` / `List of excitations` / `List of SOC-SI results` |
| `line_number` | 传入完整文本/文件中的 **1-based** 行号；跨模块偏移已计入 |
| `pattern` | 对应 `patterns.py` 模式及列说明，如 `TDDFT_DETAIL_LINE`、`TDDFT_SOC_ROW` |
| `raw_line` | 对应原文行，保留缩进但不含换行符 |
| `source_file` | `parse_file` / `read` 填传入路径；`parse(text)` 时未知 |
| `task_types` | 当前为 `["absorption", "fluorescence", "ecd"]`，表示定义适用范围 |
| `note` | 原文单位、nm/eV 换算或 SOC 能量参考点说明（适用时） |

同一根的 `Te` 可锚定 SOC 汇总表，而 `omega` 锚定该 SOC 根的逐根 `w=` 行。
缺失字段同样没有对应的 `field_sources` 项。来源行号只针对实际传入文件：
使用裁剪夹具时是夹具行号，不冒充原始完整输出行号。

## 缺失与序列化

沿用仓库的公开 JSON 用法：

```python
from bdf_output_parser import BDFOutputParser

parser = BDFOutputParser()
result = parser.parse_file("calculation.out")
payload = result.model_dump(exclude_none=True)
json_text = result.model_dump_json(exclude_none=True, indent=2)

for block in payload["tddft_blocks"]:
    for state in block["states"]:
        if "soc_splitting" in state:
            splitting = state["soc_splitting"]
            evidence = state["field_sources"]["soc_splitting"]
```

Python 模型属性仍按惯例用 `None` 表示未知；不传 `exclude_none=True` 的普通
Pydantic dump 会保留 `null`，不是本契约推荐的消费格式。
`read()` 的 TDDFT 字典已经执行 `exclude_none=True`，其嵌套 JSON 缺字段即无键。
必须检查键是否存在，不要用 `value or 0`，否则会混淆缺失和真实零值。

## 真值与覆盖

- `tests/fixtures/solvent_h2o_tddft.inp`：本次 imp20214 实跑输入。
- `tests/fixtures/solvent_h2o_tddft.out`：H2O 分子，H2O 溶剂，B3LYP/STO-3G，
  IEFPCM + `SolNeqLR`，三个吸收根。夹具第 65/68/71 行的能量为
  11.8857 / 14.1161 / 14.7263 eV，振子强度为 0.0025 / 0.0000 / 0.0639。
- `tests/fixtures/solvent_soc_si.out`：既有真实 ddCOSMO 溶剂回归的 SOC 节，
  不是上述水体系的 SOC 结果。第 74 行是单位表头，第 76 行起为 12 根。
  相同的四位小数 eV 对应 0.00 / 0.02 / 0.21 / 0.53 cm^-1，验证必须读末列。
- 完整来源、构建/运行参数、裁剪映射见 `tests/fixtures/README.md`。
  `tests/test_solvent_excited_states.py` 覆盖正例、缺字段、真实零值、逐行锚、
  多模块隔离、JSON、省略振子强度时的 Markdown 兼容，以及合成的有对称性 SOC 表。

本版本不新增 HDF5 溶剂激发态读取、荧光/ECD 专属强度或振动常数字段；
也不修改 Assistant、BDF 引擎源码、安装树或其回归基线。
