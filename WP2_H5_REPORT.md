# WP2 — BDFOutputParser HDF5 通道真算例对照报告

分支 `feat/wp2-hdf5-xcheck-20261223`（基 41419f81b，工作树 /tmp/wp2-h5）。
新增 `tests/test_wp2_hdf5_xcheck.py`（20 例），对 WP1 真算例 fixture 做
文本通道 vs HDF5 通道逐值对照。原则：逐值直接比较、不做调和；不一致按
观测值如实记录。

## 对照范围与方法

- 文本通道：`BDFOutputParser().parse(run.out.tmp)`（Bohr 几何打印 6 位小数，
  一致判据取半 ulp 5e-7）。
- HDF5 通道：`BDFCoreStateInspector` + `BDFOutputParser().read(hdf5_path=)`
  （`core_state.py` 读 `.bdfh5` → `parser.py` `_extract_hdf5_*` 四通道）。
- 对照算例：`tests/fixtures/wp1/{optgrad,freq}/run.{out.tmp,bdfh5}`。

## 实测数据（逐值清单）

### freq（几何 9/9 一致，max |Δ| = 4.42e-7 bohr，打印精度内）

| 字段 | 文本 | HDF5 | Δ (h5−text) | 判定 |
|---|---|---|---|---|
| atom1.O x | 0.000000 | 0.0 | 0 | OK |
| atom1.O y | 0.000000 | -2.311116e-33 | -2.3e-33 | OK |
| atom1.O z | 0.209404 | 0.20940411059529224 | +1.106e-07 | OK |
| atom2.H x | -1.481500 | -1.4814997373696803 | +2.626e-07 | OK |
| atom2.H y | 0.000000 | 9.071570e-17 | +9.1e-17 | OK |
| atom2.H z | -0.837616 | -0.8376164423811692 | -4.424e-07 | OK |
| atom3.H x | 1.481500 | 1.4814997373696803 | -2.626e-07 | OK |
| atom3.H y | -0.000000 | -9.071570e-17 | -9.1e-17 | OK |
| atom3.H z | -0.837616 | -0.8376164423811692 | -4.424e-07 | OK |

元素标号 O/H/H、natom=3、units=bohr、source=hdf5_legacy 双通道一致；
run 状态双通道一致（HDF5 /run/status=completed ↔ 文本 normal termination
→ UnifiedRunStatus.COMPLETED）。

### optgrad（6 OK + 3 MISMATCH —— 失配如实记录，未调和）

| 字段 | 文本 | HDF5 | Δ (h5−text) | 判定 |
|---|---|---|---|---|
| atom1.O x | 0.000000 | 0.0 | 0 | OK |
| atom1.O y | 0.000000 | -2.311116e-33 | -2.3e-33 | OK |
| atom1.O z | 0.215564 | 0.22993697474689825 | **+1.437297e-02** | **MISMATCH** |
| atom2.H x | -1.474859 | -1.4748592191632461 | -2.192e-07 | OK |
| atom2.H y | 0.000000 | 9.071570e-17 | +9.1e-17 | OK |
| atom2.H z | -0.862256 | -0.8478828744912073 | **+1.437313e-02** | **MISMATCH** |
| atom3.H x | 1.474859 | 1.4748592191632461 | +2.192e-07 | OK |
| atom3.H y | -0.000000 | -9.071570e-17 | -9.1e-17 | OK |
| atom3.H z | -0.862256 | -0.8478828744912073 | **+1.437313e-02** | **MISMATCH** |

## optgrad 几何失配 —— 如实记录（不许调和）

- 失配量级 +1.4373e-2 bohr（z 向），远超文本打印误差（≤5e-7），
  属真实通道间不一致，不是数值噪声。
- 根源定位（均在 fixture 内实证，`test_hdf5_geometry_is_verbatim_in_text_output`）：
  - 文本通道 `_extract_atoms` 取**最后一个** Cartcoord(Bohr) 块
    （`parser.py:1123` `bohr_matches[-1]`），落在 run.out.tmp 行 4280 的
    下一步 SCF 输入回显几何（O z = 0.215564）。
  - HDF5 通道 `/legacy/optgeom/current`（update_count=13）承载 punch 几何
    O z = 0.22993697474689825，与 run.out.tmp 行 4045-4047 的 6 位打印
    逐字吻合（0.229937 / -1.474859 / -0.847883），且与 run.optgeom
    （0.2299369747）同源。
  - 即：两通道各自取了**同一文本里不同快照**——文本通道选中输入回显块，
    HDF5 通道选中 punch 最新几何；HDF5 值本身在文本中可逐字复现。
- 处置：测试将 3 个 z 失配差值钉死为常量断言（`OPTGRAD_Z_MISMATCH`，
  abs=1e-12），仅记录、不放宽容差、不改任一通道代码去凑数。

## HDF5 通道缺席语义（fail-closed 实证）

两算例 `.bdfh5` 均无 `/results` 与 `/contexts/000001/results` 组，故：

| 通道 | 状态 | 解析器行为（实测） |
|---|---|---|
| scf / energy | HDF5_ABSENT | `_extract_hdf5_scf_result` → None，不编造 |
| optimization | HDF5_ABSENT | `_extract_hdf5_opt_result` → None |
| frequency | HDF5_ABSENT | `_extract_hdf5_frequency_result` → None |
| tddft | HDF5_ABSENT | `_extract_hdf5_tddft_result` → None |

文本能量保持原值不被覆盖：optgrad total = -75.58595976 Ha、
freq total = -75.58580998 Ha（abs=5e-9 断言）；scf.converged=True 仅出自文本。

## 内建一致性告警通道的行为记录

`read()` 一致性检查（`_build_consistency_warnings`）仅覆盖 run 状态、SCF、
frequency、tddft 四类；本 fixture 下这些 HDF5 通道缺席 → 全部跳过，
两算例 consistency_warnings == []（测试断言）。**修复前 optgrad 的几何
失配不在内建检查覆盖面内**（修复后失配消除，见下节）。

## 修复节（[wp2-h5-fix]，wolfbing 拍板 pending#39 案①）

### 根因

文本通道几何选取（`parser.py` `_extract_atoms` 策略 1）语义为"取最后一个
Cartcoord(Bohr) 块"。真算例 optgrad/run.out.tmp 共 18 个同头块
（块头行完全相同：`Atom  Cartcoord(Bohr)  Charge Basis Auxbas …`），
末块是 **bdfopt 收尾后下步 SCF 模块的输入回显**（行 4280，其内容又是
xuanyuan 对称化打印几何 0.215564 的复制），而非本步计算输出的持久化几何
（行 4045，punch 几何 0.229937）。逐字打印层面末块 ≠ 计算几何 →
文本 vs HDF5（legacy optgeom current，producer=rw_molegeom_in_punch，
即 punch 几何）失配 +1.4373e-2 bohr。

### 判别特征（结构锚点，非位置启发式）

三种同头块仅能靠**块头上下文**区分，实证特征：

| 来源 | 块头前文结构特征 | optgrad 实例（行号） |
|---|---|---|
| punch 读回块 | ≤7 行内有 `Read molecular geometry from punch file` 锚点 | 141/926/1705/2483/3260/4037 → 块 148/933/…/4044 |
| 对称化打印块 | ≤4 行内有 `Molecule has been symmetrized` + `Number of symmery unique centers` | 4104 → 块 4107 |
| 模块输入回显块 | ≤4 行内有模块边界横幅 `\|****…****\|`，块后跟 `[ SCF control ]` 等控制段回显 | 4276 → 块 4280 |

同头块本身格式**无法区分**（三块共用同一表头、同一坐标行格式），故按
任务预案改用稳健锚点：punch 读回锚点。语义定为"**最后一次从 punch 读回
的持久化计算几何**"——它与 run.optgeom、HDF5 legacy optgeom current
（producer=rw_molegeom_in_punch）三方同源，是唯一能让双通道逐值闭合的
权威快照。注意：单纯"排除输入回显"不够——排除后末块是 xuanyuan
对称化打印（0.215564，标准取向处理后的非持久化坐标），与 HDF5 仍差
1.44e-2 bohr；必须以 punch 读回锚点为选取权威，报告如实记录此判别过程。

### 改动点

- `src/bdf_output_parser/patterns.py`：新增 `BOHR_PUNCH_MARKER`
  （"Read molecular geometry from punch file"）、`BOHR_MODULE_BANNER`
  （`^\|\*+\|\s*$`）、`BOHR_CONTEXT_LINES = 8`（向上回看窗口，覆盖
  punch 锚点 ≤7 行与横幅 ≤4 行；实证窗口内无误报）。
- `src/bdf_output_parser/parser.py`：策略 1 改经
  `_select_bohr_section` 选取，优先级 =
  最后一个 punch 读回块 > 最后一个非回显块 > 末块（无任何结构锚点的
  纯合成样本回退旧行为，保证既有测试零回归）。

### 验收矩阵

| 验收项 | 判据 | 结果 |
|---|---|---|
| optgrad 双通道几何逐值一致 | 9 坐标 \|Δ\| ≤ 5e-7（判据不放宽） | ✅ max \|Δ\| = 2.19e-7 bohr（H x） |
| freq 不回退 | 9 坐标 \|Δ\| ≤ 5e-7 | ✅ max \|Δ\| = 4.42e-7 bohr（修复前后同值） |
| 回归① 文本通道排除输入回显 | 选取 ≠ 回显块值（0.215564 仍在文本但不被选） | ✅ `test_text_channel_excludes_module_input_echo` |
| 回归② 文本几何 == run.optgeom/punch | 锚 O z = 0.229937（10 位 0.2299369747 同文件实证） | ✅ `test_text_geometry_equals_punch_optgeom_anchor` |
| 全量 pytest 不回退 | 基线 193P/6S | ✅ 193 passed, 6 skipped |
| 既有断言语义不动 | 溶剂/TDDFT 契约 + WP1 三件套全绿 | ✅ 82 passed（四文件合跑），未改任何既有断言 |
| WP2 文件测试数 | 20 例 | ✅ 20 collected, 全绿 |

## 验证

- `tests/test_wp2_hdf5_xcheck.py`：20 例全绿（含修复后 optgrad 双通道
  逐值一致验收与两条回归锚）。
- 全量 pytest：**193 passed, 6 skipped**（与修复前基线持平，全绿）。
- h5py 3.16.0（安装于运行 venv，仅测试依赖，core_state extra 既有声明）。
- 产品代码改动仅限几何块选取（patterns.py + parser.py，见修复节）；
  未 push；主仓未触碰。

TASK_DONE
