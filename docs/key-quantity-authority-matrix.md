# 关键量权威源覆盖矩阵 v1.1

> 治理框架：关键数据权威源治理任务书 v1（2026-12-23，wolfbing 立项，Leonard 科学审通过）
> **唯一 home**：本文件（`docs/key-quantity-authority-matrix.md`，BDFOutputParser 仓）。
> 关键量注册表的唯一权威清单在此维护，PR 审阅变更，禁止散落副本。
> **维护者**：bdfherm（随 A 线执行池）；B 类迁移优先级变更须 task book 关联单确认。
> **v1.1（2026-12-23，pending#41 D1 裁决落地，路径②阶段1盘点+阶段2实施实证修订）**：B 类清单两格改判——energy 非"仅文本"（非嵌套 Fortran 写出健康，真缺口=嵌套链子进程）；gradient 已有健康权威通道（父侧 read-site 镜像）。freq 写路径实存+触发修复已落地（F2a）。
> **依据实证**：矩阵逐格证据来源 `WP2_H5_REPORT.md`（H5 写出侧盘点）与 `WP1_REPORT.md`（文本侧解析三人组），仓根可查；fixture 实测样例行号随变更登记于本文件对应格。

## 一、权威分层声明（parser 策略 = `AUTHORITY_POLICY = "hdf5-first-text-fallback"`）

| 层 | 通道 | 角色 | 纪律 |
|---|---|---|---|
| 权威层 | HDF5（`.bdfh5`，BDFCoreState schema） | **已注册关键数值的唯一权威**；schema 版本化、可校验 | 覆盖决定权威：对已入注册表的量权威跟随覆盖，不跟随愿景 |
| 锚点层 | punch（`.datapunch`/`.optgeom` 读回） | 读回锚点（Fortran 顺序文本，语义稳定） | 预-②规则：**H5 为主、punch 仅锚点**；失配=硬告警；**不用 mtime 定胜负**；punch 截断→解析失败→显式 degraded，回退 H5-only |
| 展示层 | output（`.out`/`.out.tmp` 打印） | 人读展示 | **解析器/自动化不得以 output 为数值权威** |

- **fallback 口径**：HDF5 缺失时 text-fallback 是**优先级**不是**调和**——两者不冲突。"不许调和"指双通道值失配时如实记录、不许抹平，不禁止 fallback。
- **退化可见性**：HDF5 mirror-write 失败（ierr≠0）必须告警（`MirrorWriteEvent` + `diagnostics["mirror_write"]` + `quality["mirror_write_failures"]`），否则 HDF5-first 静默退化回 text、权威层名存实亡。

## 二、覆盖矩阵 v1.1（v1 依据 + 路径②阶段1盘点实证 `progress/2026-12-23-治理路径②H5写出侧盘点-Planck.md`：冒烟三例 energy/freq/optgrad，imp20214 `~/work/planck_h5inv_smoke/`）

| 类 | 定义 | 量 | 实证状态 |
|---|---|---|---|
| **A 双覆盖** | 文本+H5 两侧均有 | geometry（多帧+current 别名）；orbitals（punch+H5 latest_scf 双侧） | 双通道逐值一致（WP2 互证 9/9，判据 5e-7 = F12.6 半 ulp） |
| **B 仅文本待入 H5**（治理主战场，按 A 线消费需求 opt/freq/TS/IRC 排序） | 文本侧实存，H5 侧 ABSENT | ① energy（**嵌套链缺口，v1.1 改判见下**）、③ hessian、⑤ thermo、⑥ TDDFT 激发量（写路径实存、触发态待验；pending#44 补齐 `[tddft_soc_matsoc]`/SOCME 显式矩阵元表与 SOC-SI 81 态表结构化字段，文本侧新覆盖面）、⑦ 溶剂激发态量、⑧ IRC 中间量（无实证 fixture，推断仅文本，待盘点） | hessian/thermo=**真新建面**（source/ 树与 UniMoVib 库内均无任何 H5 写路径）；scf/energy、optimization、frequency、tddft 四类在 v1 所据 fixture `run.bdfh5` 中 `/results` ABSENT 系**嵌套链 harness 形态伪象**（见改判①②） |
| **C 仅展示** | 声明不机读 | irrep 标签等 | 结构性不进注册表 |

**v1.1 改判（阶段1盘点实证，两处推翻 v1 口径）**：

1. **energy 非"仅文本"**：非嵌套 single-point 下 Fortran 写出健康——`/results/energy/total_energy_hartree` + `/results/scf/*`（`BDFScfResult-v1.0` schema_version + producer_module=scf，冒烟 -75.58580998 在档；写点 scf.F90:1601→`bdf_scf_hdf5.F90`）。**真缺口=嵌套 opt 链中 SCF 在子进程**（BDF_H5_NESTED_MAIN=1 设计性 skip，架构性）。**阶段2 已落地父侧收口镜像（D3-B 案 B）**：`bdf_scf_h5_write_energy_mirror` 挂两处 read-site（bdfopt_bdf.F90 / bdf_dlfind_util.F90），把文本通道 energy 镜像入 `/results/energy`（attrs：schema_version=BDFScfResult-v1.0、producer_module=scf、result_role=parent_readsite_mirror）；`/results/scf` 仍由子侧 scf writer 独占，父镜像不伪造 converged/n_iterations。嵌套链 energy 自此**由"仅文本"转"镜像覆盖"**：数值为权威，scf 收敛元数据维持文本侧。
2. **gradient 已有健康权威通道**：`/legacy/egrad/current`（`bdf_egrad_hdf5.F90`，producer/state/update_count/owner_context_id 属性齐备），父侧 read-site 镜像一直健康（非嵌套冒烟与 12-23 fixture 均 update_count=6 全精度）。v1 把 EGRAD `ierr=1001`×6 记作"写路径存在但失败"系误读——**全部来自嵌套子链 grad 模块的设计性 skip**（child grad_drv.F90:168/177，P5 hardening：子进程禁碰父持有 bdfh5 防 EOA 截断），非父侧失败。消费侧接通即可"入注册表"，无 BDF 侧工作。
3. **freq**：写路径**完整存在且 schema 化**（UniMoVib 库内 `bdf_unimovib_hdf5.F90`：`/results/frequency/*` 九组数据集 + `BDFFrequencyResult-v1.0` + producer_module=unimovib + 单位属性）。v1 记 `ierr=1` 为"待深挖"已钉死：**同进程双开+文件锁标志失配**——unimovib.x 的 startpgm 以禁锁 fapl（`H5Pset_file_locking(fapl,0,0)`，hdf5_c_api.c:117）持有 bdfh5 ctx 句柄，库内 writer 再以 `H5Fopen(RDWR, H5P_DEFAULT)`（默认开锁）二次打开同一文件，HDF5 判 "file locking flag values don't match"（drv.log:648 实证）。**阶段2 已落地 F2a 触发修复**（pending#41 D2）：unimovib_drv 进分析前 `bdf_context_hdf5_close`、写完 `bdf_context_hdf5_open`，复用 sysutil close/reopen 纪律；单写者模型未动。

**盘点纪律**：须区分"**写路径不存在**"vs"**写路径存在但未触发/失败**"——
- EGRAD mirror write `ierr=1001`（optgrad `run.out.tmp` 6 处）＝`BDF_H5_ERR_DISABLED`（hdf5_util.F90:16），**v1.1 改判**：全部来自嵌套子链 grad 的设计性 skip（best-effort 镜像在 `bdf_egrad_h5_available()=false` 时静默跳过），父侧 read-site 镜像健康。
- UniMoVib 写 HDF5 `ierr=1`（freq `drv.log:648`）根因已钉（同进程双开+锁标志失配，见改判③），F2a 修复已落地。

## 三、互证判据机制（CI 化，基座 `test_wp2_hdf5_xcheck` 模式）

1. **判据随格式走，不手工分级**：`tol(通道对) = 两侧中较粗打印格式的半 ulp`，由测试 helper **`parse_format_tolerance`** 从 format 字符串推导（`bdf_output_parser.tolerance`），fixture 不再散落硬编码。
   实证锚点（WP1_REPORT.md:24）：run.hess 全精度 ↔ FFX 7e-10 ↔ CHECKDATA 4.8e-7（6 位）↔ BDFOPT 4.8e-5（4 位）——4.8e-5 是打印舍入半 ulp 非算法漂移，是"判据随格式走"的证据，**不是放宽理由**。
2. **同格式同值重印（回显类）收紧为字符串相等**；频率(cm⁻¹)/热化学按各自格式同理。
3. **单位归一**：互证断言前强制单位归一（bohr/Å、Hartree），schema 显式钉单位字段——几何失配的下一个形态大概率是单位。
4. **CI 断言"mirror 写成功"而不只"值一致"**：每条互证测试须同时断言镜像写无失败事件（`mirror_write_failures == 0`）或失败已显式告警。
5. **xuanyuan rotated 标注（两阶段，最小 diff）**：阶段一（现状）parser 不依赖新标记（`_select_bohr` 结构锚点已并，f621f1001）；阶段二待 BDF 打印侧在 Cartcoord header 行尾落标注（如 `Cartcoord (symmetrized/rotated; not persisted)`、回显块 `... (input echo)`），落地后新标记为首选锚点、结构锚点降兜底；不破坏行首 token、不改块名。

## 四、legacy 回退规则（预-②）

`schema_version` 缺失 = legacy 文件 → 读回按 legacy 口径，**不批量误报**：legacy 几何仍走 A 类互证（punch 锚点），B 类量维持 text-fallback，不因元数据缺席而拒绝数据。

## 五、维护操作

- 新关键量入 A 类：路径②落地 HDF5 写出 + 读回测试 + 本矩阵 PR 更新（一处改动，勿另开清单）。
- 发现新 mirror ierr 形态：扩 `patterns.py` 提取正则 + 本文件登记 + fixture 样例行号。
- 判据变更：只改 format 推导输入，不改断言结构（防"放宽"伪装）。
