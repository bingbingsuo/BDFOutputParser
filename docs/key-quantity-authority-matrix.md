# 关键量权威源覆盖矩阵 v1

> 治理框架：关键数据权威源治理任务书 v1（2026-12-23，wolfbing 立项，Leonard 科学审通过）
> **唯一 home**：本文件（`docs/key-quantity-authority-matrix.md`，BDFOutputParser 仓）。
> 关键量注册表的唯一权威清单在此维护，PR 审阅变更，禁止散落副本。
> **维护者**：bdfherm（随 A 线执行池）；B 类迁移优先级变更须 task book 关联单确认。

## 一、权威分层声明（parser 策略 = `AUTHORITY_POLICY = "hdf5-first-text-fallback"`）

| 层 | 通道 | 角色 | 纪律 |
|---|---|---|---|
| 权威层 | HDF5（`.bdfh5`，BDFCoreState schema） | **已注册关键数值的唯一权威**；schema 版本化、可校验 | 覆盖决定权威：对已入注册表的量权威跟随覆盖，不跟随愿景 |
| 锚点层 | punch（`.datapunch`/`.optgeom` 读回） | 读回锚点（Fortran 顺序文本，语义稳定） | 预-②规则：**H5 为主、punch 仅锚点**；失配=硬告警；**不用 mtime 定胜负**；punch 截断→解析失败→显式 degraded，回退 H5-only |
| 展示层 | output（`.out`/`.out.tmp` 打印） | 人读展示 | **解析器/自动化不得以 output 为数值权威** |

- **fallback 口径**：HDF5 缺失时 text-fallback 是**优先级**不是**调和**——两者不冲突。"不许调和"指双通道值失配时如实记录、不许抹平，不禁止 fallback。
- **退化可见性**：HDF5 mirror-write 失败（ierr≠0）必须告警（`MirrorWriteEvent` + `diagnostics["mirror_write"]` + `quality["mirror_write_failures"]`），否则 HDF5-first 静默退化回 text、权威层名存实亡。

## 二、覆盖矩阵（依据 WP2_H5_REPORT.md:73-76、WP1_REPORT.md:58-59、optgrad fixture `run.bdfh5` 699KB 实测）

| 类 | 定义 | 量 | 实证状态 |
|---|---|---|---|
| **A 双覆盖** | 文本+H5 两侧均有 | geometry（多帧+current 别名）；orbitals（punch+H5 latest_scf 双侧） | 双通道逐值一致（WP2 互证 9/9，判据 5e-7 = F12.6 半 ulp） |
| **B 仅文本待入 H5**（治理主战场，按 A 线消费需求 opt/freq/TS/IRC 排序） | 文本侧实存，H5 侧 ABSENT | ① energy、② gradient、③ hessian、④ freq、⑤ thermo、⑥ TDDFT 激发量、⑦ 溶剂激发态量、⑧ IRC 中间量（无实证 fixture，推断仅文本，待盘点） | scf/energy、optimization、frequency、tddft 四类在 fixture `run.bdfh5` 中 `/results` **HDF5_ABSENT**（fail-closed，不编造） |
| **C 仅展示** | 声明不机读 | irrep 标签等 | 结构性不进注册表 |

**盘点纪律**：须区分"**写路径不存在**"vs"**写路径存在但未触发/失败**"——
- EGRAD mirror write `ierr=1001`（optgrad `run.out.tmp` 6 处）属**后者**：写路径存在但失败/被跳过，修复触发条件可能远便宜于新建写路径（路径②立项前先盘点 BDF_H5_METADATA / BDF_H5_OPTGEOM_PRIMARY env 钩子）。
- UniMoVib 写 HDF5 `ierr=1`（freq `drv.log:648`）同属后者。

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
