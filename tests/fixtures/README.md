# 溶剂化激发态真值夹具

## 本次实跑：`solvent_h2o_tddft`

2026-12-17 在 imp20214 实际运行；运行前检查 Python orchestrator 进程为空。
进程列表中仅有历史 `bash ... while pgrep ...` 等待器，不将它们误认作正在运行的回归。
未找到可复用的 `/tmp/parser_gt_aniline_h2o_tddft.out`，故独立运行水小体系。

- 分子 H2O，溶剂 H2O（打印为 WATER）；B3LYP/STO-3G，单重态吸收，3 根。
- 原生 `$TDDFT`，`SolNeqLR`；`$SCF` 中 `Solvent` 在 `SolModel` 前，模型 IEFPCM。
- 引擎源码 HEAD（只读查询）：`302385737ecdfd73ac4fe83e7ffff86d47163d85`。
- 编译配置：`ifx` / `icx` / `icpx`，sequential MKL，HDF5 1.12.3，int64，OpenMP；
  输出记录包含 `-O2`。未重新编译或修改引擎仓库。
- 指定构建二进制目录：`~/work/bdf-pkg-full/build/bin`。
  driver 使用安装布局 `BDFHOME=~/work/bdf-pkg-full/build/bdf-pkg-full`。
  核实两处 `tddft.x` SHA256 完全相同：
  `99736ccdb253499ebd0cb8036ef9eef4d0d2cbbfd87c55d0c6b36f5d7253ad63`。
- `OMP_NUM_THREADS=1`、`OPENBLAS_NUM_THREADS=1`、`MKL_NUM_THREADS=1`，串行进程；
  `OMP_STACKSIZE=256M`，`ulimit -s unlimited`，`BDF_H5_CHKFIL_PRIMARY=1`。
- 工作目录 imp20214 `/tmp/parser_gt_water_eQ0Ois`，scratch 为其 `scratch/`；
  `.bdfh5` 实际生成，大小 255216 字节。日志中的 `Load data ... from chkfil`
  为引擎历史打印，不据此改写本次设置的环境变量。
- 命令：`timeout 240 python3 "$BDFHOME/sbin/bdfdrv.py" -tmpdir "$BDF_TMPDIR" -keeptmpdir -r parser_gt_h2o_tddft.inp`。
- driver 返回 0；完整输出末尾含 `Congratulations! BDF normal termination`。
- 完整原始输出保留在 imp20214 和本地 `/tmp/parser_gt_h2o_tddft.out`；SHA256：
  `2e6d34515fa0706411ba432e6799262c9b3d4d9b2715b6df29ef58ac491a39af`。

入库输入 `solvent_h2o_tddft.inp` 与运行输入相同。
入库输出是**真实输出节选**，不是完整日志：只选取输入、溶剂初始化、LR 初始化、
逐根结果、汇总表和正常终止行，从而移除用户目录、编译主机和绝对路径等环境信息。
仅增加首行夹具说明并去掉行尾空格；保留数值、单位和行内列顺序。

完整输出 → 夹具裁剪映射（原始行号；按此顺序拼接，前置一行说明）：

| 完整输出行 | 内容 |
| --- | --- |
| 83–117 | 原生输入回显 |
| 518–524 | IEFPCM / WATER / 静态与光学介电常数 |
| 755–765 | 溶剂初始化上下文 |
| 835–844 | PCM Linear Response 初始化 |
| 1065–1100 | 逐根 `w=` / `f=`、CV、`List of excitations` 和跃迁偶极矩 |
| 1148 | 正常终止标记 |

夹具第 65/68/71 行：`Te=omega=11.8857/14.1161/14.7263 eV`，
`f=0.0025/0.0000/0.0639`。本次运行没有 SOC 打印，故没有 `soc_splitting`。
此最小基组仅用于打印格式和契约真值，不是高精度水吸收谱基准。

## 既有真实 SOC 样本：`solvent_soc_si.out`

读取 imp20214 `/tmp/solvent_reg/test135/test135.log` 第 24202–24287 行；
前置一行夹具说明并去掉行尾空格。没有重新运行这一较大体系，也没有改动其输出数值。
该回归输入为含 Hg/I 的溶剂化体系，使用 ddCOSMO、用户介电常数 20、
CAM-B3LYP、sTDDFT、Breit–Pauli `hsoc 10`、`isoc 2`、`ifgs 0`。
**它不是上述 H2O/IEFPCM 算例的 SOC 结果。**

旧日志构建记录是 `git_commit=UNKNOWN`、release，BDFHOME 指向既有
`~/work/bdf-solvent-input-fix/build/bdf-pkg-full`；不能追认其引擎提交或线程配置。
其职责仅为已发生打印的真实 SOC 格式/数值样本，不充当本次当前构建的 SOC 科学验收。

该表有 12 根；前四根打印同样的 `1.4821 eV`，但末列是
`0.00 / 0.02 / 0.21 / 0.53 cm^-1`，适合验证不从舍入 eV 推导分裂。
第 76 行起为汇总数值，第 74 行明确打印 `(cm^-1)`。

另以只读方式核对当前引擎：

- `source/tddft_props/tddft_soc_subs.F90` 的 `tddft_soc_prt`；
- `source/tddft_props/tddft_soc_closed.F90` 的有对称性 SOC 表。

两者末列均为 `(egcou(i)-egcou(1))*aucm`；相邻 `dE` 列则是
`(egcou(i)-ipa(i))*auev`。契约明确两者不等价。
有对称性 SOC 行的单测为依据该打印格式写的**合成样本**，不伪称另一次真实运行。

## 测试约定

直接读取仓库夹具，不依赖远端文件、引擎安装或网络。
来源行号针对实际送入 Parser 的夹具；完整日志的原始行号只在本说明中保存。
正例与未知字段/真实零值断言见 `../test_solvent_excited_states.py`。


## pending#44 新增夹具（2026-12-24，fix/socme-isf-20261224）

### 真跑完整日志：`extadf1_h2co_tadf_soc_spinflip_b3lyp_3_21g.log`

W1 激发态验证批次 EX-TADF-1 的真跑产物（H2CO TADF SOC spin-flip，
B3LYP/3-21G，`hsoc 2` + 三段 `$tddft`：isf=0 / isf=1 / nfiles=2 isoc=2），
原文复制自运行工件目录 `artifacts/EX-TADF-1/`，未做任何修改
（完整日志，含时间戳与主机路径；测试只做结构断言，不比对环境信息）。
覆盖：双 `$tddft` 模块 isf 头部读取（isf=0 模块 20 根单重态、isf=1 模块
20 根三重态）、`*** List of SOC-SI results ***` 81 态表（Gs/S+/So 自旋
特征、贡献百分比、N-th 态对序号、Esf/dE 列、(cm^-1) 分裂列）。

### 合成样本：`socme_matsoc_isoc3.out`

`[tddft_soc_matsoc]` 显式 SOC 矩阵元表的**合成样本**：逐字按
`source/tddft_props/tddft_soc_subs.F90` `tddft_soc_matsoc` /
`tddft_soc_matsoc_single` 的 write 格式构造（`SocPairNo. = N SOCmat =
< f i s |Hso| f' i' s' > Dim = d d'` 头与 `(x,2f5.1,4F18.10)` 元素行，
以及 `No. of spin-free states/pairs` 汇总行），外面包一层 `$tddft
isoc 3` 输入回显 + `Start running module tddft` 以覆盖模块头部回显
读取路径。仓库内暂无 isoc=3 真跑日志，不伪称真实运行；数值为格式
保真用的占位值。
