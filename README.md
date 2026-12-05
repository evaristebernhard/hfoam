# HFOAM 氢空气非平衡斜爆轰三阶段算例

本项目包含基于 OpenFOAM v1706 / HyStrath 的三阶段氢–空气斜爆轰算例、修改后的求解器源码和运行脚本。当前完整工作目录还附带 Ubuntu 24.04 x86-64 下编译好的求解器与历史参考结果；注意：`.openfoam/` 和 `runs/` 被 Git 忽略，GitHub 版本只同步源码、算例模板和文档。

## 目录结构

```text
.
├── env.sh              # 设置求解器与库路径（供手动执行命令时 source）
├── run.sh              # 一键复制模板、建网格、跑算例与提曲线
├── stage1/             # 第一阶段模板：层流单温 EQ 与双温 NEQ，以及 Fig. 19 对照工具
├── stage2/             # 第二阶段模板：k-omega SST 固定网格
├── stage3/             # 第三阶段模板：k-omega SST 动网格（y 向简谐平移）
├── runs/
│   ├── reference/      # 归档的参考结果、统计表、报告和原始文献（只读参考）
│   └── ...             # 你新建的算例都会跑在这里
└── .openfoam/          # 预编译的 blockMesh、三个求解器、动态库及上游补丁
```

`stage1/`、`stage2/`、`stage3/` 是干净的算例模板和对应 C++ 源码，平时不要直接在模板里运行计算。实际运行都会把 `0/`、`constant/`、`system/` 复制到 `runs/` 下的新目录里执行。

## 快速上手

所有命令在仓库根目录下用 Bash 执行，不需要手动敲一长串环境变量。

1. 先跑一个 0.25 μs 的短测试（只写出一帧，几十秒内结束），确认环境正常：

```bash
./run.sh neq test-neq --test
```

2. 如果要修改边界条件或网格再算，先只初始化目录，改完参数后再执行：

```bash
./run.sh stage2 my-sst --init
# 修改 runs/my-sst/ 下的 0/、constant/ 或 system/ 文件
./run.sh exec runs/my-sst
```

3. 不加 `--test` 或 `--end` 时，按模板默认配置（`15 μs`）完整计算：

```bash
./run.sh neq full-neq
```

4. 直接从归档的 15 μs 计算场提取 Wu 等人论文 Fig. 19（`y = 0.1 mm`）的近壁温度曲线，或对你刚算完的目录提取：

```bash
./run.sh fig19
./run.sh fig19 runs/full-neq
```

## 三个阶段的算例与求解器

| 命令目标 | 模板目录 | 求解器 | 说明 | 详细文档 |
| --- | --- | --- | --- | --- |
| `eq` | `stage1/EQ/` | `hy2Foam` | 单温热平衡模型（自动加载 `.openfoam/eq/`） | [第一阶段说明](stage1/README.md) |
| `neq` | `stage1/NEQ/` | `hy2Foam` | 双温热化学非平衡（`Tt` 与共用 `Tv`） | [第一阶段说明](stage1/README.md) |
| `stage2` | `stage2/` | `hy2FoamStage23EvFlux` | 双温非平衡 + `kOmegaSST` 固定网格 | [第二阶段说明](stage2/README.md) |
| `stage3` | `stage3/` | `hy2DyMFoamStage23` | 双温非平衡 + `kOmegaSST` 动网格 | [第三阶段说明](stage3/README.md) |

如果需要自己跟做论文 Fig. 19 的曲线对比，参见 [Wu 论文图 19 跟做说明](stage1/Fig19.md)。

## 常改的参数在哪里

只列出日常调参最常碰到的文件，其余字典保持默认即可：

- **计算时间、步长、保存间隔**：`system/controlDict` 里的 `endTime`、`deltaT`、`writeInterval`（单位均为秒，默认 `15 μs`、`2 ns`、`0.25 μs`）。
- **计算域和网格密度**：`system/blockMeshDict` 的 `vertices` 和 `blocks`（默认 `94 × 47 × 1` 单元）。改完后需要重新运行 `blockMesh`。
- **来流温度、压力和速度**：`0/p`、`0/Tt`、`0/Tv`、`0/U`。算例采用贴壁坐标系（`x` 沿壁面、`y` 垂直壁面，来流相对 `x` 轴向下偏 33°）。改工况时通常需要同步修改 `internalField`、`inlet` 和 `top`。
- **来流组分**：`0/H2`、`0/O2`、`0/N2` 等 9 个物种质量分数文件，初始场和各来流边界的组分之和均应为 1。
- **湍流与动网格**：第二、三阶段在 `constant/turbulenceProperties` 选择 `kOmegaSST`；第三阶段在 `constant/dynamicMeshDict` 设置振动幅值 `amplitude` 与角频率 `omega`。

## 查看日志和结果

- **看报错与进度**：每个运行目录下都会生成 `log.blockMesh`（默认网格为 `4418` 个单元）和 `log.<求解器名>`。正常结束时日志末尾会打印 `End`；计算过程中可以用 `tail -f runs/<算例名>/log.hy2Foam` 实时查看。
- **用 ParaView 看流场**：`run.sh` 会在算例目录自动建好空的 `case.foam` 文件，直接在 ParaView 里打开它即可选择各时刻（如 `2.5e-07`）查看 `p`、`U`、`Tt`、`Tv` 等字段。
- **看历史归档数据**：第一阶段完整结果（到 15 μs）、第二阶段（到 9.5 μs）、第三阶段（到 9.75 μs）以及整理好的 CSV/Excel/PDF 报告和文献都在 [runs/reference/](runs/reference/)。

## 手动终端用法与源码编译

如果你不想通过 `./run.sh`，也可以自己在终端加载环境后直接调用 OpenFOAM 命令：

```bash
source env.sh
```

需要注意：在手动运行 `stage1/EQ` 算例时，必须把 `.openfoam/eq` 放到 `LD_LIBRARY_PATH` 最前面（`LD_LIBRARY_PATH="$WM_PROJECT_DIR/eq:$WM_PROJECT_DIR/lib" hy2Foam`），而用 `./run.sh eq` 或 `./run.sh exec` 时脚本会自动识别并处理。

各阶段 `solver/` 目录下保留了修改后的 C++ 源码。如果你改动了 C++ 代码，需在外部完整的 OpenFOAM v1706 / HyStrath 开发环境中用 `wmake` 重新编译，具体编译顺序见各阶段的 README。注意复制整个工程到其他位置时，务必连同隐藏目录 `.openfoam/` 一起复制。


## GitHub 版本管理边界

这个目录同时承担“源码仓库”和“本机计算工作区”两种用途，二者需要区分：

| 内容 | 本机完整目录 | GitHub 源码仓库 | 原因 |
| --- | --- | --- | --- |
| `stage1/`、`stage2/`、`stage3/` | 保留 | 纳入版本控制 | 算例模板、C++ 源码和模型设置 |
| `run.sh`、`env.sh`、README、补丁 | 保留 | 纳入版本控制 | 运行入口与开发说明 |
| `.openfoam/` | 保留 | 忽略 | 约 180 MB 的 Linux 预编译程序、动态库和上游源码包 |
| `runs/` | 保留 | 忽略 | 约 682 MB 的计算场、日志、CSV、图表、报告和参考文献 |

因此，**Windows 完整副本会包含运行环境和参考数据；单独从 GitHub clone 的源码副本不会自动带上它们**。不要把 `runs/reference/materials/` 中的论文或学位论文未经许可重新发布到公开仓库。

## 当前环境与检查状态

本机预编译运行环境为 Ubuntu 24.04.4 LTS / x86-64。执行 `source env.sh` 后，`blockMesh`、`hy2Foam`、`hy2FoamStage23EvFlux` 和 `hy2DyMFoamStage23` 均可定位，三个求解器的动态库依赖均已解析；`bash -n env.sh run.sh` 和 `./run.sh --help` 检查通过。

以上属于脚本与运行库检查，**不等于本次重新完成了三阶段数值计算**。首次换环境后仍建议先分别运行 `--test` 短算例，再启动长时间计算。

Windows 侧文件位置、WSL 使用方式和性能注意事项见 [README_WINDOWS.md](README_WINDOWS.md)。
