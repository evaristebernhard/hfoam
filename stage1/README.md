# 第一阶段：单温 EQ 与双温 NEQ

第一阶段在层流、滑移壁面（`wedge`）条件下对比两种热力学/化学反应处理方式：

- `EQ/`：单温热平衡模型。在 `constant/thermophysicalProperties` 中启用 `downgradeToSingleTemperature yes;`，在 `constant/chemistryProperties` 中设 `rateMode thermal`。
- `NEQ/`：双温热化学非平衡模型。启用 `downgradeToSingleTv yes;`（所有振动模态共用一个 `Tv`，与平动–转动温度 `Tt` 分开求解），设 `rateMode nonequilibrium`，并在 `constant/thermo2TModel` 中开启 `LandauTellerVT` 与 `wu2025ModeResolvedVT`。

两组算例的网格、初始场和来流边界一致。如果想直接复现 Wu 等人论文 Fig. 19 的近壁温度曲线，见 [Fig19.md](Fig19.md)。

## 运行方式

用脚本一键运行（推荐）：

```bash
# 先跑 0.25 μs 验证（约几十秒）
./run.sh neq neq-test --test
./run.sh eq eq-test --test

# 或按模板默认 15 μs 完整计算
./run.sh neq neq-15us
./run.sh eq eq-15us
```

如果要手动在终端运行（先在根目录执行 `source env.sh`）：

- 运行 NEQ 时，进入复制出来的算例目录后直接运行 `blockMesh` 和 `hy2Foam`。
- 运行 EQ 时，因为单温化学库与双温库同名，必须显式优先加载 `.openfoam/eq`：

```bash
blockMesh > log.blockMesh 2>&1
LD_LIBRARY_PATH="$WM_PROJECT_DIR/eq:$WM_PROJECT_DIR/lib" hy2Foam > log.hy2Foam 2>&1
```

## 核对运行模型

算例启动后可以通过日志前几行的标记确认实际加载的模型：

```bash
grep HFOAM_ runs/neq-test/log.hy2Foam | head -n 8
```

- **EQ 算例**会输出 `HFOAM_CVCVQCT_SINGLE_T_EQ` 和 `rates=thermal`。
- **NEQ 算例**会输出 `rates=nonequilibrium` 和 `HFOAM_WU2025_VT_ENABLED`，输出目录中可以同时对比 `Tt` 与 `Tv`。

两组完整计算结果和逐单元对比表已整理在 [runs/reference/stage1/tables/01_tables/](../runs/reference/stage1/tables/01_tables/)。

## 关键字典与源码说明

- 物种与反应数据：`constant/thermoH2AirRRHO` 和 `constant/hTCReactionsCVCVQCT`。注意其中的 `RRHO300` 使用 300 K、101325 Pa 作为物性标定参考态，修改来流工况时直接改 `0/Tt`、`0/Tv`、`0/p`，不要删掉参考态校验项。
- 化学速率排查：在 `constant/chemistryProperties` 的 `CVCVQCTCoeffs` 中加入 `writeRateAudit true;`，求解器启动时会输出诊断表 `hfoam_rate_audit.csv`。
- 主求解器源码：[solver/hy2Foam/hy2Foam.C](solver/hy2Foam/hy2Foam.C)（`hy2Foam_createFields.H` 负责场初始化，`hy2Foam_solver.H` 控制时间步内方程顺序，具体输运方程在 `eqns/`）。
- 非平衡化学库：[solver/strathChemistryModel/](solver/strathChemistryModel/)（`hfoamNoneq/` 实现 CVCV/QCT 速率，`chemistryModel/chemistry2Model/` 接入化学源项，单温分支改动记录在 [solver/EQ.patch](solver/EQ.patch)）。
- 能量弛豫库：[solver/relaxationTimeModels/](solver/relaxationTimeModels/)（`derivedVT/LandauTellerVT/` 实现振动–平动弛豫）。

## 重新编译（仅改源码时需要）

在加载了完整 OpenFOAM v1706 / HyStrath 编译环境的终端中，从仓库根目录执行：

```bash
wmakeLnInclude stage1/solver/hy2Foam/BCs
wmake stage1/solver/hy2Foam
wmake libso stage1/solver/strathChemistryModel
wmake libso stage1/solver/relaxationTimeModels
```

编译 EQ 专用化学库时，请在 `stage1/solver/` 的独立副本中执行 `patch -p1 < EQ.patch`，编译后再将生成的 `libstrathChemistryModel.so` 放入 `.openfoam/eq/`。
