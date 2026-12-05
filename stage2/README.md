# 第二阶段：SST 固定网格

第二阶段在第一阶段双温非平衡模型的基础上加入 `kOmegaSST` 湍流模型，底部 `wedge` 改为无滑移固定壁面，网格保持固定不变。

## 运行与检查

```bash
# 先试跑 0.25 μs（写出 1 帧）
./run.sh stage2 sst-test --test

# 或运行默认 15 μs
./run.sh stage2 sst-15us
```

运行完成后，用日志确认湍流模型已正确启用：

```bash
grep kOmegaSST runs/sst-test/log.hy2FoamStage23EvFlux
```

日志中应包含 `Selecting RAS turbulence model kOmegaSST`。输出时刻目录中除了 `Tt`、`Tv` 外，还可以查看湍动能 `k`、比耗散率 `omega`、湍流黏度 `nut` 与湍流热扩散 `alphat`。已有参考算例运行至 9.5 μs，统计表见 [runs/reference/stage2/tables/](../runs/reference/stage2/tables/)。

## 主要参数文件

| 文件 | 作用与关键设置 |
| --- | --- |
| [constant/turbulenceProperties](constant/turbulenceProperties) | 设置 `simulationType RAS;` 与 `RASModel kOmegaSST;`。 |
| [constant/transportProperties](constant/transportProperties) | `transportModels` 下的 `turbulentSchmidtNumber` 控制组分湍流扩散，当前值为 `0.7`。 |
| [0/k](0/k)、[0/omega](0/omega) | 湍动能（m²/s²）与比耗散率（s⁻¹）。调整来流湍流度时改 `inlet`、`top` 和 `internalField`。 |
| [0/nut](0/nut)、[0/alphat](0/alphat) | 湍流黏度与湍流热扩散。壁面湍流普朗特数在 `0/alphat` 的 `wedge` 边界下，当前 `Prt 0.85`。 |
| [0/U](0/U) | `wedge` 边界改为无滑移固定壁面（`fixedValue` 为 `(0 0 0)`）。 |
| [constant/thermoH2AirRRHO](constant/thermoH2AirRRHO) | 各物种 `transport.constant` 下给出分子黏度 `mu`、导热系数 `kappa` 与振动导热系数 `kappave`。 |

## 源码位置与编译

- 入口与时间步循环：[solver/hy2Foam.C](solver/hy2Foam.C)、`hy2Foam_createFields.H`、`hy2Foam_solver.H`。
- 湍流扩散项所在方程：[solver/eqns/](solver/eqns/) 目录下的 `YEqn.H`（读取 `turbulentSchmidtNumber`）、`eEqnViscous.H` 和 `evEqnViscous_SingleTv.H`（调用 `turbulence->alphat()`）。
- 编译目标见 [solver/Make/files](solver/Make/files)，输出为 `hy2FoamStage23EvFlux`。注意第三阶段共用这一套输运方程头文件，如果修改了 `stage2/solver/eqns/`，第二、三阶段的两个求解器都需要重新编译。

在完整 OpenFOAM v1706 / HyStrath 开发环境中，从仓库根目录编译：

```bash
wmakeLnInclude stage2/solver/BCs
wmake stage2/solver
```
