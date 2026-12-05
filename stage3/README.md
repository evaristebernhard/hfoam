# 第三阶段：SST 动网格

第三阶段沿用第二阶段的 `kOmegaSST` 湍流和双温非平衡输运方程，并让整个计算域网格沿 `y` 方向作正弦往复平移。

## 运行与检查

```bash
# 先试跑 0.25 μs（写出 1 帧）
./run.sh stage3 moving-test --test

# 或运行默认 15 μs
./run.sh stage3 moving-15us
```

检查动网格求解器是否启用，以及动网格坐标和通量场是否写出：

```bash
grep 'Selecting motion solver' runs/moving-test/log.hy2DyMFoamStage23
ls runs/moving-test/2.5e-07/polyMesh/points runs/moving-test/2.5e-07/meshPhi
```

日志中应看到选用 `solidBody`。每个保存时刻的网格节点坐标保存在 `<时刻>/polyMesh/points`，网格运动引起的面通量为 `<时刻>/meshPhi`。参考算例运行至 9.75 μs，网格 `y` 向位移统计记录在 [time_statistics.csv](../runs/reference/stage3/tables/time_statistics.csv) 的 `mesh_dy_m` 列。

## 动网格参数说明

| 文件 | 作用与关键设置 |
| --- | --- |
| [constant/dynamicMeshDict](constant/dynamicMeshDict) | `oscillatingLinearMotionCoeffs` 中 `amplitude (0 5e-6 0)` 为三向位移幅值（单位 m，当前沿 `y` 轴振幅 5 μm）；`omega 628318.5307179586` 为角频率（rad/s，对应周期 10 μs）。 |
| [0/U](0/U) | `wedge` 边界采用 `movingWallVelocity`，使无滑移壁面速度随网格运动更新。 |
| [0/omega](0/omega) | 这是 SST 湍流模型的比耗散率场，与 `dynamicMeshDict` 里的运动角频率 `omega` 是两个概念。 |
| [system/blockMeshDict](system/blockMeshDict) | 定义 0 时刻的初始网格，计算过程中每步节点坐标由动网格求解器更新。 |
| [constant/transportProperties](constant/transportProperties) | 组分湍流扩散控制参数 `turbulentSchmidtNumber`（当前为 `0.7`）。 |

## 源码位置与编译

- 主程序：[solver/hy2DyMFoam.C](solver/hy2DyMFoam.C) 创建动态网格（`createDyMFields.H` 中的网格加密指标仅在使用 `dynamicRefineFvMesh` 时启用）。
- 时间推进：[solver/hy2DyMFoam_solver.H](solver/hy2DyMFoam_solver.H) 在每步先调用 `mesh.update()` 更新网格，再求解流体与化学方程。
- 编译依赖：[solver/Make/options](solver/Make/options) 直接引用 `stage2/solver/` 中的方程，[solver/Make/files](solver/Make/files) 生成目标为 `hy2DyMFoamStage23`。仅修改幅值或频率时只需改字典；修改 `mesh.update()` 附近代码或在 `stage2/solver/` 中改了方程后，需在完整开发环境中重新编译：

```bash
wmakeLnInclude stage2/solver/BCs
wmake stage3/solver
```
