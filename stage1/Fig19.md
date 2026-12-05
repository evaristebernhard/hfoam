# Wu 等人 (2025) 图 19 近壁温度对照

这一步对应论文第 12 页的 **Fig. 19（Case 1、Ma = 7、NEQ、y = 0.1 mm）** 蓝色曲线：横轴为沿壁距离 `x`，纵轴为平动温度（对应本算例的 `Tt`）。相关文献见 [Wu_Effect_of_Thermal_NonEquilibrium_2025.pdf](../runs/reference/materials/Wu_Effect_of_Thermal_NonEquilibrium_2025.pdf#page=12)。

## 工况与算例对应关系

论文第 4 页表 1 的 Case 1 参数与 [stage1/NEQ/](NEQ/) 模板中的设置如下：

| 物理量 / 设置 | 论文 Case 1 条件 | 对应文件 |
| --- | --- | --- |
| 静压与初温 | 101325 Pa，Tt = Tv = 300 K | `0/p`、`0/Tt`、`0/Tv`（`internalField`、`inlet`、`top`） |
| 来流速度 | Ma = 7，33° 楔角 | `0/U`，贴壁坐标下约为 `(2399.054 -1557.964 0)` m/s |
| 预混组分 | 化学计量 H2–空气 | `0/H2`（0.028521）、`0/O2`（0.226362）、`0/N2`（0.745117） |
| 双温模型 | 独立平动与振动温度 | `constant/thermophysicalProperties`、`constant/chemistryProperties`（`rateMode nonequilibrium`） |
| 网格与时间 | 6 mm × 3 mm | `system/blockMeshDict`（94 × 47 单元）、`system/controlDict`（步长 2 ns，总长 15 μs） |

## 提取近壁温度曲线

### 方法 A：直接从已算好的 15 μs 归档场提取（最省时）

运行下面的命令，脚本会把 `runs/reference/stage1/NEQ/` 的 15 μs 结果复制到 `runs/fig19-ref-<时间戳>/`，再用 [sampleFig19](sampleFig19) 字典取样（不会改动原始归档）：

```bash
./run.sh fig19
```

### 方法 B：从零重算后再提取

```bash
./run.sh neq fig19-neq
./run.sh fig19 runs/fig19-neq
```

两种方式都会在对应算例目录的 `postProcessing/Fig19/<时刻>/` 下生成 `nearWall_Tt.csv`。`sampleFig19` 把测线设在离壁 `wallDistance 1e-4`（0.1 mm），采用 `cell` 插值读取经过的 94 个单元；由于当前网格在 `y` 方向约 63.8 μm，这一排单元中心实际位于 `y = 0.095745 mm`。输出的 CSV 共 95 行（1 行表头 + 94 个测点），前几个点应为 300 K。

## 在 Excel 中生成对照图

1. 打开 [Fig19_对照.xlsx](Fig19_对照.xlsx)，“对照图”页面默认只显示论文蓝线和 `0 / 94` 个取样点。
2. 用 Excel 或文本编辑器打开新生成的 `nearWall_Tt.csv`，复制 `A2:B95` 两列数据（`x` 单位 m，`Tt` 单位 K）。
3. 切到工作簿的“本次取样”页面，粘贴到 `A2` 起始位置（C 列会自动把 `x` 乘以 1000 换算为 mm）。
4. 切回“对照图”页面，确认右上计数变为 `94 / 94`，即可看到橙色虚线与论文蓝线叠加对比。论文蓝线的数字化坐标文件在 [Wu_Fig19_digitized.csv](../runs/reference/stage1/tables/03_paper_comparison/Wu_Fig19_digitized.csv)。

## 预期对照结果

| 对比指标 | 论文图像读数 | 本算例 NEQ (15 μs) |
| --- | ---: | ---: |
| 首次升至 1000 K 的位置 | 约 0.54 mm | 约 0.79 mm |
| 首次升至 2500 K 的位置 | 约 1.24 mm | 约 0.95 mm |
| `x = 2–6 mm` 区间平均温度 | 约 3235 K | 约 3206 K |

下游（2–6 mm）平均温度相差约 29 K，但起爆升温位置存在偏差。主要原因是论文采用 4 μm / 2 μm 加密网格和 HLLC–HLL 通量格式，而本工程模板为 63.8 μm 网格与 Kurganov 格式（见 [NEQ/system/fvSchemes](NEQ/system/fvSchemes)），且原论文 Fig. 19 未明确给出取样时刻。完整分析见 [Wu_论文数据对照.pdf](../runs/reference/stage1/Wu_论文数据对照.pdf)。
