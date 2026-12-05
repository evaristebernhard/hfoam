# HFOAM：Windows 文件副本与 WSL 运行说明

## Windows 文件位置

完整副本位于：

```text
C:\Users\chaoy\Projects\hfoam
```

这里包含源码、三阶段算例模板、`.openfoam/` 本地 Linux 运行库，以及 `runs/reference/` 历史计算结果和资料。

## Windows 能做什么

- 用资源管理器浏览、备份项目和查看 PDF、CSV、Excel、Markdown。
- 用 VS Code 打开整个 `hfoam` 目录编辑源码、算例字典和文档。
- 用 ParaView、Excel 等 Windows 软件查看导出的结果文件。

`.openfoam/bin/` 中的求解器是 Linux ELF 可执行文件，不能直接在 PowerShell 或 CMD 中运行；需要通过 WSL Ubuntu。

## 运行方式

推荐把 `/home/ubuntu/hfoam` 作为 WSL 计算工作副本，在 WSL 终端执行：

```bash
cd /home/ubuntu/hfoam
source env.sh
./run.sh neq neq-smoke --test
```

其他阶段的短测试：

```bash
./run.sh eq eq-smoke --test
./run.sh stage2 sst-smoke --test
./run.sh stage3 moving-smoke --test
```

也可以从 WSL 访问 Windows 副本：

```bash
cd /mnt/c/Users/chaoy/Projects/hfoam
source env.sh
./run.sh neq windows-smoke --test
```

但 OpenFOAM 会产生大量小文件，直接在 `/mnt/c`（Windows NTFS）上计算通常比在 WSL 自己的 Linux 文件系统中慢。因此长时间计算建议在 `/home/ubuntu/hfoam` 中运行，Windows 副本用于浏览、编辑、备份和结果查看。

## 两份目录的关系

当前迁移采用“Windows 完整副本 + WSL 计算副本”的方式，**不是自动双向同步**。两边独立修改同一个文件时可能产生版本分叉。建议确定一边为当前编辑源，再把修改同步到另一边；不要在两个目录同时启动同名算例。

从 WSL 将最新文件补到 Windows 副本（不会删除 Windows 侧多出来的文件）：

```bash
rsync -a /home/ubuntu/hfoam/ /mnt/c/Users/chaoy/Projects/hfoam/
```

## GitHub 同步范围

`.gitignore` 已排除 `.openfoam/` 和 `runs/`。因此提交 GitHub 的是源码、模板、脚本和说明，不包含本机编译产物与大型计算归档。Windows 完整副本仍保留这些本地文件。
