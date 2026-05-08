# ibw_fast_test 算例报告

本文档依据目录内 Scheme 入口与参数文件整理，便于复现与撰写论文/报告中的「算例说明」。

---

## 1. 算例介绍

### 1.1 名称与入口

| 项目 | 说明 |
|------|------|
| 目录 | `ibw_fast_test/` |
| 主入口 | `test.ss`：仅 `(optload "cyclone.ss")`，实际参数均在 `cyclone.ss` |
| 参数文件 | `cyclone.ss`（`many-define` 宏批量定义常量与初值/回调） |

### 1.2 物理与数值模型（与文件一致）

- **PIC / 电磁粒子**：与 SymPIC（PSCMC 后端）主程序 `main.scmc` 联用；场推进与粒子推进由编译生成的内核完成。
- **环向几何开关**：`USE_TORI 1`，配合 `TORI_X0` 等用于环向相关几何与初场构造（见 `GET_INIT_B` 等对 `TORI_X0` 的依赖）。
- **“Cyclone” 参数块**：`cyclone.ss` 中 `eta_i`、`q_0`、`shat`、`epsilon_T`、`epsilon_B`、`tau` 等，与聚变等离子体环向几何中常见的无量纲标注一致，用于与环向模块或分析脚本对接（具体方程形式以仓库内对应内核与文档为准）。
- **初场与初粒子**：`USE_INIT_EXT_EB 1` 打开外场/初场初始化路径；`GET_INIT_B` 给出随 \(x\) 变化的 \(B\) 初值；`USE_INIT_V0 1`；`USE_NON_UNI_TEMPERATURE 1`、`USE_NON_UNI_DENSITY 1` 控制非均匀温度/密度初始化。
- **Vlasov 相关**：`USE_VLO 1`（Vlasov 算子开启）。

### 1.3 网格与并行（由参数与 `main.scmc` 逻辑确定）

- 基块尺度：`XMAX = YMAX = ZMAX = 4`（每个维度的块内格点块数，见 `cyclone.ss`）。
- Hilbert 曲线维数：`NUM_N_HILBERT = 3`，`NUM_N_HILBERT_DIMENSION = 3`。主程序中 `len_hilbert = 2^{NUM_N_HILBERT} = 8`，且在三维 Hilbert 模式下每个方向乘以 `len_hilbert`（见 `main.scmc` 中 `NUM_N_HILBERT_DIMENSION == 3` 分支）。
- **等效全局格点**：每维 `8 × 4 = 32`，即 **\(32^3\)**，与后处理得到的 `tmpEB` / `tmpJ` / `tmpEN` 数组形状 `(32, 32, 32, ·)` 一致。

### 1.4 时间与输出

- 时间步：`NUM_TIMESTEP 17`（主循环共 **17 次**迭代，仿真步号 `t` 为 `0 … 16`，与 `ibw.log` 中 `step=0` … `step=16` 一致）。
- 场/粒子量写出间隔：`NUM_DUMP_TIMESTEP 4`。仅当 `t` 满足 `remainder(t, NUM_DUMP_TIMESTEP) == 0` 时才进入写出分支，即 **t = 0, 4, 8, 12, 16**，共 **5 次** dump（与 `ibw.log` 中约 5 次 `outputing...` 一致）。
- **`tmpEB` 与 `tmpJ` / `tmpEN` 的时间片个数为何不同**：在 `main.scmc` 中，每次 dump 对同一 GAPSIO 文件 `tmpEB` 连续写入 **两帧**——电场在索引 `(* tsave 2)`，磁场在索引 `(+ (* tsave 2) 1)`；而 `tmpJ`、`tmpEN` 各写 **一帧**，索引为 `tsave`。因此 5 次 dump 后：`tmpEB` 含 **5×2 = 10** 个时间片（索引 `0 … 9`），`tmpJ` / `tmpEN` 各含 **5** 个时间片（索引 `0 … 4`）。这与「仿真 17 步」不矛盾：**17** 是推进次数，**10** 是 `tmpEB` 里存的时间片条数。
- **I/O 格式**：`GAPSIO_VERSION 2`；典型输出变量名为 `tmpEB`、`tmpJ`、`tmpEN` 等，需先按进程分片合并后再用 `cgapsio` 读入（见同目录 `postprocess.py`）。

### 1.5 一次参考运行环境（摘自 `ibw.log`）

- MPI 进程数：**4**（`rank 0`–`3`）。
- 重叠区：`overlap=2`。
- 命令行形式类似：`sympic test.ss`（在已配置 `STDLIB` 与可执行路径的前提下）。

---

## 2. 算例配置

下列参数均来自 `cyclone.ss` 中 `many-define` 的**最终生效**定义（注意：文件中前半部分出现的 `DELTA_X/Y/Z` 会被后面的定义覆盖）。

### 2.1 空间步长与归一化常数

| 符号 | 值 | 备注 |
|------|-----|------|
| `DELTA_X`, `DELTA_Y`, `DELTA_Z` | `1.0` | 网格归一化步长（覆盖前面的 3.0 / 1.111 / 111.1） |
| `REAL_DX` | `1e-3` | 物理尺度参考 |
| `REAL_NE` | `1e20 × DELTA_X³` | 密度相关 |
| `REAL_ME`, `REAL_E`, `REAL_C` | 电子质量、元电荷、光速 | SI |
| `DT` / `DELTAT` | `0.5` | 时间步参数 |
| `REAL_DT` | `REAL_C * DT` | |

### 2.2 粒子负载

| 符号 | 值 |
|------|-----|
| `NPG0` | `1024`（每格点宏粒子数相关） |
| `EI_SCALE` | `1` |
| `NPG1`, `NPM0`, `NPM1` | 由 `NPG0`、`CONST_E_DENSITY` 导出 |

### 2.3 域与分解

| 符号 | 值 |
|------|-----|
| `XMAX`, `YMAX`, `ZMAX` | `4` |
| `NUM_N_HILBERT` | `3` → `len_hilbert = 8` |
| `NUM_N_HILBERT_DIMENSION` | `3` |
| `HILBERT_DIR` | `1` |
| `NUM_MULTI_STEP_SORT` | `4` |

### 2.4 时间推进与 dump

| 符号 | 值 |
|------|-----|
| `NUM_TIMESTEP` | `17` |
| `NUM_DUMP_TIMESTEP` | `4` |
| `NUM_SPEC` | `1` |

### 2.5 物理模块开关（节选）

| 符号 | 值 | 含义（简要） |
|------|-----|----------------|
| `USE_TORI` | `1` | 环向几何相关 |
| `USE_KGM` | `0` | KGM 模块关 |
| `USE_DM` | `0` | |
| `USE_REL` | `0` | 非相对论 |
| `USE_VLO` | `1` | Vlasov 算子开 |
| `USE_PROFILE` | `0` | |
| `USE_INIT_EB0` | `0` | |
| `USE_INIT_V0` | `1` | |
| `USE_INIT_EXT_EB` | `1` | 外场/扩展初场 |
| `USE_NON_UNI_TEMPERATURE` | `1` | |
| `USE_NON_UNI_DENSITY` | `1` | |
| `USE_FILTER` | `0` | |
| `USE_CHECKPOINT` | `0` | |

### 2.6 环向与 Cyclone 无量纲参数

| 符号 | 值 |
|------|-----|
| `TORI_X0` | `1920` |
| `TORI_SOLVE_ERR` | `1e-13` |
| `eta_i` | `4` |
| `q_0` | `2.4` |
| `shat` | `1.6` |
| `epsilon_T` | `0.1` |
| `epsilon_B` | `0.2057` |
| `tau` | `1.0` |

### 2.7 I/O 与后处理

| 符号 | 值 |
|------|-----|
| `GAPSIO_VERSION` | `2` |

合并分片后可用仓库内 `cgapsio/pygapsio3.py` 读时间步；`ibw_fast_test/postprocess.py` 将合并后的 `tmpEB`、`tmpJ`、`tmpEN` 转为 `post/tmp*_t####.npy`；`visualize_post.py` 生成统计与 PNG 图。

---

## 3. 后续可补充章节（占位）

- **数值结果摘要**：将 `visualize_post.py` 标准输出或 `post/figures/` 中图题写入本节。
- **与文献对比**：若对标 Cyclone 基准算例，在此列出比对指标与偏差。

---

*生成说明：网格尺度由 `cyclone.ss` 与 `main.scmc` 中 `NUM_N_HILBERT_DIMENSION == 3` 分支共同确定；若修改 `XMAX`/`NUM_N_HILBERT` 等，请重新核对 `allxyzmax` 与输出数组维数。*
