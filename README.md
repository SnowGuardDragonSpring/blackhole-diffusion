# Blackhole Diffusion（黑洞弥散）

> **Keywords**: `Chordless Cycle Basis` · `Cycle Space Compression` · `GF(2) Full-Rank` · `Zero-Dependency Pure Python`  
> [![CI](https://github.com/SnowGuardDragonSpring/blackhole-diffusion/actions/workflows/ci.yml/badge.svg)](https://github.com/SnowGuardDragonSpring/blackhole-diffusion/actions/workflows/ci.yml) [![PyPI](https://img.shields.io/pypi/v/blackhole-diffusion.svg)](https://pypi.org/project/blackhole-diffusion/)

纯 Python 实现的无弦圈基（Chordless Cycle Basis）与环基压缩工具，核心代码不依赖第三方库。

> [!NOTE]
> 本库求解的是 **GF(2) 满秩无弦圈基**（`rank = E - V + C`，每个环在诱导子图中无弦），与全局最小圈基（MCB）定位不同。配合 `BlackholeBasis` 压缩后，在 80 张测试图（40 张约 1k 边 + 40 张约 4k 边）上均通过满秩和无弦检查，76 张可比图上相对 `igraph` MCB 的总环长加权比为 `1.0998x`。

---

## 1. 主要特性

- **纯 Python 零依赖**：核心模块只用 Python 标准库（Python `>= 3.8`）。
- **满秩与无弦检查**：结果满足理论秩 `E - V + C`，并做诱导子图 2-正则与单连通校验。
- **支持外部环基压缩**：支持直接传入 `NetworkX`（`nx.Graph`）、`igraph`（`ig.Graph`）、边集合或边文件路径，将外部满秩环基（如 `nx.cycle_basis`、`ig.fundamental_cycles`）转为无弦环基并压缩环长。

---

## 2. 安装与依赖

```bash
# 核心库（零第三方依赖）
pip install blackhole-diffusion

# 开发测试依赖
pip install pytest pytest-cov

# 基准对比依赖（可选）
pip install networkx igraph rich
```

---

## 3. 快速上手

### 3.1 直接求解满秩无弦环基

```python
from blackhole_diffusion import chordless_cycle_basis, chordless_cycle_basis_edges

edges = {(1, 2), (2, 3), (3, 1), (2, 4), (4, 3)}

# 顶点集合版
vertex_cycles = chordless_cycle_basis(edges)

# 边集合版
edge_cycles = chordless_cycle_basis_edges(edges)

# 从文件读取并导出结果
chordless_cycle_basis("edge/edge001.txt", output_file="cycles.txt")
```

### 3.2 外部图与外部环基后处理压缩（公开 API）

```python
import networkx as nx
from blackhole_diffusion import (
    compress_chordless_cycle_basis,
    compress_chordless_cycle_basis_edges,
)

G = nx.watts_strogatz_graph(120, 6, 0.2, seed=42)
external_basis = nx.cycle_basis(G)

# 直接传入 nx.Graph / ig.Graph 与外部环基，转为满秩无弦环并压缩
compressed_v = compress_chordless_cycle_basis(G, external_basis)
compressed_e = compress_chordless_cycle_basis_edges(G, external_basis)
```

### 3.3 `BlackholeBasis` 静态入口

```python
from blackhole_diffusion import BlackholeBasis, chordless_cycle_basis

cycles = chordless_cycle_basis(edges)
compressed = BlackholeBasis.compress(edges, cycles)
compressed2 = BlackholeBasis.compress_basis(edges, cycles)
```

### 3.4 命令行入口

```bash
python -m blackhole_diffusion edge/edge001.txt out.txt
python -m blackhole_diffusion --version
```

---

## 4. API 与参数详解

### 4.1 基础求解 API

| 函数签名 | 返回类型 | 说明 |
| :--- | :--- | :--- |
| `chordless_cycle_basis(edges, output_file=None)` | `List[Set[Any]]` | 顶点集合版满秩无弦环基 |
| `chordless_cycle_basis_edges(edges, output_file=None)` | `List[FrozenSet[Tuple[Any, Any]]]` | 边集合版满秩无弦环基 |
| `get_cycles_results(raw_edges)` | `List[Set[Any]]` | 底层已加载边集合求解入口 |

**参数说明**：
- `edges`：`Iterable[Tuple[Any, Any]]` 或边文件路径 `str`（支持空格或逗号分隔）。
- `output_file`：`Optional[str]`，指定时将结果写入文件（顶点版每行空格分隔；边版每行 `u-v` 空格分隔）。

---

### 4.2 环基后处理压缩公开 API

| 函数签名 | 返回类型 | 说明 |
| :--- | :--- | :--- |
| `compress_chordless_cycle_basis(edges, cycles, output_file=None)` | `List[Set[Any]]` | 顶点集合版环基后处理压缩 |
| `compress_chordless_cycle_basis_edges(edges, cycles, output_file=None)` | `List[FrozenSet[Tuple[Any, Any]]]` | 边集合版环基后处理压缩 |

**参数说明**：
- `edges`：支持 `networkx.Graph`、`igraph.Graph`、`Iterable[Tuple[Any, Any]]` 或文件路径 `str`。
- `cycles`：外部候选环或成形环基（支持顶点集合/列表或边集合；若含带弦环，系统会自动拆解诱导子图并补全满秩无弦环）。
- `output_file`：`Optional[str]`，输出文件路径。

---

### 4.3 `BlackholeBasis` 与 `DevouringBlackholeBuilder.get_all_cycles`

- **`BlackholeBasis.compress(edges, cycles)` / `BlackholeBasis.compress_basis(edges, cycles)`**（`@staticmethod`）：无弦满秩后处理压缩静态入口。
- **`DevouringBlackholeBuilder.get_all_cycles(global_edges, candidates)`**（`@staticmethod`）：支持空候选或部分候选直接构建并归并满秩无弦环基。

---

## 5. 80 图实测数据（Tier 1 约 1k 边 + Tier 2 约 4k 边）

| 指标 | Tier 1 (`001–040`) | Tier 2 (`041–080`) | 合计 (`001–080`) |
| :--- | :---: | :---: | :---: |
| 通过率（满秩且无弦） | `40 / 40` | `40 / 40` | `80 / 80` |
| `BH` + 压缩耗时 | `22.41s + 8.05s` (`30.46s`) | `323.07s + 93.67s` (`416.74s`) | `345.48s + 101.72s` (`447.20s`) |
| `NetworkX` / `igraph MCB` 耗时 | `0.04s` / `46.37s` | `0.29s` / `118.29s` (36 图) | `0.33s` / `164.67s` (76 图) |
| `BH` 压缩前 -> 压缩后环长 | `137,402 -> 133,336` | `721,379 -> 572,282` | `858,781 -> 705,618` |
| 相对 `NetworkX` 环长 (`Comp / NX`) | `0.3077x` (`433,274`) | `0.1166x` (`4,908,697`) | `0.1321x` (`5,341,971`) |
| 相对 `MCB` 环长 (`Comp / MCB`) | `1.1214x` | `1.0929x` | `1.0998x` (vs `NX` `9.6175x`) |
| 与 `MCB` 一致 (`1.000x`) 比例 | `24 / 40` (`60.0%`) | `20 / 36` (`55.6%`) | `44 / 76` (`57.9%`) |
| 均值 / 峰值内存 (`BH+Comp` vs `igraph`) | `149.8 / 244.0` vs `150.4 / 230.0 MiB` | `305.2 / 753.4` vs `378.0 / 883.7 MiB` | `227.5 / 753.4` vs `258.2 / 883.7 MiB` |

完整 80 张图逐图明细见 [BENCHMARK_80.md](./BENCHMARK_80.md)。

---

## 6. 测试注意事项

1. **避免 `tracemalloc` 干扰纯速度基准**：
   - 在 Python 中开启 `tracemalloc` 进行堆内存统计会使纯 Python 算法耗时增加 **2–3 倍**（例如 `32_★广义Petersen` 在无 `tracemalloc` 下为 `11.42s`，开启后为 `33.5s`）。速度压测请勿同时开启 `tracemalloc`。
2. **内存统计口径差异（Python vs C 扩展）**：
   - `tracemalloc` 仅统计 Python 堆分配，无法反映 `igraph` 底层 C 库占用的物理内存（RSS）；如需对比跨语言总内存，应使用进程级 RSS（Working Set）统计。
3. **合理选择 `enable_filter`**：
   - 公开 API `compress_chordless_cycle_basis` 默认 `enable_filter=False`，对输入环基无条件尝试压缩；在边密、无 L3 短环且外部环基含大量带弦环的图（如 `34_★Mycielski` `2360` 边）上耗时较高（`tracemalloc` 下约 `180s`）。若输入已是 `chordless_cycle_basis` 的输出，建议通过 `BlackholeBasis.compress_basis(..., enable_filter=True)` 调用（同类图仅 `0.68s`）。
4. **合成基准的随机种子顺序**：
   - `generate_large_cases.py` 使用全局 `random.seed(20261209)`，按 `1..40` 顺序连续生成与单独抽取某个配方 `fn(1000)` 生成的图拓扑细节会因 `random` 状态推进次数不同而略有差异；做前后对比时请固定同一批边集或按完整顺序生成。
5. **基准库选择与 Windows Python 路径**：
   - `networkx.minimum_cycle_basis` 为纯 Python 实现，节点 `>= 400` 时单图可能耗时数分钟，中大图建议以 C 实现的 `igraph.minimum_cycle_basis` 作为 MCB 基准；
   - Windows 下若 `python` 指向 `Microsoft\WindowsApps\python.exe` 商店占位符，请使用真实安装路径（如 `pythoncore-3.14-64\python.exe`）执行测试。

---

## 7. 更新日志

完整版本记录见 [CHANGELOG.md](./CHANGELOG.md)。

- **`v0.2.3`**（2026-12-23）：修复 `blackhole_diffusion.py` 全部 9 处 Pylance 静态类型检查报错（不改变运行时逻辑）；为 `README.md` 补充英文检索关键词与 CI/PyPI 徽章；为 `try_blackhole.ipynb` 新增 `matplotlib` 图与环基可视化示例并改用 `%pip install`。
- **`v0.2.2`**（2026-12-23）：统一 `BlackholeBasis` 与公开压缩 API 为二参数静态入口；`HighDimEdgeCycleReducer` 新增基于 `high_edges` 的生成树与伪环过滤；新增 `DevouringBlackholeBuilder.get_all_cycles` 静态入口、80 图基准报告 [BENCHMARK_80.md](./BENCHMARK_80.md) 及独立单测 [test/test_blackhole_unit.py](./test/test_blackhole_unit.py)（26/26 测试通过）。
- **`v0.2.1`**（2026-12-22）：统一入口环校验 `_is_valid_chordless_cycle`（拦截带弦环与不连通环并集伪环）；新增压缩模块 CI 回归测试；调整 `generate_large_cases.py` 默认输出至 `edge_large/`。
- **`v0.2.0`**（2026-12-22）：新增 `BlackholeBasis` 环基后处理压缩模块及 `compress_chordless_cycle_basis` / `compress_chordless_cycle_basis_edges` 公开压缩接口。
