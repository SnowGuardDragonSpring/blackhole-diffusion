# Blackhole Diffusion · 新版说明与 API 文档

纯 Python 实现的**满秩无弦圈基（Full-rank Chordless Cycle Basis）**与**环基后处理压缩**图论库，核心实现**零第三方运行时依赖**。

> [!IMPORTANT]
> **满秩无弦圈基**与**全局最小圈基（MCB）**是不同的数学保证。Blackhole Diffusion 保证返回在 **GF(2)** 上线性无关、达到理论秩 `E - V + C` 且每个环在诱导子图中严格**无弦（Chordless）**的基底；配合新增的 `BlackholeBasis` 后处理压缩模块，在第一档 40 种全境对抗拓扑实测中平均环长比达到 **`1.052x` MCB**。

---

## 1. 核心特性

- **零依赖纯 Python**：核心模块仅使用 Python 标准库（Python `>= 3.8`）。
- **100% 满秩与无弦保证**：严格对齐 `rank = E - V + C`，所有返回环经全图诱导子图 2-正则与单连通分量 BFS 校验，杜绝带弦环与不连通伪环。
- **外部图与带弦环基转换**：支持直接传入 `NetworkX`（`nx.Graph`）、`igraph`（`ig.Graph`）、边集合或边文件路径；可将外部带弦满秩环基（如 `nx.cycle_basis`、`ig.fundamental_cycles`）自动拆解并压缩为 100% 无弦满秩环基。
- **可控多轮后处理压缩**：支持参数化门控过滤（`enable_filter` / `min_max_len` / `max_short_ratio`）、长环拆边连通分量局部子图重构、无短环连接分量逐点全局 BFS 回退。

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
compressed_v = compress_chordless_cycle_basis(G, external_basis, rounds=1)
compressed_e = compress_chordless_cycle_basis_edges(G, external_basis, rounds=1)
```

### 3.3 面向对象类调用与静态入口（`BlackholeBasis`）

```python
from blackhole_diffusion import BlackholeBasis, chordless_cycle_basis

# 方式一：静态函数一键调用（默认启用内部过滤 enable_filter=True）
cycles = chordless_cycle_basis(edges)
compressed = BlackholeBasis.compress_basis(edges, cycles, rounds=1)

# 方式二：实例化复用图编码与控制器
bh = BlackholeBasis(edges, auto_seed=False)
print(bh.num_nodes, bh.num_edges, bh.num_components, bh.target_rank)
res = bh.compress(cycles, rounds=2, enable_filter=True, min_max_len=10, max_short_ratio=0.8)
tried = bh.try_high_dim_horton(cycles)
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

| 函数签名 | 返回类型 | 默认 `enable_filter` |
| :--- | :--- | :---: |
| `compress_chordless_cycle_basis(edges, cycles, initial_basis=None, output_file=None, rounds=1, enable_filter=False, min_max_len=10, max_short_ratio=0.8)` | `List[Set[Any]]` | `False` |
| `compress_chordless_cycle_basis_edges(edges, cycles, initial_basis=None, output_file=None, rounds=1, enable_filter=False, min_max_len=10, max_short_ratio=0.8)` | `List[FrozenSet[Tuple[Any, Any]]]` | `False` |

**参数说明**：
- `edges`：支持 `networkx.Graph`、`igraph.Graph`、`Iterable[Tuple[Any, Any]]` 或文件路径 `str`。
- `cycles`：外部候选环或成形环基（支持顶点集合/列表或边集合；若含带弦环，系统会自动拆解诱导子图并补全满秩无弦环）。
- `initial_basis`：`Optional[Iterable]`，可选初始基底环集合，与 `cycles` 合并参与增量消元。
- `output_file`：`Optional[str]`，输出文件路径。
- `rounds`：`int = 1`，可控压缩轮次（`<= 0` 时仅做初始消元与带弦拆解；若某轮总环长无改善或无新候选则提前收敛退出）。
- `enable_filter`：`bool = False`（公开 API 默认关闭），是否启用门控过滤条件；设为 `True` 时仅在满足 `max_len > min_max_len` 且 `short_ratio <= max_short_ratio` 时执行局部/BFS 压缩。
- `min_max_len`：`int = 10`，过滤条件中的最大环长阈值（仅 `enable_filter=True` 时生效）。
- `max_short_ratio`：`float = 0.8`，过滤条件中长度 `3–6` 短环占比上限（仅 `enable_filter=True` 时生效）。

---

### 4.3 `BlackholeBasis` 类（环基后处理压缩模块）

- **初始化**：`BlackholeBasis(edges, cycles=None, auto_seed: bool = True)`
  - 只读属性：`num_nodes`、`num_edges`、`num_components`、`target_rank`、`controller`、`builder`。
- **`BlackholeBasis.compress(cycles, initial_basis=None, as_edges=False, output_file=None, rounds=1, enable_filter=True, min_max_len=10, max_short_ratio=0.8)`**
  - 内部调用默认 `enable_filter=True`，按需触发局部子图重构与全局逐点 BFS 回退。
- **`BlackholeBasis.compress_basis(edges, cycles, initial_basis=None, as_edges=False, output_file=None, rounds=1, enable_filter=True, min_max_len=10, max_short_ratio=0.8)`**（`@staticmethod`）
  - 单独静态入口，无需手动实例化即可调用。
- **`BlackholeBasis.try_high_dim_horton(cycles, as_edges=False, output_file=None)`**
  - 直接调用静态方法 `MainController._try_high_dim_horton_before_devourer` 对给定环集合做高维 Horton 压缩。

---

## 5. 第一档基准实测摘要（40 种对抗拓扑，约 1k 边）

| 指标 | `chordless_cycle_basis` | `BH` + `BlackholeBasis.compress_basis` (`enable_filter=True`) | `compress_chordless_cycle_basis(G, nx_basis)` (`enable_filter=False`) |
| :--- | :---: | :---: | :---: |
| 满秩 & 无弦通过率 | 40 / 40 | **40 / 40** | **40 / 40** |
| 平均环长比 (`Avg Len/MCB`) | `1.172x` | **`1.052x`** | `1.983x`（较 `nx` 平均压缩 **36.4%**） |
| 典型难点表现 | `32_广义Petersen`: `5.337x` | **`32_广义Petersen`: `1.000x` (`2,417`)**<br>**`14_大围长长链`: `1.001x` (`2,904`)** | 网格 / 环面 / 大围长压缩率 **70%–84.2%** |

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
