# Changelog / 更新日志

All notable changes to this project will be documented in this file.
本项目的所有重要更新都会记录在此文件中。

The format is based on [Keep a Changelog](https://keepachangelog.com/),
and this project adheres to [Semantic Versioning](https://semver.org/).

---

## [0.2.3] - 2026-12-23

### Fixed / 修复
- **Static Type Annotations (`blackhole_diffusion.py`)**: Fixed all 9 Pylance static type diagnostics (`Optional[int]` narrowing in `MainController.iterate_target_cycles`, `Any` duck-typing in `BlackholeBasis.__init__`, `set(edges)` conversion in `_build_adj_and_rank`, and `set()` default in `_bfs_chordless` / `_bfs_seed_cycles`) without altering runtime behavior.
  - 修复 `blackhole_diffusion.py` 全部 9 处 Pylance 静态类型检查报错（不改变任何运行时逻辑）。

### Docs & Examples / 文档与示例
- **README & Interactive Notebook (`try_blackhole.ipynb`)**: Added English search keywords and badges to `README.md`, added `matplotlib` graph & cycle visualization to `try_blackhole.ipynb`, and switched notebook package installation to `%pip install`.
  - 为 `README.md` 补充英文检索关键词与徽章，在 `try_blackhole.ipynb` 中新增 `matplotlib` 图与环基可视化示例并改用 `%pip install`。

## [0.2.2] - 2026-12-23

### Changed / 架构与接口优化
- **Static Two-Argument `BlackholeBasis` & Public Compression APIs**:
  - Refactored `BlackholeBasis.compress(edges, cycles)` and `BlackholeBasis.compress_basis(edges, cycles)` along with `compress_chordless_cycle_basis(edges, cycles, output_file=None)` and `compress_chordless_cycle_basis_edges(edges, cycles, output_file=None)` into clean two-argument static entry points with full type annotations.
  - 将 `BlackholeBasis` 压缩链路与公开压缩 API 统一精简为标准二参数静态入口并补齐类型注解。

### Added / 新增
- **`HighDimEdgeCycleReducer` Spanning Tree & Pseudo-Cycle Filter**:
  - Added `high_tree_basis` on `self.high_edges` with high-dimensional chordless verification to filter out pseudo-cycles before decoding.
  - 在 `HighDimEdgeCycleReducer` 中新增基于 `self.high_edges` 的全局生成树与高维无弦伪环过滤（`self.high_tree_basis`）。
- **`DevouringBlackholeBuilder.get_all_cycles`**:
  - Added static entry point `(global_edges, candidates)` for direct full-rank chordless basis construction and reduction.
  - 新增静态入口 `DevouringBlackholeBuilder.get_all_cycles`。
- **Standalone Unit Test Suite (`test/test_blackhole_unit.py`)**:
  - Added 7 standalone `unittest` tests verifying `GF(2)` full rank, 2-regular chordlessness, file I/O, compression non-regression, and `get_all_cycles` (26/26 tests passing with `test/test_basic.py`).
  - 新增 `test/test_blackhole_unit.py`（7 项 `GF(2)` 满秩与无弦校验单测，与 `test/test_basic.py` 合计 26 项全部通过）。

### Benchmark / 80 图全量基准 (`001–080`)
- **80 / 80 OK** (`100%` full-rank & chordless): `BH` `858,781` → `Comp` `705,618` (`0.1321x` vs `NetworkX` `5,341,971`), **`1.0998x` MCB** across 76 comparable graphs (`44/76` exact `1.000x`), `BH=345.48s + Comp=101.72s`, peak RSS `753.4 MiB` (vs `igraph` `883.7 MiB`).

## [0.2.1] - 2026-12-22

### Fixed / 修复与加固
- **Unified Entry Validation (`BlackholeBasis._is_valid_chordless_cycle`)**: Validate both full-graph chordlessness and single-component BFS connectivity at the `compress` entry point, ensuring chorded cycles and disconnected union pseudo-cycles are decomposed cleanly.
  - 统一入口环校验 `_is_valid_chordless_cycle`，拦截并拆解带弦环及不连通环并集伪环。
- **Safe Generator Default (`generate_large_cases.py`)**: Default output changed to `edge_large/` and require `--force` before clearing an existing directory.
  - 生成脚本默认输出改为 `edge_large/`，需显式 `--force` 才允许清空覆盖。

### Added / 新增
- **Compression CI Regression Tests (`test/test_basic.py`)**: Expanded `test_basic.py` from 15 to 19 tests covering `BlackholeBasis`, `compress_chordless_cycle_basis`, `compress_chordless_cycle_basis_edges`, pseudo-cycle rejection, `rounds`, and parameterized filter gating.
  - 在 `test/test_basic.py` 中新增 4 项压缩模块 CI 回归测试（共 19 项）。

## [0.2.0] - 2026-12-22

### Added / 新增
- **Cycle Basis Post-Processing Compression Module (`BlackholeBasis`)**:
  - Added `BlackholeBasis` with `compress`, `BlackholeBasis.compress_basis`, and `try_high_dim_horton`.
  - Supports external `networkx.Graph`, `igraph.Graph`, edge iterables, and edge file paths; automatically decomposes chorded cycles in external full-rank bases into 100% chordless full-rank cycles.
  - Supports multi-round controllable compression (`rounds`), parameterized gating (`enable_filter`, `min_max_len`, `max_short_ratio`), component-based local subgraph reconstruction, per-vertex global BFS fallback for disconnected-from-short components, and strict full-graph chordless + single-component validation.
  - 新增 `BlackholeBasis` 环基后处理压缩模块，支持外部图与带弦环基转无弦满秩、多轮可控压缩、局部子图重构与无短环连通分量逐点全局 BFS 回退。
- **Public Compression APIs**:
  - Added `compress_chordless_cycle_basis` and `compress_chordless_cycle_basis_edges` (default `enable_filter=False`).
  - 新增公开压缩接口 `compress_chordless_cycle_basis` 与 `compress_chordless_cycle_basis_edges`。
- **Static `MainController` Helpers**:
  - Converted `MainController.generate_target_cycles_original` and `MainController._try_high_dim_horton_before_devourer` into `@staticmethod` entry points.
  - 将 `MainController.generate_target_cycles_original` 与 `_try_high_dim_horton_before_devourer` 统一为静态方法。

## [0.1.5] - 2026-12-21

### Fixed / 修复
- **Preserve Leading-Zero String IDs (`StaticMethod.input_file_lines`)**: Keep zero-padded numeric tokens (e.g., `"001"`) as `str` instead of coercing them to `int`, avoiding ID collisions and semantic loss.
  - 修复文本文件中带前导零的数字字符串标签（如 `001`）被强转为整数的问题，完整保留原始标签语义。

### Added / 新增
- **Multi-Version CI Workflow (`.github/workflows/ci.yml`)**: Automated `unittest` and CLI verification on `push` / `pull_request` across Python `3.8`, `3.10`, `3.12`, and `3.13`.
  - 新增 GitHub Actions 多版本 CI（Python 3.8 / 3.10 / 3.12 / 3.13），自动运行单元测试与 CLI 校验。
- **Assertions in Real Graph Tests (`test/test_real_graphs.py`)**: Added explicit full-rank `PASS` assertions to `test_real_graphs`.
  - 为 `test_real_graphs.py` 补充满秩 `PASS` 断言。

## [0.1.4] - 2026-12-21

### Fixed / 修复
- **String-Label File Input (`StaticMethod.input_file_lines`)**: Support string node labels and mixed-type node labels in edge files while skipping blank lines and `#` comments.
  - 修复文本文件读取仅支持整数节点的限制，支持字符串标签与混合类型节点，并自动跳过空行与 `#` 注释行。
- **Unified Codec Pipeline (`_run_encoded_pipeline` / `_write_cycles`)**: Route both `chordless_cycle_basis` and `chordless_cycle_basis_edges` through `IntPairBijectiveCodec` encoding/decoding, preventing self-loop leakage and mixed-type `TypeError` during edge extraction or file output.
  - 统一顶点版与边集版 API 的编码/反解流程，修复混合类型节点及自环在边集接口和文件落盘时的边界问题。

## [0.1.3] - 2026-12-21

### Changed / 优化与整理
- **Pipeline & Code Cleanup (`blackhole_diffusion.py`)**:
  - Incremental EID assignment in `BlockwiseCycleReducer.eids_to_vector` for newly discovered edges during incremental reduction.
  - Early exit in `MainController.generate_target_cycles_original` after 3–5 cycle extraction when full rank or rank gap $\le 1$ is reached, followed by 3-tier dispatch (`gap == 1` spanning-tree completion, `<= 10%` high-dim Horton, and `DevouringBlackholeBuilder` fallback).
  - Removed unused imports, dead classes/methods (`SingleDimensionCycleReducer` and legacy helpers), and global `gc.disable()`, keeping the single-file core clean and self-contained.
  - 完善 3–5 环提前退出与三级分流补全流程，清理冗余导入、死代码及全局 `gc.disable()`，更新模块与接口注释。

### Fixed / 修复
- **Cycle Sorting Key**: Fixed `key=len` in `MainController.iterate_target_cycles` to `key=lambda cyc: len(cyc[2])` so candidate cycles sort by vertex count rather than tuple arity.
  - 修复 `MainController.iterate_target_cycles` 中三元组按 `key=len` 排序无效的问题。

### Added / 新增
- **Expanded Boundary & Topology Tests (`test/test_basic.py`)**: Expanded unit tests from 7 to 15 cases covering self-loops, duplicate reverse edges, non-contiguous/negative/string/Unicode/tuple/mixed node IDs, disconnected long cycles, articulation/bridge/theta graphs, `K3,3`, `Q3`, Petersen, Dodecahedron, Heawood, `C100`, `K7`, and file I/O.
  - 将单元测试扩充至 15 项，覆盖各类边界输入与高围长/对称/二分/非连通特殊拓扑。

## [0.1.2] - 2026-12-14

### Fixed / 修复
- **PyPI Release Alignment**: Prepare a new release containing the current repository source; PyPI releases are immutable, so the existing 0.1.1 artifact cannot be replaced.
  - 对齐 PyPI 与当前仓库代码；由于 PyPI 版本不可覆盖，使用新版本发布。
- **Project Links**: Point package metadata and source-checkout instructions to the current GitHub repository.
  - 将包元数据和源码安装说明中的链接更新为当前 GitHub 仓库。

## [0.1.1] - 2026-11-13

### Added / 新增
- **Standard Unit Tests (`test/test_basic.py`)**: Zero-dependency `unittest` suite covering empty graphs, trees, single triangles, complete graphs (K4), shared edges, chordless verification, and edge API formats.
  - 纯 Python 标准库单元测试，覆盖基础拓扑结构与无弦环基验证。
- **Real Graphs Benchmark Suite (`test/test_real_graphs.py`)**: Automated verification for 10 real topology datasets (Erdős-Rényi, Barabási-Albert, Watts-Strogatz, 2D Grid, Random Regular), asserting 100% full-rank ($|E| - |V| + C$) completion.
  - 真实拓扑自动化测试套件，验证 10 组 5000 边规模经典图模型的满秩与无弦性。
- **Optional Dependencies in `pyproject.toml`**: Added `[project.optional-dependencies] benchmark = ["networkx", "rich", "igraph"]` following PEP 621 standards.
  - 在 `pyproject.toml` 中按规范声明可选基准测试依赖。

### Fixed / 修复
- **Zero-Dependency Decoupling in Core (`blackhole_diffusion.py`)**: Removed external `debug_util` import and embedded an inline silent `Debug` stub to eliminate `ModuleNotFoundError` and keep production execution clean and quiet.
  - 移除核心算法中的外部调试模块依赖，内嵌纯静默桩，杜绝缺失依赖崩溃。
- **Auditor Logic in `benchmark.py`**: Refactored `CycleAuditor` to verify chordless cycles via independent induced subgraph degree and connectivity checks, fixing `TypeError` and aligning with the new refactored structure.
  - 修复 `CycleAuditor` 审计逻辑，基于导出子图独立校验，完美支持三方交叉审计对比。
- **Graceful Fallbacks in `benchmark.py`**: Added safe fallbacks for `rich` and `igraph` to prevent `missing-import` diagnostics and allow execution in clean Python environments without third-party packages.
  - `rich` 与 `igraph` 支持无扩展包环境下的优雅降级，防止 IDE / 静态分析器报红。
- **Standalone Execution Paths**:
  - Added repository root path resolution in `examples/examples_basic_usage.py` so it runs directly without `pip install -e .`.
  - Anchored output path in `test/generate_large_cases.py` to project root `edge/`.
- **Documentation**: Fixed broken relative hyperlink to `examples/examples_basic_usage.py` in `README.md`.
