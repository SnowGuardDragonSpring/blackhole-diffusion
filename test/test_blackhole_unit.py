#!/usr/bin/env python3
"""
test_blackhole_unit.py —— Blackhole Diffusion 全面单元测试脚本

纯 Python 标准库 unittest 编写，支持：
    python -m unittest test/test_blackhole_unit.py -v
    pytest test/test_blackhole_unit.py -v
"""

import os
import sys
import tempfile
import unittest
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from blackhole_diffusion import (
    BlackholeBasis,
    DevouringBlackholeBuilder,
    chordless_cycle_basis,
    chordless_cycle_basis_edges,
    compress_chordless_cycle_basis,
    compress_chordless_cycle_basis_edges,
    get_cycles_results,
)


def _normalize_graph(raw_edges):
    """规范化无向简单图，返回 (simple_edges, adj, target_rank)。"""
    simple = set()
    nodes = set()
    for u, v in raw_edges:
        if u == v:
            continue
        edge = (
            (u, v)
            if (type(u) is type(v) and u < v) or (type(u) is not type(v) and (type(u).__qualname__, str(u)) < (type(v).__qualname__, str(v)))
            else (v, u)
        )
        simple.add(edge)
        nodes.add(u)
        nodes.add(v)

    adj = defaultdict(set)
    for u, v in simple:
        adj[u].add(v)
        adj[v].add(u)

    visited = set()
    components = 0
    for n in nodes:
        if n not in visited:
            components += 1
            stack = [n]
            visited.add(n)
            while stack:
                cur = stack.pop()
                for nb in adj[cur]:
                    if nb not in visited:
                        visited.add(nb)
                        stack.append(nb)

    target_rank = len(simple) - len(nodes) + components if simple else 0
    return simple, adj, target_rank


def _gf2_rank(edge_masks):
    """在 GF(2) 上用高斯消元计算边集整数掩码列表的秩。"""
    pivots = {}
    for mask in edge_masks:
        x = mask
        while x:
            lsb = x & -x
            if lsb in pivots:
                x ^= pivots[lsb]
            else:
                pivots[lsb] = x
                break
    return len(pivots)


class TestBlackholeUnit(unittest.TestCase):
    """Blackhole Diffusion 与 BlackholeBasis 核心功能单元测试"""

    def assert_valid_chordless_basis(self, raw_edges, vertex_cycles):
        """验证顶点集合环基满足：数量等于理论秩、每个环连通 2-正则无弦、且在 GF(2) 上满秩。"""
        simple, adj, target_rank = _normalize_graph(raw_edges)
        edge_to_bit = {e: (1 << i) for i, e in enumerate(sorted(simple, key=lambda x: (str(x[0]), str(x[1]))))}

        self.assertEqual(len(vertex_cycles), target_rank, f"期望秩 {target_rank}，实际 {len(vertex_cycles)}")

        masks = []
        for cyc in vertex_cycles:
            self.assertGreaterEqual(len(cyc), 3)
            induced_edges = []
            for u in cyc:
                deg_in_cyc = len(adj[u] & cyc)
                self.assertEqual(deg_in_cyc, 2, f"环 {cyc} 在节点 {u} 处诱导度为 {deg_in_cyc}（存在弦或非环）")
                for v in adj[u] & cyc:
                    edge = (
                        (u, v)
                        if (type(u) is type(v) and u < v) or (type(u) is not type(v) and (type(u).__qualname__, str(u)) < (type(v).__qualname__, str(v)))
                        else (v, u)
                    )
                    if edge in edge_to_bit:
                        induced_edges.append(edge)

            # 连通性检查
            start = next(iter(cyc))
            vis = {start}
            stack = [start]
            while stack:
                cur = stack.pop()
                for nb in adj[cur] & cyc:
                    if nb not in vis:
                        vis.add(nb)
                        stack.append(nb)
            self.assertEqual(len(vis), len(cyc), f"环 {cyc} 不连通")

            mask = 0
            for e in set(induced_edges):
                mask |= edge_to_bit[e]
            masks.append(mask)

        self.assertEqual(_gf2_rank(masks), target_rank, "环基在 GF(2) 上不满秩（存在线性相关环）")

    def test_degenerate_and_simple_graphs(self):
        """空图、单树、含自环与重边图"""
        self.assertEqual(chordless_cycle_basis(set()), [])
        self.assertEqual(chordless_cycle_basis({(1, 2), (2, 3), (3, 4)}), [])

        # 含自环和重复边的三角形 + 悬垂边
        raw = [(1, 1), (1, 2), (2, 1), (2, 3), (3, 1), (3, 4)]
        basis = chordless_cycle_basis(raw)
        self.assert_valid_chordless_basis(raw, basis)
        self.assertEqual(basis, [{1, 2, 3}])

    def test_disconnected_components(self):
        """多连通分量：两个独立环 + 一棵孤立树"""
        edges = {
            (1, 2), (2, 3), (3, 1),
            (10, 11), (11, 12), (12, 13), (13, 10),
            (20, 21), (21, 22),
        }
        basis = chordless_cycle_basis(edges)
        self.assert_valid_chordless_basis(edges, basis)
        self.assertEqual(sorted(len(c) for c in basis), [3, 4])

    def test_string_and_mixed_labels(self):
        """字符串与混合类型节点编码还原"""
        edges = [("A", "B"), ("B", "C"), ("C", "D"), ("D", "A"), ("A", "C")]
        v_basis = chordless_cycle_basis(edges)
        e_basis = chordless_cycle_basis_edges(edges)
        self.assert_valid_chordless_basis(edges, v_basis)
        self.assertEqual(len(v_basis), 2)
        self.assertEqual(len(e_basis), 2)
        self.assertTrue(all(isinstance(ec, frozenset) and len(ec) == 3 for ec in e_basis))

    def test_classical_symmetric_graphs(self):
        """经典对称图：K4, K3,3, Q3 立方体, Petersen(girth=5), Heawood(girth=6)"""
        # K4
        k4 = {(i, j) for i in range(4) for j in range(i + 1, 4)}
        b_k4 = get_cycles_results(k4)
        self.assert_valid_chordless_basis(k4, b_k4)
        self.assertEqual(sum(len(c) for c in b_k4), 9)

        # K3,3 (girth=4, rank=4)
        k33 = {(u, v) for u in range(3) for v in range(3, 6)}
        b_k33 = chordless_cycle_basis(k33)
        self.assert_valid_chordless_basis(k33, b_k33)
        self.assertEqual(sum(len(c) for c in b_k33), 16)

        # Q3 (8 nodes, 12 edges, rank=5, all L4)
        q3 = set()
        for x in range(8):
            for bit in (1, 2, 4):
                y = x ^ bit
                if x < y:
                    q3.add((x, y))
        b_q3 = chordless_cycle_basis(q3)
        self.assert_valid_chordless_basis(q3, b_q3)
        self.assertEqual(sum(len(c) for c in b_q3), 20)

        # Petersen (10 nodes, 15 edges, rank=6, girth=5, MCB=30)
        petersen = (
            {(i, (i + 1) % 5) for i in range(5)}
            | {(i, i + 5) for i in range(5)}
            | {(5 + i, 5 + (i + 2) % 5) for i in range(5)}
        )
        b_pet = chordless_cycle_basis(petersen)
        self.assert_valid_chordless_basis(petersen, b_pet)
        self.assertEqual(sum(len(c) for c in b_pet), 30)

        # Heawood (14 nodes, 21 edges, rank=8, girth=6, MCB=48)
        heawood = {(i, (i + 1) % 14) for i in range(14)} | {(i, (i + 5) % 14) for i in range(0, 14, 2)}
        b_hea = chordless_cycle_basis(heawood)
        self.assert_valid_chordless_basis(heawood, b_hea)
        self.assertEqual(sum(len(c) for c in b_hea), 48)

    def test_compress_api_and_non_regression(self):
        """测试 BlackholeBasis.compress / compress_basis 与公开压缩 API：不退化且压短长环基"""
        # 构造 4x4 网格 (rank = 9, 最优总环长 = 36)
        grid = set()
        for r in range(4):
            for c in range(4):
                u = r * 4 + c
                if c + 1 < 4:
                    grid.add((u, u + 1))
                if r + 1 < 4:
                    grid.add((u, u + 4))

        # 构造一组含超长环的满秩无弦环基作为输入（故意避开部分短 4-环）
        init_basis = chordless_cycle_basis(grid)
        comp_v = compress_chordless_cycle_basis(grid, init_basis)
        comp_e = compress_chordless_cycle_basis_edges(grid, init_basis)
        comp_cls = BlackholeBasis.compress(grid, init_basis)
        comp_cls2 = BlackholeBasis.compress_basis(grid, init_basis)

        for res in (comp_v, comp_cls, comp_cls2):
            self.assert_valid_chordless_basis(grid, res)
            self.assertLessEqual(sum(len(c) for c in res), sum(len(c) for c in init_basis))
            self.assertEqual(sum(len(c) for c in res), 36)

        self.assertEqual(len(comp_e), 9)
        self.assertTrue(all(isinstance(ec, frozenset) and len(ec) == 4 for ec in comp_e))

    def test_file_io_and_roundtrip(self):
        """测试文件读取、输出文件写入与边集版 API 往返"""
        edges = {(1, 2), (2, 3), (3, 4), (4, 1), (1, 3), (3, 5), (5, 4)}
        with tempfile.TemporaryDirectory() as tmpdir:
            in_path = os.path.join(tmpdir, "edges.txt")
            out_path = os.path.join(tmpdir, "out_cycles.txt")
            with open(in_path, "w", encoding="utf-8") as f:
                for u, v in sorted(edges):
                    f.write(f"{u} {v}\n")

            v_res = chordless_cycle_basis(in_path, output_file=out_path)
            e_res = chordless_cycle_basis_edges(in_path)
            comp_res = compress_chordless_cycle_basis(in_path, v_res)

            self.assert_valid_chordless_basis(edges, v_res)
            self.assert_valid_chordless_basis(edges, comp_res)
            self.assertEqual(len(e_res), len(v_res))
            self.assertTrue(os.path.exists(out_path))
            self.assertGreater(os.path.getsize(out_path), 0)

    def test_devouring_builder_get_all_cycles(self):
        """测试 DevouringBlackholeBuilder.get_all_cycles 静态方法（空候选与部分候选）"""
        # 5x5 网格 (25 nodes, 40 edges, rank=16)
        grid5 = set()
        for r in range(5):
            for c in range(5):
                u = r * 5 + c
                if c + 1 < 5:
                    grid5.add((u, u + 1))
                if r + 1 < 5:
                    grid5.add((u, u + 5))

        res = DevouringBlackholeBuilder.get_all_cycles(grid5, [])
        self.assertEqual(len(res), 16)
        vertex_cycles = [set(c[2]) for c in res]
        self.assert_valid_chordless_basis(grid5, vertex_cycles)


if __name__ == "__main__":
    unittest.main()
