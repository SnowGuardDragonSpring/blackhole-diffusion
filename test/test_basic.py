#!/usr/bin/env python3
"""
test_basic.py —— Blackhole Diffusion 基础黑盒测试套件

无需任何第三方依赖，纯 Python 标准库 unittest 运行。
运行方式：
    python -m unittest test/test_basic.py
或者在根目录下运行：
    pytest
"""

import itertools
import os
import sys
import tempfile
import unittest

# 确保能导入上级目录的 blackhole_diffusion
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from blackhole_diffusion import (
    BlackholeBasis,
    chordless_cycle_basis,
    chordless_cycle_basis_edges,
    compress_chordless_cycle_basis,
    compress_chordless_cycle_basis_edges,
    get_cycles_results,
)


class TestBlackholeDiffusion(unittest.TestCase):
    """黑盒正确性与拓扑基底测试"""

    def test_empty_graph(self):
        """测试空图"""
        edges = set()
        basis = chordless_cycle_basis(edges)
        self.assertEqual(len(basis), 0)

    def test_tree_graph(self):
        """测试无环树图（环基数必须为 0）"""
        edges = {(1, 2), (2, 3), (2, 4), (4, 5)}
        basis = chordless_cycle_basis(edges)
        self.assertEqual(len(basis), 0)

    def test_single_triangle(self):
        """测试简单三角形"""
        edges = {(1, 2), (2, 3), (3, 1)}
        basis = chordless_cycle_basis(edges)
        self.assertEqual(len(basis), 1)
        self.assertEqual(basis[0], {1, 2, 3})

    def test_k4_complete_graph(self):
        """测试完全图 K4（4 节点 6 条边，理论满秩 = 6 - 4 + 1 = 3）"""
        edges = {
            (1, 2), (2, 3), (3, 4), (4, 1),
            (1, 3), (2, 4)
        }
        basis = chordless_cycle_basis(edges)
        self.assertEqual(len(basis), 3)
        # 每个环均为 3 元三角形无弦环
        for cyc in basis:
            self.assertEqual(len(cyc), 3)

    def test_shared_edge_triangles(self):
        """测试两三角形共享一条公共边"""
        edges = {
            (1, 2), (2, 3), (3, 1),
            (2, 4), (4, 3)
        }
        basis = chordless_cycle_basis(edges)
        self.assertEqual(len(basis), 2)

    def test_chordless_property(self):
        """验证返回的环均为诱导无弦环"""
        edges = {
            (1, 2), (2, 3), (3, 4), (4, 1),
            (1, 3)  # 弦
        }
        basis = chordless_cycle_basis(edges)
        # 4 节点 5 边，理论秩 2，包含 2 个三角形，外圈 4 环有弦被排除
        self.assertEqual(len(basis), 2)
        for cyc in basis:
            self.assertEqual(len(cyc), 3)

    def test_edges_api(self):
        """验证边集合版 API 返回格式"""
        edges = {(1, 2), (2, 3), (3, 1)}
        basis_edges = chordless_cycle_basis_edges(edges)
        self.assertEqual(len(basis_edges), 1)
        self.assertIsInstance(basis_edges[0], frozenset)
        self.assertEqual(len(basis_edges[0]), 3)

    def _assert_valid_chordless_basis(self, raw_edges, expected_lens=None):
        """通用校验：满秩、连通、2-正则无弦，且顶点版与边版接口一致"""
        simple = set()
        nodes = set()
        for u, v in raw_edges:
            if u == v:
                continue
            edge = (min(u, v), max(u, v)) if type(u) is type(v) else tuple(sorted((u, v), key=lambda x: (type(x).__qualname__, str(x))))
            simple.add(edge)
            nodes.add(u)
            nodes.add(v)

        adj = {n: set() for n in nodes}
        for u, v in simple:
            adj[u].add(v)
            adj[v].add(u)

        visited = set()
        comps = 0
        for n in nodes:
            if n not in visited:
                comps += 1
                stack = [n]
                visited.add(n)
                while stack:
                    cur = stack.pop()
                    for nb in adj[cur]:
                        if nb not in visited:
                            visited.add(nb)
                            stack.append(nb)

        target_rank = len(simple) - len(nodes) + comps
        basis = chordless_cycle_basis(raw_edges)
        basis_edges = chordless_cycle_basis_edges(raw_edges)

        self.assertEqual(len(basis), target_rank)
        self.assertEqual(len(basis_edges), target_rank)

        for cyc in basis:
            self.assertGreaterEqual(len(cyc), 3)
            for v in cyc:
                self.assertEqual(len(adj[v] & cyc), 2)
            start = next(iter(cyc))
            cvis = {start}
            cstack = [start]
            while cstack:
                cur = cstack.pop()
                for nb in adj[cur] & cyc:
                    if nb not in cvis:
                        cvis.add(nb)
                        cstack.append(nb)
            self.assertEqual(len(cvis), len(cyc))

        if expected_lens is not None:
            self.assertEqual(sorted(len(c) for c in basis), sorted(expected_lens))

    def test_self_loops_and_duplicate_edges(self):
        """测试纯自环、自环混杂与正反重复无向边"""
        self._assert_valid_chordless_basis({(1, 1), (2, 2), (99, 99)}, expected_lens=[])
        self._assert_valid_chordless_basis({(1, 1), (1, 2), (2, 3), (3, 1)}, expected_lens=[3])
        self._assert_valid_chordless_basis(
            {(1, 2), (2, 1), (2, 3), (3, 2), (3, 1), (1, 3)},
            expected_lens=[3],
        )

    def test_disconnected_mixed_and_long_cycles(self):
        """测试非连通混合图与多独立长环"""
        mixed = {
            (1, 2), (2, 3), (2, 4),
            (10, 11), (11, 12), (12, 10),
            (20, 21), (21, 22), (22, 23), (23, 20),
            (30, 31),
        }
        self._assert_valid_chordless_basis(mixed, expected_lens=[3, 4])

        c7 = {(i, (i + 1) % 7) for i in range(7)}
        c9 = {(100 + i, 100 + (i + 1) % 9) for i in range(9)}
        c12 = {(200 + i, 200 + (i + 1) % 12) for i in range(12)}
        self._assert_valid_chordless_basis(c7 | c9 | c12, expected_lens=[7, 9, 12])

    def test_non_contiguous_and_string_node_ids(self):
        """测试负数、0、超大整数与字符串节点 ID"""
        self._assert_valid_chordless_basis(
            {(-10, 0), (0, 10**12), (10**12, -10)},
            expected_lens=[3],
        )
        self._assert_valid_chordless_basis(
            {("node_a", "node_b"), ("node_b", "node_c"), ("node_c", "node_d"), ("node_d", "node_a")},
            expected_lens=[4],
        )

    def test_articulation_bridge_and_theta_graph(self):
        """测试割点共顶点、桥连双环与长环单弦图"""
        self._assert_valid_chordless_basis(
            {(1, 2), (2, 3), (3, 1), (1, 4), (4, 5), (5, 1)},
            expected_lens=[3, 3],
        )
        self._assert_valid_chordless_basis(
            {(1, 2), (2, 3), (3, 1), (3, 4), (4, 5), (5, 6), (6, 4)},
            expected_lens=[3, 3],
        )
        theta_c10 = {(i, (i + 1) % 10) for i in range(10)} | {(0, 3)}
        self._assert_valid_chordless_basis(theta_c10, expected_lens=[4, 8])

    def test_bipartite_and_high_girth_topologies(self):
        """测试无三角形二分图（K3,3、Q3）与围长 5 对称图（Petersen、正十二面体）"""
        k33 = {(u, 10 + v) for u in range(3) for v in range(3)}
        self._assert_valid_chordless_basis(k33, expected_lens=[4] * 4)

        q3 = {(u, v) for u in range(8) for v in range(u + 1, 8) if bin(u ^ v).count("1") == 1}
        self._assert_valid_chordless_basis(q3, expected_lens=[4] * 5)

        petersen = (
            {(i, (i + 1) % 5) for i in range(5)}
            | {(i, i + 5) for i in range(5)}
            | {(5 + i, 5 + (i + 2) % 5) for i in range(5)}
        )
        self._assert_valid_chordless_basis(petersen, expected_lens=[5] * 6)

        dodeca = {
            (0, 1), (1, 2), (2, 3), (3, 4), (4, 0),
            (0, 5), (1, 6), (2, 7), (3, 8), (4, 9),
            (5, 10), (10, 6), (6, 11), (11, 7), (7, 12), (12, 8), (8, 13), (13, 9), (9, 14), (14, 5),
            (10, 15), (11, 16), (12, 17), (13, 18), (14, 19),
            (15, 16), (16, 17), (17, 18), (18, 19), (19, 15),
        }
        self._assert_valid_chordless_basis(dodeca, expected_lens=[5] * 11)

    def test_single_long_cycle_and_complete_k7(self):
        """测试单一超长环 C100 与稠密完全图 K7"""
        c100 = {(i, (i + 1) % 100) for i in range(100)}
        self._assert_valid_chordless_basis(c100, expected_lens=[100])

        k7 = set(itertools.combinations(range(7), 2))
        self._assert_valid_chordless_basis(k7, expected_lens=[3] * 15)

    def test_mixed_and_special_node_types(self):
        """测试混合类型节点、含连字符/Unicode 字符串节点与元组节点"""
        self._assert_valid_chordless_basis(
            {(1, "x"), ("x", 2), (2, 1), ("x", 1), (1, 1)},
            expected_lens=[3],
        )
        self._assert_valid_chordless_basis(
            {("a-1", "b-2"), ("b-2", "c--3"), ("c--3", "a-1")},
            expected_lens=[3],
        )
        self._assert_valid_chordless_basis(
            {("节点A", "节点B"), ("节点B", "节点C"), ("节点C", "节点A")},
            expected_lens=[3],
        )
        self._assert_valid_chordless_basis(
            {((0, 0), (0, 1)), ((0, 1), (1, 1)), ((1, 1), (1, 0)), ((1, 0), (0, 0))},
            expected_lens=[4],
        )

    def test_heawood_girth6_and_file_io(self):
        """测试围长 6 Heawood 图、list 输入及文件读写接口"""
        heawood = {
            (0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7),
            (7, 8), (8, 9), (9, 10), (10, 11), (11, 12), (12, 13), (13, 0),
            (0, 5), (2, 7), (4, 9), (6, 11), (8, 13), (10, 1), (12, 3),
        }
        self._assert_valid_chordless_basis(heawood, expected_lens=[6] * 8)
        self._assert_valid_chordless_basis([(1, 2), (2, 3), (3, 1)], expected_lens=[3])

        with tempfile.TemporaryDirectory() as td:
            inp = os.path.join(td, "in.txt")
            out_v = os.path.join(td, "out_v.txt")
            out_e = os.path.join(td, "out_e.txt")
            with open(inp, "w", encoding="utf-8") as f:
                f.write("1 2\n2 3\n3 1\n")
            rv = chordless_cycle_basis(inp, output_file=out_v)
            re_ = chordless_cycle_basis_edges(inp, output_file=out_e)
            self.assertEqual(rv, [{1, 2, 3}])
            self.assertEqual(len(re_), 1)
            self.assertTrue(os.path.isfile(out_v))
            self.assertTrue(os.path.isfile(out_e))

            str_inp = os.path.join(td, "str_in.txt")
            with open(str_inp, "w", encoding="utf-8") as f:
                f.write("# string edge file\nA B\nB C\nC A\n")
            self.assertEqual(chordless_cycle_basis(str_inp), [{"A", "B", "C"}])

            padded_inp = os.path.join(td, "padded_in.txt")
            with open(padded_inp, "w", encoding="utf-8") as f:
                f.write("001 002\n002 003\n003 001\n")
            self.assertEqual(chordless_cycle_basis(padded_inp), [{"001", "002", "003"}])

    def test_compress_api_chorded_and_pseudo_cycle_decomposition(self):
        """测试后处理压缩 API 对外部带弦环与不连通伪环并集的入口校验与拆解补全"""
        # 1. 带弦四元环 + 独立三角形
        edges = {
            (1, 2), (2, 3), (3, 4), (4, 1), (1, 3),
            (5, 6), (6, 7), (7, 5),
        }
        res = compress_chordless_cycle_basis(edges, [{1, 2, 3, 4}, {5, 6, 7}], rounds=1)
        self.assertEqual(len(res), 3)
        for cyc in res:
            self.assertEqual(len(cyc), 3)

        # 2. 不连通三角形并集（伪环）在 rounds=0 下也必须被入口校验拦截并拆解
        disjoint_edges = {
            (1, 2), (2, 3), (3, 1),
            (4, 5), (5, 6), (6, 4),
            (7, 8), (8, 9), (9, 7),
        }
        res_disjoint = compress_chordless_cycle_basis(
            disjoint_edges, [{1, 2, 3, 4, 5, 6}, {7, 8, 9}], rounds=0
        )
        self.assertEqual(len(res_disjoint), 3)
        for cyc in res_disjoint:
            self.assertEqual(len(cyc), 3)

    def test_compress_api_rounds_and_filter_parameters(self):
        """测试可控压缩轮次 rounds 与参数化过滤门控（enable_filter / min_max_len / max_short_ratio）"""
        # 构建 5x5 网格图（理论秩 16，全 4-环）
        edges = set()
        for r in range(5):
            for c in range(5):
                if r + 1 < 5:
                    edges.add(((r, c), (r + 1, c)))
                if c + 1 < 5:
                    edges.add(((r, c), (r, c + 1)))
        base = chordless_cycle_basis(edges)
        self.assertEqual(len(base), 16)

        res_r0 = compress_chordless_cycle_basis(edges, base, rounds=0)
        res_r2 = compress_chordless_cycle_basis(edges, base, rounds=2, enable_filter=False)
        res_filt = BlackholeBasis.compress_basis(
            edges, base, rounds=2, enable_filter=True, min_max_len=10, max_short_ratio=0.8
        )
        self.assertEqual(len(res_r0), 16)
        self.assertEqual(len(res_r2), 16)
        self.assertEqual(len(res_filt), 16)
        self.assertEqual(sum(len(c) for c in res_r2), 64)

    def test_compress_api_edge_cases_and_edges_output(self):
        """测试压缩 API 的空图、树图、字符串节点、边集合输出与文件落盘"""
        self.assertEqual(compress_chordless_cycle_basis(set(), []), [])
        self.assertEqual(compress_chordless_cycle_basis_edges(set(), []), [])
        self.assertEqual(compress_chordless_cycle_basis({(1, 2), (2, 3)}, []), [])

        str_edges = {("a", "b"), ("b", "c"), ("c", "a"), ("b", "d"), ("d", "c")}
        with tempfile.TemporaryDirectory() as td:
            out_v = os.path.join(td, "comp_v.txt")
            out_e = os.path.join(td, "comp_e.txt")
            rv = compress_chordless_cycle_basis(str_edges, [{"a", "b", "c", "d"}], output_file=out_v)
            re_ = compress_chordless_cycle_basis_edges(str_edges, [{"a", "b", "c", "d"}], output_file=out_e)
            self.assertEqual(len(rv), 2)
            self.assertEqual(len(re_), 2)
            self.assertTrue(all(isinstance(c, frozenset) and len(c) == 3 for c in re_))
            self.assertTrue(os.path.isfile(out_v))
            self.assertTrue(os.path.isfile(out_e))

    def test_blackhole_basis_class_direct(self):
        """测试 BlackholeBasis 类属性与 try_high_dim_horton / compress 方法"""
        edges = {(1, 2), (2, 3), (3, 4), (4, 1), (1, 3)}
        bh = BlackholeBasis(edges, auto_seed=False)
        self.assertEqual(bh.num_nodes, 4)
        self.assertEqual(bh.num_edges, 5)
        self.assertEqual(bh.num_components, 1)
        self.assertEqual(bh.target_rank, 2)
        comp = bh.compress([{1, 2, 3, 4}], rounds=1)
        self.assertEqual(len(comp), 2)
        tried = bh.try_high_dim_horton(comp)
        self.assertEqual(len(tried), 2)


if __name__ == "__main__":
    unittest.main()

