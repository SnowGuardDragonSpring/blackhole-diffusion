"""
blackhole-diffusion: 纯 Python 零依赖满秩无弦环基提取算法。

主要对外接口：
  - chordless_cycle_basis(edges, output_file=None)       -> List[Set[int]]
  - chordless_cycle_basis_edges(edges, output_file=None) -> List[FrozenSet[Tuple[int, int]]]
  - get_cycles_results(raw_edges)                        -> List[Set[int]]
"""

import os
os.environ["PYDEVD_DISABLE_FILE_VALIDATION"] = "1"

# ── 标准库 ──
import enum
import itertools
import re
import sys
import time
from collections import Counter, defaultdict, deque
from typing import (
    Any,
    DefaultDict,
    Dict,
    FrozenSet,
    Generator,
    Iterable,
    List,
    Optional,
    Set,
    Tuple,
)

__version__ = "0.2.2"


# ── 纯静默调试桩（对外发布版本零外部依赖，保持生产环境静默） ──
class Debug:
    @staticmethod
    def info(*args, **kwargs): pass
    @staticmethod
    def detail(*args, **kwargs): pass
    @staticmethod
    def done(*args, **kwargs): pass
    @staticmethod
    def section(*args, **kwargs): pass
    @staticmethod
    def timing(*args, **kwargs): pass
    @staticmethod
    def warn(*args, **kwargs): pass
    @staticmethod
    def fuse(*args, **kwargs): pass
    @staticmethod
    def newline(*args, **kwargs): pass
    @staticmethod
    def progress(*args, **kwargs): pass
    @staticmethod
    def elimination(*args, **kwargs): pass
    @staticmethod
    def class_debug(*args, **kwargs): pass



# ==========================================
# 数据编码器 (IntPairBijectiveCodec)
# ==========================================
class IntPairBijectiveCodec:
    """
    整数二元组双射编解码器。

    编码分层：
      第一层：字符 -> 按 UTF-8 编码大小排序 -> 非负索引 0..N-1
              虚拟补位字符 -> UTF-8 最大编码 + 1 -> 索引固定 -1
      第二层：索引 -> 定长字符串片段（'-' 作为前导补位）
              真实索引 i  -> str(i).rjust(L, '-')    例如 ---0, -156, -355
              补位索引 -1 -> '-' * L                 例如 ----
      拼接所有片段 -> 唯一编码字符串。

    反解分层：
      1. 把编码串里的 '-' 替换为空格；
      2. split 得到索引列表（补位段全 '-'，替换后自动消失）；
      3. 索引 -> idx_to_char -> char_to_utf8hex -> bytes.fromhex -> 原始字符；
      4. 拼接得到 raw_str；
      5. 先查 original_str_cache；未命中再 int(raw_str) 查 original_int_cache。

    自环与边计数：
      归一化 (min, max) 会把 (u, v) 和 (v, u) 合并，原始边数量会变少。
      因此用 edge_count 记录每条归一化边在原始 set 中的出现次数。
      规则（按需求）：
        edge_count[key] == 1  -> 不是自环
        edge_count[key] == 2  -> 是自环
      同时保留真实 u == v 判断作为辅助：self_loop_keys_by_uv。
    """

    PAD_INDEX = -1

    def __init__(self, edges: Set[Tuple[int, int]]):
        self.edges: Set[Tuple[int, int]] = edges

        # ---------- 原始数据分类备份 ----------
        self.original_str_cache: Dict[str, Any] = {}
        self.original_int_cache: Dict[int, Any] = {}

        # ---------- 边计数与自环标记 ----------
        self.edge_count: Dict[Tuple[int, int], int] = {}
        self.self_loop_keys: Set[Tuple[int, int]] = set()          # 按计数规则：count == 2
        self.self_loop_keys_by_uv: Set[Tuple[int, int]] = set()    # 按真实 u == v
        self.normal_keys: Set[Tuple[int, int]] = set()             # 按计数规则：count == 1

        # ---------- 整数 <-> 字符串 ----------
        self.int_to_str: Dict[int, str] = {}
        self.str_to_int: Dict[str, int] = {}

        # ---------- 字符 <-> 索引 ----------
        self.char_to_idx: Dict[str, int] = {}
        self.idx_to_char: Dict[int, str] = {}

        # ---------- 字符 <-> UTF-8 十六进制 ----------
        self.char_to_utf8hex: Dict[str, str] = {}
        self.utf8hex_to_char: Dict[str, str] = {}

        # ---------- 补位字符 ----------
        self.pad_char_hex: str = ""
        self.pad_index: int = self.PAD_INDEX

        # ---------- 编码参数 ----------
        self.max_str_len: int = 0
        self.index_str_len: int = 0
        self.encoded_str_len: int = 0
        self.full_pad_str: str = ""

        # ---------- 编码对 <-> ID ----------
        self.encoded_pair_to_id: Dict[Tuple[str, str], int] = {}
        self.id_to_encoded_pair: Dict[int, Tuple[str, str]] = {}
        self.original_pair_to_id: Dict[Tuple[int, int], int] = {}
        self.id_to_original_pair: Dict[int, Tuple[int, int]] = {}

        # ---------- 关系映射 ----------
        self.relation_map: Dict[int, Set[int]] = defaultdict(set)

        # ---------- 构建 ----------
        self._build_original_value_backup()
        self._build_all()

    # ================================================================
    # 原始数据分类备份
    # ================================================================

    def _build_original_value_backup(self) -> None:
        self.original_str_cache.clear()
        self.original_int_cache.clear()

        for e in self.edges:
            for v in e:
                if isinstance(v, bool):
                    self.original_str_cache[str(v)] = v
                elif isinstance(v, int):
                    self.original_int_cache[v] = v
                    self.original_str_cache[str(v)] = v
                elif isinstance(v, str):
                    self.original_str_cache[v] = v
                    try:
                        iv = int(v)
                    except (TypeError, ValueError):
                        pass
                    else:
                        self.original_int_cache.setdefault(iv, v)
                else:
                    self.original_str_cache[str(v)] = v

    # ================================================================
    # 边计数构建
    # ================================================================

    def _build_edge_count(self) -> None:
        """
        统计归一化 (min, max) 边在原始 set 中的出现次数。
          - 普通边 (u, v) 和 (v, u) 在 set 中是两个不同元素，
            归一化到同一个 key，计数为 2；
          - 自环 (u, u) 在 set 中只有一个元素，
            归一化到同一个 key，计数为 1。
        按需求规则：
          count == 1 -> 不是自环，加入 normal_keys
          count == 2 -> 是自环，加入 self_loop_keys
        同时按真实 u == v 记录 self_loop_keys_by_uv。
        """
        self.edge_count.clear()
        self.self_loop_keys.clear()
        self.self_loop_keys_by_uv.clear()
        self.normal_keys.clear()

        for u, v in self.edges:
            key = (min(u, v), max(u, v))
            self.edge_count[key] = self.edge_count.get(key, 0) + 1

        for key, cnt in self.edge_count.items():
            if cnt == 1:
                self.normal_keys.add(key)
            elif cnt == 2:
                self.self_loop_keys.add(key)

            if key[0] == key[1]:
                self.self_loop_keys_by_uv.add(key)

    # ================================================================
    # 构建
    # ================================================================

    def _build_all(self) -> None:
        # 0. 统计边计数与自环
        self._build_edge_count()

        # 1. 整数 -> 字符串
        all_ints = sorted({x for e in self.edges for x in e})
        all_strs: List[str] = []
        for x in all_ints:
            s = str(x)
            self.int_to_str[x] = s
            self.str_to_int[s] = x
            all_strs.append(s)

        # 2. 最长字符串长度
        self.max_str_len = max((len(s) for s in all_strs), default=0)

        # 3. 汇总所有字符
        chars: Set[str] = set()
        for s in all_strs:
            chars.update(s)

        # 4. 每个字符的 UTF-8 16 进制编码
        for ch in chars:
            h = ch.encode("utf-8").hex()
            self.char_to_utf8hex[ch] = h
            self.utf8hex_to_char[h] = ch

        # 5. 按 UTF-8 编码数值排序，分配非负索引 0..N-1
        sorted_chars = sorted(
            chars, key=lambda c: int(self.char_to_utf8hex[c], 16)
        )
        for i, ch in enumerate(sorted_chars):
            self.char_to_idx[ch] = i
            self.idx_to_char[i] = ch

        # 6. 补位字符：UTF-8 超限编码 = 最大编码 + 1
        if sorted_chars:
            max_code = max(
                int(self.char_to_utf8hex[c], 16) for c in sorted_chars
            )
            self.pad_char_hex = format(max_code + 1, "x")
        else:
            self.pad_char_hex = "0"

        # 7. 二级编码片段长度 L = len(str(N-1)) + 1
        n = len(sorted_chars)
        if n == 0:
            self.index_str_len = 1
        else:
            self.index_str_len = len(str(n - 1)) + 1
        self.full_pad_str = "-" * self.index_str_len
        self.encoded_str_len = self.max_str_len * self.index_str_len

        # 8. 编码所有边
        self._encode_edges()

    # ================================================================
    # 一级：字符串 <-> 索引向量
    # ================================================================

    def _str_to_index_vec(self, s: str) -> Tuple[int, ...]:
        idxs = [self.char_to_idx[ch] for ch in s]
        pad_len = self.max_str_len - len(s)
        return tuple(idxs + [self.PAD_INDEX] * pad_len)

    # ================================================================
    # 二级：索引 <-> 定长字符串片段
    # ================================================================

    def _index_to_segment(self, idx: int) -> str:
        L = self.index_str_len
        if idx == self.PAD_INDEX:
            return "-" * L
        return str(idx).rjust(L, "-")

    # ================================================================
    # 字符串 <-> 编码字符串
    # ================================================================

    def encode_str(self, s: str) -> str:
        vec = self._str_to_index_vec(s)
        return "".join(self._index_to_segment(i) for i in vec)

    def decode_to_index_list(self, encoded: str) -> List[int]:
        s = encoded.replace(self.full_pad_str, " ")
        s = s.replace("-", " ")
        return [int(p) for p in s.split()]

    def decode_to_string(self, encoded: str) -> str:
        indices = self.decode_to_index_list(encoded)
        chars: List[str] = []
        for idx in indices:
            if idx not in self.idx_to_char:
                raise KeyError(
                    f"索引 {idx} 不在 idx_to_char 中（共 {len(self.idx_to_char)} 个字符）"
                )
            ch = self.idx_to_char[idx]
            hex_str = self.char_to_utf8hex[ch]
            real_ch = bytes.fromhex(hex_str).decode("utf-8")
            chars.append(real_ch)
        return "".join(chars)

    def decode_to_value(self, encoded: str) -> Any:
        raw_str = self.decode_to_string(encoded)

        if raw_str in self.original_str_cache:
            return self.original_str_cache[raw_str]

        try:
            iv = int(raw_str)
        except (TypeError, ValueError):
            iv = None

        if iv is not None and iv in self.original_int_cache:
            return self.original_int_cache[iv]

        raise KeyError(f"拼接结果 {raw_str!r} 在原始数据备份中不存在")

    # ================================================================
    # 边编码
    # ================================================================

    @staticmethod
    def build_long_int_mapping(
        raw_edges: Iterable[Tuple[Any, Any]]
    ) -> Tuple[Set[Tuple[int, int]], List[int], Dict[int, Any]]:
        """
        新建静态函数：
        1. 建立边元素的索引值字典 elem_to_idx（按 (type, val) 区分避免碰撞）；
        2. 调用 IntPairBijectiveCodec 把边元素转为 int，再与索引字典值拼接成长整数；
        3. 长整数排序后保存为 list，用列表索引值重新组边返回给 MainController；
        4. 返回 (rebuilt_edges, sorted_long_ints, long_int_to_orig) 供出口还原。
        """
        edge_list = list(raw_edges)
        elem_to_idx: Dict[Tuple[type, Any], int] = {}
        idx_to_elem: Dict[int, Any] = {}
        idx_edges: Set[Tuple[int, int]] = set()

        for u, v in edge_list:
            ku = (type(u), u)
            if ku not in elem_to_idx:
                idx = len(elem_to_idx)
                elem_to_idx[ku] = idx
                idx_to_elem[idx] = u
            kv = (type(v), v)
            if kv not in elem_to_idx:
                idx = len(elem_to_idx)
                elem_to_idx[kv] = idx
                idx_to_elem[idx] = v
            iu = elem_to_idx[ku]
            iv = elem_to_idx[kv]
            idx_edges.add((min(iu, iv), max(iu, iv)))

        if not idx_edges:
            return set(), [], {}

        codec = IntPairBijectiveCodec(idx_edges)
        idx_width = len(str(len(elem_to_idx)))

        idx_to_long_int: Dict[int, int] = {}
        long_int_to_orig: Dict[int, Any] = {}
        for idx, orig_val in idx_to_elem.items():
            enc_str = codec.encode_str(codec.int_to_str[idx])
            enc_int = int.from_bytes(enc_str.encode("utf-8"), "big")
            long_int = int(f"{enc_int}{idx:0{idx_width}d}")
            idx_to_long_int[idx] = long_int
            long_int_to_orig[long_int] = orig_val

        sorted_long_ints = sorted(long_int_to_orig.keys())
        long_int_to_list_idx = {val: i for i, val in enumerate(sorted_long_ints)}

        rebuilt_edges: Set[Tuple[int, int]] = set()
        for u, v in edge_list:
            lu = idx_to_long_int[elem_to_idx[(type(u), u)]]
            lv = idx_to_long_int[elem_to_idx[(type(v), v)]]
            if lu != lv:
                i1 = long_int_to_list_idx[lu]
                i2 = long_int_to_list_idx[lv]
                rebuilt_edges.add((min(i1, i2), max(i1, i2)))

        return rebuilt_edges, sorted_long_ints, long_int_to_orig

    def _encode_edges(self) -> None:
        # 保留归一化 + 去重 + 排序
        normalized = sorted({
            (min(u, v), max(u, v))
            for u, v in self.edges
            if u != v
        })

        for eid, (u, v) in enumerate(normalized):
            enc_u = self.encode_str(self.int_to_str[u])
            enc_v = self.encode_str(self.int_to_str[v])

            self.original_pair_to_id[(u, v)] = eid
            self.id_to_original_pair[eid] = (u, v)
            self.encoded_pair_to_id[(enc_u, enc_v)] = eid
            self.id_to_encoded_pair[eid] = (enc_u, enc_v)

        for u, v in normalized:
            self.relation_map[u].add(v)
            self.relation_map[v].add(u)

    # ================================================================
    # 静态反解函数（参数统一用 set 输入）
    # ================================================================

    @staticmethod
    def decode_encoded_pairs_static(
        encoded_pairs: Set[Tuple[str, str]],
        utf8_hex_set: Set[str],
        full_pad_str: str,
        single_dash: str = "-",
        original_str_cache: Optional[Dict[str, Any]] = None,
        original_int_cache: Optional[Dict[int, Any]] = None,
    ) -> Set[Tuple[Any, Any]]:
        index_str_len = len(full_pad_str)
        if index_str_len <= 0:
            raise ValueError("full_pad_str 长度必须大于 0")
        if full_pad_str != single_dash * index_str_len:
            raise ValueError(
                f"full_pad_str({full_pad_str!r}) 必须由 {index_str_len} 个 "
                f"single_dash({single_dash!r}) 组成"
            )
        if not isinstance(utf8_hex_set, (set, frozenset)):
            raise TypeError(
                f"utf8_hex_set 必须是 set，实际收到 {type(utf8_hex_set).__name__}"
            )

        sorted_utf8_hex_list: List[str] = sorted(
            utf8_hex_set, key=lambda h: int(h, 16)
        )

        idx_to_char: Dict[int, str] = {}
        for i, hex_str in enumerate(sorted_utf8_hex_list):
            idx_to_char[i] = bytes.fromhex(hex_str).decode("utf-8")

        def _decode_one(encoded: str) -> Any:
            s = encoded.replace(full_pad_str, " ")
            s = s.replace(single_dash, " ")
            parts = s.split()

            chars: List[str] = []
            for p in parts:
                idx = int(p)
                if idx not in idx_to_char:
                    raise KeyError(
                        f"索引 {idx} 超出字符集合范围（共 {len(idx_to_char)} 个字符）"
                    )
                chars.append(idx_to_char[idx])
            raw_str = "".join(chars)

            if original_str_cache is not None and raw_str in original_str_cache:
                return original_str_cache[raw_str]

            if original_int_cache is not None:
                try:
                    iv = int(raw_str)
                except (TypeError, ValueError):
                    iv = None
                if iv is not None and iv in original_int_cache:
                    return original_int_cache[iv]

            raise KeyError(f"拼接结果 {raw_str!r} 在原始数据备份中不存在")

        result: Set[Tuple[Any, Any]] = set()
        for enc_u, enc_v in encoded_pairs:
            u = _decode_one(enc_u)
            v = _decode_one(enc_v)
            if u == v:
                continue
            if isinstance(u, int) and isinstance(v, int):
                result.add((min(u, v), max(u, v)))
            else:
                result.add((u, v))
        return result


# ==========================================
# 静态方法类 (StaticMethod)
# ==========================================
class StaticMethod:
    @staticmethod
    def input_file_lines(input_file: str) -> List[Tuple[Any, Any]]:
        """从文件读取边数据（支持整数与字符串节点标签，自动跳过空行与 # 注释行）。"""
        def _parse_node(token: str) -> Any:
            try:
                val = int(token)
                return val if str(val) == token else token
            except ValueError:
                return token

        lines: List[Tuple[Any, Any]] = []
        with open(input_file, "r", encoding="utf-8", errors="ignore") as f:
            for raw in f:
                s = raw.strip()
                if not s or s.startswith("#"):
                    continue
                parts = re.split(r"[,\s]+", s)
                if len(parts) < 2:
                    continue
                u, v = _parse_node(parts[0]), _parse_node(parts[1])
                lines.append((u, v))
        return lines


    @staticmethod
    def compute_components_and_rank(
        global_edges: Set[Tuple[int, int]]
    ) -> Tuple[int, int, bool, int, int]:
        """
        静态计算连通分量数量与目标秩 target_rank。

        返回:
            (components, target_rank, is_connected, V, E)

        其中:
            components   = 连通分量数量 C
            target_rank  = E - V + C，即电路秩 / Betti Number / 基本环数量
            is_connected = 是否只有一个连通分量
            V            = 出现在边中的节点数
            E            = 去重、去自环后的无向边数
        """
        # 无向边规范化，去掉自环
        edges = {(min(u, v), max(u, v)) for u, v in global_edges if u != v}

        adj: Dict[int, Set[int]] = defaultdict(set)
        nodes: Set[int] = set()

        for u, v in edges:
            adj[u].add(v)
            adj[v].add(u)
            nodes.add(u)
            nodes.add(v)

        visited: Set[int] = set()
        components = 0

        # BFS 计算连通分量
        for start in nodes:
            if start in visited:
                continue

            components += 1
            q = deque([start])
            visited.add(start)

            while q:
                cur = q.popleft()
                for nxt in adj[cur]:
                    if nxt not in visited:
                        visited.add(nxt)
                        q.append(nxt)

        E = len(edges)
        V = len(nodes)
        target_rank = E - V + components
        is_connected = (components == 1)

        return components, target_rank, is_connected, V, E

    @staticmethod
    def get_connected_components_edges(
        global_edges: Set[Tuple[int, int]]
    ) -> List[Set[Tuple[int, int]]]:
        """
        利用 BFS 探索连通分量，并将全局图物理切分成多个连通量为 1 的子图边集。
        返回: List[Set[Tuple[int, int]]]
        """
        edges = {(min(u, v), max(u, v)) for u, v in global_edges if u != v}
        if not edges:
            return []

        adj: Dict[int, Set[int]] = defaultdict(set)
        nodes: Set[int] = set()
        for u, v in edges:
            adj[u].add(v)
            adj[v].add(u)
            nodes.add(u)
            nodes.add(v)

        visited: Set[int] = set()
        components_edges: List[Set[Tuple[int, int]]] = []

        for start in nodes:
            if start in visited:
                continue

            comp_nodes: Set[int] = set()
            q = deque([start])
            visited.add(start)

            while q:
                cur = q.popleft()
                comp_nodes.add(cur)
                for nxt in adj[cur]:
                    if nxt not in visited:
                        visited.add(nxt)
                        q.append(nxt)

            comp_edges = {
                (u, v)
                for u in comp_nodes
                for v in adj[u]
                if u < v
            }
            if comp_edges:
                components_edges.append(comp_edges)

        return components_edges

    @staticmethod
    def extract_chord_set(global_edges: Set[Tuple[int, int]]):
        """确定性地提取弦边集和树边集（低度优先策略）"""
        normalized_global = set()
        full_adj = defaultdict(list)
        nodes_set = set()
        for u, v in global_edges:
            u, v = (u, v) if u < v else (v, u)
            normalized_global.add((u, v))
            full_adj[u].append(v)
            full_adj[v].append(u)
            nodes_set.add(u)
            nodes_set.add(v)
        node_degree = {node: len(neighbors) for node, neighbors in full_adj.items()}
        for node in full_adj:
            full_adj[node].sort(key=lambda neighbor: (node_degree[neighbor], neighbor))
        visited = set()
        tree_edges = set()
        tree_adj = defaultdict(list)
        all_nodes = sorted(nodes_set, key=lambda node: (node_degree[node], node))
        for start_node in all_nodes:
            if start_node not in visited:
                queue = deque([(start_node, -1)])
                visited.add(start_node)
                while queue:
                    curr, parent = queue.popleft()
                    for neighbor in full_adj[curr]:
                        if neighbor == parent:
                            continue
                        if neighbor not in visited:
                            visited.add(neighbor)
                            edge = (min(curr, neighbor), max(curr, neighbor))
                            tree_edges.add(edge)
                            tree_adj[curr].append(neighbor)
                            tree_adj[neighbor].append(curr)
                            queue.append((neighbor, curr))
        chord_edges = normalized_global - tree_edges
        return chord_edges, tree_edges, tree_adj

    @staticmethod
    def _validate_and_build_local_path(
        path: Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]],
        adj: Dict[int, Set[int]],
        expected_edge_count_diff: int,
    ) -> Optional[Tuple[Set[int], Dict[int, Set[int]]]]:
        """通用路径/环基础校验。路径 diff=-1，环 diff=0。返回 (path_set, local_adj) 或 None。"""
        path_set = set(path[2])
        path_edges = set(path[1])
        if len(path_set) < 3 or len(path_edges) != len(path_set) + expected_edge_count_diff:
            return None
        for u, v in path_edges:
            if u == v or u not in path_set or v not in path_set:
                return None
        local_adj: Dict[int, Set[int]] = defaultdict(set)
        for u, v in path_edges:
            local_adj[u].add(v)
            local_adj[v].add(u)
        start = next(iter(path_set))
        visited = {start}
        queue = deque([start])
        while queue:
            node = queue.popleft()
            for neighbor in local_adj.get(node, set()):
                if neighbor not in visited:
                    visited.add(neighbor)
                    queue.append(neighbor)
        if len(visited) != len(path_set):
            return None
        return (path_set, local_adj)

    @staticmethod
    def verify_chordless_path(path: Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]], adj: Dict[int, Set[int]]) -> bool:
        """验证给定路径是否为无弦路径。"""
        result = StaticMethod._validate_and_build_local_path(path, adj, -1)
        if result is None:
            return False
        path_set, local_adj = result
        endpoints = 0
        for node in path_set:
            local_deg = len(local_adj.get(node, set()))
            global_induced_deg = len(adj.get(node, set()) & path_set)
            if local_deg != global_induced_deg:
                return False
            if local_deg == 1:
                endpoints += 1
            elif local_deg != 2:
                return False
        return endpoints == 2

    @staticmethod
    def verify_chordless_cycle(path: Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]], adj: Dict[int, Set[int]]) -> bool:
        """验证给定结构是否为无弦环。"""
        result = StaticMethod._validate_and_build_local_path(path, adj, 0)
        if result is None:
            return False
        path_set, local_adj = result
        for node in path_set:
            local_deg = len(local_adj.get(node, set()))
            global_induced_deg = len(adj.get(node, set()) & path_set)
            if local_deg != 2 or global_induced_deg != 2:
                return False
        return True

    @staticmethod
    def generate_chordless_mapping(
        path: Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]], adj: Dict[int, Set[int]]
    ) -> Tuple[List[int], List[int]]:
        """生成给定无弦路径的端点与中间节点分类。"""
        result = StaticMethod._validate_and_build_local_path(path, adj, -1)
        if result is None:
            return [], []
        path_set, local_adj = result
        endpoints: List[int] = []
        midpoints: List[int] = []
        for node in path_set:
            local_deg = len(local_adj.get(node, set()))
            global_induced_deg = len(adj.get(node, set()) & path_set)
            if local_deg != global_induced_deg:
                return [], []
            if local_deg == 1:
                endpoints.append(node)
            elif local_deg == 2:
                midpoints.append(node)
            else:
                return [], []
        return (endpoints, midpoints) if len(endpoints) == 2 else ([], [])

    @staticmethod
    def _final_incremental_reduction(global_edges: Set[Tuple[int, int]], candidates: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]], global_target_rank: int, initial_basis: Optional[List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]] = None
                                     ) -> Tuple[List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]], List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]], Set[Tuple[int, int]], bool]:
        """统一增量消元接口"""
        Debug.info(f"🚀 _final_incremental_reduction 启动 | 候选数: {len(candidates)} | 初始基: {len(initial_basis) if initial_basis else 0}")
        global_edges = {(min(u, v), max(u, v)) for u, v in global_edges}
        initial_basis_candidates = initial_basis if initial_basis else []
        candidates = candidates if candidates else []
        cycle_candidates, path_candidates = [], []
        all_candidates = candidates + initial_basis_candidates
        for cyc in all_candidates:
            if not cyc or len(cyc) < 3:
                continue
            node_count, edge_count = len(cyc[2]), len(cyc[1])
            if edge_count == node_count:
                cycle_candidates.append(cyc)
            elif edge_count + 1 == node_count:
                path_candidates.append(cyc)
        Debug.info(f"📊 候选分类 | 环: {len(cycle_candidates)} | 路径: {len(path_candidates)}")

        def bucket_and_sort(candidates):
            buckets = defaultdict(list)
            for cyc in candidates:
                buckets[len(cyc[2])].append(cyc)
            result = []
            for length in sorted(buckets):
                unique = list(set(buckets[length]))
                unique.sort(key=lambda c: max(c[2]) if c[2] else -1, reverse=True)
                result.extend(unique)
            return result

        sorted_cycle_candidates = bucket_and_sort(cycle_candidates)
        sorted_path_candidates = bucket_and_sort(path_candidates)
        reducer = BlockwiseCycleReducer(global_edges, [])
        cycles_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []

        if sorted_cycle_candidates:
            cycles_basis, is_full = CSRBlackholeDevourer._final_incremental_reduction(global_edges, sorted_cycle_candidates, global_target_rank)
        cycles_basis_sorted = sorted(cycles_basis, key=lambda c: len(c[2]), reverse=False)
        final_cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        final_paths: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        path_edges = set()
        for cycle in cycles_basis_sorted:
            if reducer.add_candidate(cycle):
                final_cycles.append(cycle)
                if len(final_cycles) >= global_target_rank:
                    break
        for path in sorted_path_candidates:
            if reducer.check_independent(path):
                final_paths.append(path)
                path_edges.update(path[1])
        is_full = len(final_cycles) >= global_target_rank
        Debug.info(f"✅ _final_incremental_reduction 完成 | 环基: {len(final_cycles)} | 路径边: {len(path_edges)} | 满秩: {is_full}")
        return final_cycles, final_paths, path_edges, is_full


    # ================================================================
    # 3. 黑洞反查探针
    # ================================================================
    @staticmethod
    def verify_local_blackhole(
        global_edges: Set[Tuple[int, int]],
        candidates: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]
    ) -> Tuple[bool, bool, bool]:
        if not candidates:
            return False, False, False

        global_edges = {(min(u, v), max(u, v)) for u, v in global_edges}
        global_data_init = DataInitialization(global_edges)
        global_target_rank = global_data_init.target_rank

        local_edges = set()
        for cyc in candidates:
            local_edges.update(cyc[1])
        local_edges = {(min(u, v), max(u, v)) for u, v in local_edges}

        if not local_edges:
            return False, False, False

        local_nodes, adj = set(), defaultdict(set)
        for u, v in local_edges:
            local_nodes.update([u, v])
            adj[u].add(v)
            adj[v].add(u)

        visited, components = set(), 0
        for node in local_nodes:
            if node in visited:
                continue
            components += 1
            q = deque([node])
            visited.add(node)
            while q:
                curr = q.popleft()
                for nbr in adj[curr]:
                    if nbr not in visited:
                        visited.add(nbr)
                        q.append(nbr)

        local_target_rank = len(local_edges) - len(local_nodes) + components
        is_black = components == 1

        cycle_candidates = [cyc for cyc in candidates if len(cyc[2]) == len(cyc[1])]
        reduced_basis, _ = CSRBlackholeDevourer._final_incremental_reduction(
            global_edges, cycle_candidates, local_target_rank
        )
        actual_rank = len(reduced_basis)
        is_full_local = actual_rank == local_target_rank
        is_global_edges = local_edges == global_edges and local_target_rank == global_target_rank

        Debug.info(
            f"🔍 verify_local_blackhole | "
            f"局部边={len(local_edges)} | 局部点={len(local_nodes)} | "
            f"components={components} | 目标秩={local_target_rank} | "
            f"实际秩={actual_rank} | black={is_black} | "
            f"full={is_full_local} | global={is_global_edges}"
        )
        return is_black, is_full_local, is_global_edges



# ==========================================
# 数据初始化 (DataInitialization)
# ==========================================
class DataInitialization:
    """
    数据初始化类，负责构建图的邻接表、计算连通分量、计算目标电路秩（Betti Number），
    以及生成基于 BFS 的生成树基础环（Fundamental Cycles）。

    ✅ 所有图算法逻辑已下沉到 StaticMethod，本类只负责组装与调用。
    """
    def __init__(self, global_edges: Set[Tuple[int, int]], debug: bool = True):
        self.debug = debug
        start_t = time.time()

        # ---- 边规范化（去自环 + min/max） ----
        self.global_edges: Set[Tuple[int, int]] = {
            (min(u, v), max(u, v)) for u, v in global_edges if u != v
        }

        # ---- 构建邻接表 + 边 ID ----
        self.adj: Dict[int, Set[int]] = defaultdict(set)
        self.edge_to_eid: Dict[Tuple[int, int], int] = defaultdict(int)
        self.node_to_edges: Dict[int, Set[Tuple[int, int]]] = defaultdict(set)
        for idx, edge in enumerate(sorted(self.global_edges)):
            u, v = min(edge), max(edge)
            self.adj[u].add(v)
            self.adj[v].add(u)
            self.edge_to_eid[(u, v)] = idx
            self.node_to_edges[u].add((u, v))
            self.node_to_edges[v].add((u, v))

        # ---- 节点集 ----
        self.nodes: Set[int] = set()
        for u, v in self.global_edges:
            self.nodes.add(u)
            self.nodes.add(v)

        self.mapping: Dict[Tuple[int, int], Set[int]] = {}
        self.target_rank = -1

        self.time_start = time.time()

        if self.debug:
            Debug.detail(
                f"[DataInit] _build_graph 完成  E={len(self.global_edges)}, "
                f"V={len(self.nodes)}  [{time.time() - start_t:.4f}s]"
            )

        # ============================================================
        # ✅ 调用 StaticMethod：连通分量数量 + 目标秩 + 连通性
        #    (C, target_rank, is_connected, V, E)
        # ============================================================
        _t = time.time()
        (
            self.connected_components_count,
            self.target_rank,
            self.is_connected,
            _V,
            _E,
        ) = StaticMethod.compute_components_and_rank(self.global_edges)

        if self.debug:
            Debug.detail(
                f"[DataInit] 连通分量计算: C={self.connected_components_count} "
                f"({'连通' if self.is_connected else '非连通'})  [{time.time() - _t:.4f}s]"
            )
            Debug.info(
                f"[DataInit] E={_E}, V={_V}, C={self.connected_components_count} "
                f"=> 目标秩(Target Rank) = {self.target_rank}"
            )

        # ============================================================
        # ✅ 调用 StaticMethod：拆分每个连通分量的边集
        #    供 FHBackMapperFinal 等下游使用
        # ============================================================
        self.connected_components_edges: List[Set[Tuple[int, int]]] = (
            StaticMethod.get_connected_components_edges(self.global_edges)
        )

        # ---- 为 FHBackMapperFinal 预留 ----
        self.edge_to_cycles: Dict[
            Tuple[int, int],
            List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]
        ] = defaultdict(list)
        self.edge_to_cycles_deferred: Dict[
            Tuple[int, int], Tuple[Set, Set, Set, Set]
        ] = defaultdict(lambda: (set(), set(), set(), set()))
        self.dfs_dirs_deferred: Dict[Tuple[int, int], Tuple] = {}

        # ---- 弦边到基本环的映射 ----
        self.basis: List[
            Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]
        ] = []
        self.chord_to_cycle: Dict[
            Tuple[int, int],
            Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]
        ] = defaultdict(lambda: (frozenset(), frozenset(), frozenset()))

        self.node_to_other_edges: Dict[int, Set[Tuple[int, int]]] = defaultdict(set)
        self.edges_closed_cycles_len_mapping: Dict[int, Set[Tuple[int, int]]] = defaultdict(set)

        # ---- 生成全局生成树基本环 ----
        self.basis, self.chord_to_cycle = self.build_global_spanning_tree_basis()
        self.duration = time.time() - self.time_start

    # ================================================================
    # 全局生成树基本环
    #   - 起点选择 + 低度优先 BFS 建树：类内闭包，完全自包含
    #   - 本方法只做：弦边 → 树上唯一路径 → 基本环三元组
    # ================================================================
    def build_global_spanning_tree_basis(
        self,
        edges_closed_cycles_len_mapping: Optional[Dict[int, Set[Tuple[int, int]]]] = None,
    ) -> Tuple[
        List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
        Dict[Tuple[int, int],
            Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]
    ]:
        """
        全局生成树基本环生成器。

        参数:
            edges_closed_cycles_len_mapping:
                - 外部传入的“环长 → 边集”映射。
                - 若为 None，则回退使用 self.edges_closed_cycles_len_mapping。
                - 生成树起点选择规则：
                    取该映射中最大的 key（最长环长）对应的边集，
                    收集其全部端点，在该边集构成的子图内，
                    选“邻接数最少（并列取节点号最小）”的点作为 BFS 根。
                - 若映射为空 / None 且 self 里也为空，则退化为纯低度优先。
        """
        t0 = time.time()

        normalized_global = self.global_edges
        if not normalized_global:
            Debug.info("🌲 全局生成树 | 空图")
            return [], {}

        # ✅ 外部优先，其次回退 self
        mapping_source: Dict[int, Set[Tuple[int, int]]] = (
            edges_closed_cycles_len_mapping
            if edges_closed_cycles_len_mapping is not None
            else self.edges_closed_cycles_len_mapping
        )

        # ============================================================
        # 闭包 1：选生成树根节点
        #   - 从 mapping_source 的最长环长桶子图里取邻接数最少的端点
        # ============================================================
        def _pick_preferred_start() -> Optional[int]:
            if not mapping_source:
                return None
            longest_len = max(mapping_source.keys())
            longest_edges = mapping_source[longest_len]

            # ✅ 在 longest_edges 这个子图里统计每个端点的邻接数
            sub_deg: Dict[int, int] = defaultdict(int)
            for eu, ev in longest_edges:
                sub_deg[eu] += 1
                sub_deg[ev] += 1

            if not sub_deg:
                return None

            # 桶内邻接最少；并列取节点号最小
            preferred = min(sub_deg.keys(), key=lambda n: (sub_deg[n], n))
            Debug.info(
                f"🌲 生成树起点偏好 | 最长环长={longest_len} | "
                f"候选节点数={len(sub_deg)} | "
                f"起点={preferred} (桶内邻接数={sub_deg[preferred]})"
            )
            return preferred

        # ============================================================
        # 闭包 2：低度优先 BFS 建树（支持指定根）
        # ============================================================
        def _build_tree(
            root: Optional[int],
        ) -> Tuple[
            Set[Tuple[int, int]],                       # chord_edges
            Set[Tuple[int, int]],                       # tree_edges
            Dict[int, List[int]],                       # tree_adj
        ]:
            full_adj: Dict[int, List[int]] = defaultdict(list)
            nodes_set: Set[int] = set()
            for u, v in normalized_global:
                full_adj[u].append(v)
                full_adj[v].append(u)
                nodes_set.add(u)
                nodes_set.add(v)

            node_degree = {n: len(full_adj[n]) for n in nodes_set}
            for n in full_adj:
                full_adj[n].sort(key=lambda nb: (node_degree[nb], nb))

            order = sorted(nodes_set, key=lambda n: (node_degree[n], n))
            # ✅ 若指定根且存在，提到最前，其余保持原序
            if root is not None and root in nodes_set:
                order.remove(root)
                order.insert(0, root)

            visited: Set[int] = set()
            tree_edges: Set[Tuple[int, int]] = set()
            tree_adj: Dict[int, List[int]] = defaultdict(list)

            for start in order:
                if start in visited:
                    continue
                visited.add(start)
                q = deque([start])
                while q:
                    curr = q.popleft()
                    for nb in full_adj[curr]:
                        if nb in visited:
                            continue
                        visited.add(nb)
                        edge = (min(curr, nb), max(curr, nb))
                        tree_edges.add(edge)
                        tree_adj[curr].append(nb)
                        tree_adj[nb].append(curr)
                        q.append(nb)

            chord_edges = normalized_global - tree_edges
            return chord_edges, tree_edges, tree_adj

        # ============================================================
        # 执行闭包：先选根，再建树
        # ============================================================
        root = _pick_preferred_start()
        chord_edges, tree_edges, tree_adj = _build_tree(root)

        # ---- 边 ID 映射（保持与 self.edge_to_eid 一致） ----
        edge_to_eid = self.edge_to_eid

        # ---- 生成基本环 ----
        fundamental_cycles: List[
            Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]
        ] = []
        chord_to_cycle: Dict[
            Tuple[int, int],
            Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]
        ] = {}

        def bfs_path(src: int, dst: int) -> Optional[List[int]]:
            """在生成树中查找 src → dst 的唯一路径"""
            if src == dst:
                return [src]
            parent_in_tree: Dict[int, int] = {}
            q = deque([src])
            parent_in_tree[src] = -1
            found = False
            while q:
                curr = q.popleft()
                if curr == dst:
                    found = True
                    break
                for nb in tree_adj[curr]:
                    if nb not in parent_in_tree:
                        parent_in_tree[nb] = curr
                        q.append(nb)
            if not found:
                return None
            path: List[int] = []
            cur = dst
            while cur != -1:
                path.append(cur)
                cur = parent_in_tree[cur]
            path.reverse()
            return path

        for u, v in sorted(chord_edges):
            path = bfs_path(u, v)
            if path is None or len(path) < 2:
                Debug.warn(f"⚠️ 路径查找失败：边 ({u},{v})")
                continue

            full_path = path
            if len(full_path) < 3:
                continue

            # 构建环边集（路径边 + 弦边）
            cycle_edges: Set[Tuple[int, int]] = set()
            for i in range(len(full_path) - 1):
                a, b = full_path[i], full_path[i + 1]
                cycle_edges.add((min(a, b), max(a, b)))

            chord_edge = (min(u, v), max(u, v))
            cycle_edges.add(chord_edge)

            # 校验所有边都在全局边集中
            missing = [e for e in cycle_edges if e not in edge_to_eid]
            if missing:
                Debug.warn(
                    f"⚠️ 边缺失：{missing}，弦边=({u},{v})，路径={full_path}"
                )
                continue

            cycle_nodes = frozenset(full_path)
            cycle_eids = frozenset(edge_to_eid[e] for e in cycle_edges)

            cycle_tuple = (cycle_eids, frozenset(cycle_edges), cycle_nodes)
            fundamental_cycles.append(cycle_tuple)
            chord_to_cycle[chord_edge] = cycle_tuple

        # ---- 与理论秩对比 ----
        theoretical_rank = (
            len(normalized_global)
            - len(self.nodes)
            + self.connected_components_count
        )
        if len(fundamental_cycles) != theoretical_rank:
            Debug.warn(
                f"⚠️ 全局生成树环数异常 | 实际={len(fundamental_cycles)} "
                f"理论秩={theoretical_rank}"
            )

        self.basis = fundamental_cycles
        self.chord_to_cycle = chord_to_cycle

        Debug.info(
            f"🌲 全局生成树完成 | 边={len(normalized_global)} 点={len(self.nodes)} "
            f"分量={self.connected_components_count} | "
            f"树边={len(tree_edges)} 弦边={len(chord_edges)} | "
            f"基本环={len(fundamental_cycles)} (理论秩={theoretical_rank})"
        )
        Debug.timing("✔ 全局生成树完成", time.time() - t0)
        return self.basis, self.chord_to_cycle




# =====================================================
# BlockwiseCycleReducer (基于 CSR 稀疏矩阵维度的独立消元)
# =====================================================
class BlockwiseCycleReducer:
    def __init__(
        self,
        global_edges: Set[Tuple[int, int]],
        candidates: Optional[List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]] = None,
        freq_candidates: Optional[List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]] = None,
    ) -> None:
        Debug.class_debug(__class__.__name__, "Initializing BlockwiseCycleReducer")
        self.global_edges: Set[Tuple[int, int]] = {(u, v) if u < v else (v, u) for u, v in global_edges if u != v}
        self.candidates: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = candidates or []
        self._freq_source = freq_candidates if freq_candidates is not None else self.candidates

        self.edge_to_idx: Dict[Tuple[int, int], int] = {}
        self.eid_to_edge: Dict[int, Tuple[int, int]] = {}
        self.edge_freq: Dict[Tuple[int, int], int] = {}
        self.edges_to_cycles_mapping: Dict[Tuple[int, int], List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]] = {}

        self.global_edges, self.edge_to_idx = self._build_graph()
        self.eid_count: int = len(self.edge_to_idx)

        # 统一输出结构
        self.valid_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []

        # CSR 稀疏分块引擎专属状态（256-bit 块宽，仅存非零块，原地异或）
        self.block_shift: int = 8
        self.block_mask: int = 255
        self.block_size: int = 256
        self.candidate_map: Dict[int, Tuple[Tuple[int, int], ...]] = {}

        self._preload_historical_candidate()

    def _build_graph(self) -> Tuple[Set[Tuple[int, int]], Dict[Tuple[int, int], int]]:
        """
        构建紧凑局部 EID 映射：
        - 若提供候选环频次来源，仅给实际出现过的活跃边（freq > 0）分配 EID，直接放弃空 EID；
        - 按出现频次降序分配 EID（高频边低 EID 聚集在低块，稀有边高 EID 优先做主元降低 Fill-in）。
        """
        g_edges = self.global_edges
        if self._freq_source:
            edges_to_cycles: Dict[Tuple[int, int], List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]] = defaultdict(list)
            for cyc in self._freq_source:
                if isinstance(cyc, tuple) and len(cyc) == 3 and cyc[1]:
                    for u, v in cyc[1]:
                        e = (u, v) if u < v else (v, u)
                        if e in g_edges:
                            edges_to_cycles[e].append(cyc)
            self.edges_to_cycles_mapping = edges_to_cycles
            edge_freq = {e: len(cs) for e, cs in edges_to_cycles.items()}
            self.edge_freq = edge_freq
            ordered_edges = sorted(edge_freq.keys(), key=lambda e: (-edge_freq[e], e))
        else:
            ordered_edges = sorted(g_edges)

        edge_to_idx = self.edge_to_idx
        eid_to_edge = self.eid_to_edge
        for eid, edge in enumerate(ordered_edges):
            edge_to_idx[edge] = eid
            eid_to_edge[eid] = edge

        return g_edges, edge_to_idx

    def _preload_historical_candidate(self) -> None:
        for cyc in self.candidates:
            self.add_candidate(cyc)

    def eids_to_vector(
        self,
        cycle: Tuple[
            FrozenSet[int],
            FrozenSet[Tuple[int, int]],
            FrozenSet[int]
        ]
    ) -> Dict[int, int]:
        """根据 cycle[1] 构建稀疏分块字典 {block_id: block_mask}，跳过所有空块。"""
        if not isinstance(cycle, tuple) or len(cycle) != 3:
            return {}

        edges = cycle[1]
        nodes = cycle[2]
        if not edges or not nodes:
            return {}

        n_edges = len(edges)
        n_nodes = len(nodes)
        if n_edges != n_nodes and n_edges != n_nodes - 1:
            return {}

        edge_to_idx = self.edge_to_idx
        eid_to_edge = self.eid_to_edge
        g_edges = self.global_edges
        shift = self.block_shift
        mask = self.block_mask
        vec: Dict[int, int] = {}

        for u, v in edges:
            e = (u, v) if u < v else (v, u)
            eid = edge_to_idx.get(e, -1)
            if eid == -1:
                if e not in g_edges:
                    return {}
                eid = self.eid_count
                edge_to_idx[e] = eid
                eid_to_edge[eid] = e
                self.eid_count += 1
            blk = eid >> shift
            bit = 1 << (eid & mask)
            nv = vec.get(blk, 0) ^ bit
            if nv:
                vec[blk] = nv
            else:
                vec.pop(blk, None)

        return vec

    def find_pivot_and_reduce(self, vec: Dict[int, int]) -> Tuple[Dict[int, int], Optional[int]]:
        cand_map = self.candidate_map
        shift = self.block_shift
        while vec:
            max_blk = max(vec)
            pivot = (max_blk << shift) + vec[max_blk].bit_length() - 1
            basis_items = cand_map.get(pivot)
            if basis_items is None:
                return vec, pivot
            for blk, bval in basis_items:
                nv = vec.get(blk, 0) ^ bval
                if nv:
                    vec[blk] = nv
                else:
                    vec.pop(blk, None)
        return vec, None

    def check_independent(self, cyc: Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]) -> bool:
        if not isinstance(cyc, tuple) or len(cyc) != 3 or not cyc[1]:
            return False
        vec = self.eids_to_vector(cyc)
        if not vec:
            return False
        _, pivot = self.find_pivot_and_reduce(vec)
        return pivot is not None

    def add_candidate(self, cyc: Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]) -> Optional[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
        if not isinstance(cyc, tuple) or len(cyc) != 3 or not cyc[1]:
            return None
        vec = self.eids_to_vector(cyc)
        if not vec:
            return None
        reduced_vec, pivot = self.find_pivot_and_reduce(vec)
        if pivot is not None:
            self.candidate_map[pivot] = tuple(reduced_vec.items())
            self.valid_basis.append(cyc)
            return cyc
        return None





# ==========================================
# 动态级联权重管理器 (Cascade Weight Manager)
# ==========================================
class CascadeWeightManager:
    """
    动态级联权重管理器。
    核心排序：基于未覆盖边的边频率排序
    自动冷热切换：候选环数量 > 全局秩 → 热边优先，否则冷边优先
    """
    def __init__(self, global_edges: Set[Tuple[int, int]],
                 candidates: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
                 new_edges: Optional[Set[Tuple[int, int]]] = None):
        # ---------- 基础数据 ----------
        self.global_edges = {(u, v) if u < v else (v, u) for u, v in global_edges if u != v}
        gd = DataInitialization(self.global_edges)
        self.global_adj = gd.adj
        self.global_edge_to_eid = gd.edge_to_eid
        self.global_target_rank = gd.target_rank

        # ---------- 无弦环校验过滤 ----------
        original_count = len(candidates)
        candidates = [cyc for cyc in candidates
                            if StaticMethod.verify_chordless_cycle(cyc, self.global_adj) or StaticMethod.verify_chordless_path(cyc, self.global_adj)]
        filtered_count = len(candidates)
        if original_count != filtered_count:
            Debug.info(f"无弦环过滤: {original_count} -> {filtered_count}")

        self.candidates = candidates
        self.sort_candidates_list: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []

        # ---------- 未覆盖边 ----------
        if new_edges is None:
            self.new_edges = self.global_edges.copy()
        else:
            self.new_edges = {(u, v) if u < v else (v, u) for u, v in new_edges if u != v}

        # ---------- 边频率统计 ----------
        self.edge_freq: Dict[Tuple[int, int], int] = defaultdict(int)

        # ---------- 自动冷热切换 ----------
        self.use_hot = len(self.candidates) > self.global_target_rank
        self.descending_weight = self.use_hot  # True=热边优先，False=冷边优先

        Debug.info(f"权重管理器初始化，候选环数={len(candidates)}，"
                   f"全局秩={self.global_target_rank}，"
                   f"未覆盖边数={len(self.new_edges)}，"
                   f"策略={'热边' if self.use_hot else '冷边'}排序")

    # ============================================================
    # 构建热度图：统计未覆盖边的频率（直接使用 cycle[1]）
    # ============================================================
    def _build_heat_map(self):
        """构建热度图：统计每个未覆盖边在候选环中出现的频率"""
        if not self.new_edges:
            Debug.warn("  ⚠️ 未覆盖边集合为空，跳过热度图构建")
            return

        t_start = time.time()
        self.edge_freq.clear()

        for c in self.candidates:
            for edge in c[1]:          # 直接使用存储的边集合
                if edge in self.new_edges:
                    self.edge_freq[edge] += 1

        elapsed = time.time() - t_start
        Debug.info(f"  [热度图] 统计完成，耗时 {elapsed:.2f}s，"
                  f"有热度的边数: {len(self.edge_freq)}")

    # ============================================================
    # CSR 排序（静态）—— 从真实边集重新映射 EID，保证 pivot 正确
    # ============================================================
    @staticmethod
    def final_CSR_dimension_sort(global_edges, candidates) -> List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
        t_start = time.time()

        # ✅ 统一 EID 空间：按 (min,max) 标准化 + 排序后编号
        normalized_edges = sorted((min(u, v), max(u, v)) for u, v in global_edges if u != v)
        edge_to_eid: Dict[Tuple[int, int], int] = {edge: i for i, edge in enumerate(normalized_edges)}

        scored = []
        for cyc in candidates:
            # ✅ 用 cycle[1]（权威真实边集）重新映射，绝不使用 cyc[0] 的缓存 EID
            eids = {
                edge_to_eid[(min(u, v), max(u, v))]
                for u, v in cyc[1]
                if (min(u, v), max(u, v)) in edge_to_eid
            }
            if eids:
                pivot = max(eids)
                scored.append((len(cyc[2]), pivot, cyc))

        scored.sort(key=lambda x: (x[0], -x[1]))
        result = [cyc for _, _, cyc in scored]

        Debug.info(f"[CSR排序] 耗时 {time.time()-t_start:.2f}s，环数: {len(result)}")
        return result


# ==========================================
# CSR 黑洞噬元引擎 (CSR Blackhole Devourer)
# ==========================================
class CSRBlackholeDevourer:
    class Mode(enum.Enum):
        SAFE_ELIMINATION = "安全消元"
        STANDARD_PROBE = "常规探测"
        ALTERNATING_ANNIHILATION = "交替湮灭"
        COMPLETED = "完成"

    DEFAULT_ENABLE_PROGRESS_BAR = True

    class State:
        def __init__(self, pending_cycles: List[Tuple[int, Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]], total_cycles: int):
            self.valid_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
            self.valid_basis_edges: List[FrozenSet[Tuple[int, int]]] = []   # frozenset
            self.pending_cycles = pending_cycles          # (pivot, cycle)
            self.failed_cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
            self.blackhole_edges: Set[Tuple[int, int]] = set()
            self.is_blackhole_active: bool = False
            self.current_mode = CSRBlackholeDevourer.Mode.STANDARD_PROBE
            self.total_cycles: int = total_cycles
            self.safe_elimination_count: int = 0
            self.annihilation_count: int = 0
            self.last_render_time: float = 0.0
            self.last_bh_log_time: float = 0.0
            self.last_switch_log_time: float = 0.0
            self._reserved_cycles: List[Tuple[int, Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]] = []
            self._processed_count: int = 0
            self._rejected_count: int = 0
            self._bh_call_count: int = 0
            self._bh_total_time: float = 0.0

        def add_basis(self, cycle: Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]], edges: FrozenSet[Tuple[int, int]]):
            self.valid_basis.append(cycle)
            self.valid_basis_edges.append(edges)

        def switch_mode(self, new_mode):
            self.current_mode = new_mode
            return new_mode

        def update_pending(self, new_pending) -> int:
            self.pending_cycles = new_pending
            return len(new_pending)

        def clear_failed(self):
            self.failed_cycles.clear()

    def __init__(self,
                 global_edges: Set[Tuple[int, int]],
                 candidates: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
                 global_target_rank: int,
                 enable_progress_bar: Optional[bool] = None):
        self.global_edges: Set[Tuple[int, int]] = {(u, v) if u < v else (v, u) for u, v in global_edges if u != v}
        self.global_target_rank = global_target_rank
        self.enable_progress_bar = (
            self.DEFAULT_ENABLE_PROGRESS_BAR
            if enable_progress_bar is None
            else enable_progress_bar
        )
        self.start_time = time.time()
        self.engine_name = "\nCSRBlackholeDevourer"

        self.adj = defaultdict(set)
        for u, v in self.global_edges:
            self.adj[u].add(v)
            self.adj[v].add(u)

        self.reducer = BlockwiseCycleReducer(self.global_edges, [])
        self.edge_to_idx = self.reducer.edge_to_idx

        # 初始排序（使用统一的排序器）
        self.sorted_cycles = CascadeWeightManager.final_CSR_dimension_sort(
            self.global_edges, candidates
        )


        self.total_candidate_count = len(self.sorted_cycles)

        # 预消元
        pre_limit = min(self.global_target_rank, len(self.sorted_cycles))
        temp_state = self.State([], 0)
        for cycle in self.sorted_cycles[:pre_limit]:
            added = self.reducer.add_candidate(cycle)
            if added is not None:
                edges = added[1]   # frozenset
                if edges:
                    temp_state.add_basis(added, edges)
            else:
                temp_state.failed_cycles.append(cycle)

        # 构建 pending 三元组 (pivot, cycle)
        remaining = self.sorted_cycles[pre_limit:]
        pending_cycles = []
        for cycle in remaining:
            if cycle[0]:   # 有 eids
                pivot = max(cycle[0])
                pending_cycles.append((pivot, cycle))

        self.state = self.State(pending_cycles, self.total_candidate_count)
        for basis_cycle, basis_edges in zip(temp_state.valid_basis, temp_state.valid_basis_edges):
            self.state.add_basis(basis_cycle, basis_edges)
        self.state.failed_cycles = temp_state.failed_cycles

    # ---------- 委托方法 ----------
    def switch_mode(self, new_mode) -> 'CSRBlackholeDevourer.Mode':
        return self.state.switch_mode(new_mode)

    def update_pending(self, new_pending) -> int:
        return self.state.update_pending(new_pending)

    def _render_progress(self):
        if not self.enable_progress_bar:
            return
        now = time.time()
        if now - self.state.last_render_time < 3.0 and self.state.pending_cycles:
            return
        self.state.last_render_time = now
        processed = self.state.total_cycles - len(self.state.pending_cycles)
        total = self.state.total_cycles
        mode_name = self.state.current_mode.value
        bh_icon = "⚫" if self.state.is_blackhole_active else "○"
        msg = f"{self.engine_name} {mode_name} | 基底: {len(self.state.valid_basis)} {bh_icon}"
        Debug.progress(msg, processed, total)
    # ---------- 前置路由（统一接口） ----------
    def _handle_probe(self):
        state = self.state
        if state is None:
            return
        if not state.pending_cycles:
            self.switch_mode(self.Mode.COMPLETED)
            return

        # 最终冲刺
        if len(state.pending_cycles) <= self.global_target_rank:
            Debug.info(f"  🏁 剩余环数({len(state.pending_cycles)})≤目标秩，进入最终冲刺")
            cycle_to_item = {item[1]: item for item in state.pending_cycles}
            for pivot, cycle in state.pending_cycles:
                if len(state.valid_basis) >= self.global_target_rank:
                    break
                added = self.reducer.add_candidate(cycle)
                if added is not None:
                    edges = added[1]
                    if edges:
                        state.add_basis(added, edges)
                    else:
                        state.failed_cycles.append(cycle)
                else:
                    state.failed_cycles.append(cycle)
            self.update_pending([])
            state._reserved_cycles = []
            self.switch_mode(self.Mode.COMPLETED)
            if len(state.valid_basis) >= self.global_target_rank:
                Debug.done("🎯 最终冲刺达成目标秩！")
            else:
                Debug.warn(f"⚠️ 候选环耗尽，基底数 {len(state.valid_basis)}，未达目标秩 {self.global_target_rank}")
            self._render_progress()
            return

        # 切片
        state.pending_cycles = sorted(state.pending_cycles, key=lambda x: len(x[1]))
        divisor = max(3, min(10, len(state.pending_cycles) // max(self.global_target_rank, 1)))
        batch_size = min(max(self.global_target_rank // divisor, 1), len(state.pending_cycles))
        batch = state.pending_cycles[:batch_size]
        remaining = state.pending_cycles[batch_size:]

        # 计算 basis_edges 并排序分层
        basis_edges = set().union(*state.valid_basis_edges) if state.valid_basis_edges else set()
        batch.sort(key=lambda item: len(item[1][1] - basis_edges))   # cycle[1] 是 edges

        batch_cycle_to_item = {item[1]: item for item in batch}
        inner, mid, outer = [], [], []
        for pivot, cycle in batch:
            edges = cycle[1]
            missing = len(edges - basis_edges)
            if missing == 0:
                inner.append(cycle)
            elif missing == 1:
                mid.append(cycle)
            else:
                outer.append(cycle)

        # 消元细节（改用 elimination 类别）
        Debug.elimination(f"  📊 批次 {len(batch)} 环 | 内: {len(inner)} | 中: {len(mid)} | 外: {len(outer)} | 暂存: {len(remaining)}")

        # 调用标准探测逻辑
        self._standard_probe_logic(inner, mid, outer, batch_cycle_to_item, remaining)

        # ---------- 标准探测逻辑 ----------
    def _standard_probe_logic(self,
                            inner_cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
                            mid_cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
                            outer_cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
                            cycle_to_item: Dict[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]], Tuple[int, Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]],
                            remaining: List[Tuple[int, Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]]):
        state = self.state
        if state is None:
            return

        # 转换为 (pivot, cycle) 列表
        mid_items = [cycle_to_item[c] for c in mid_cycles]
        outer_items = [cycle_to_item[c] for c in outer_cycles]

        # ---------- 1. 处理中环（mid），分批处理直到耗尽或达标 ----------
        mid_remaining = list(mid_items)
        while mid_remaining:
            if len(state.valid_basis) >= self.global_target_rank:
                self.update_pending(mid_remaining + outer_items + remaining)
                state._reserved_cycles = []
                self.switch_mode(self.Mode.COMPLETED)
                return
            batch_size = min(max(self.global_target_rank // 10, 1), len(mid_remaining))
            batch = mid_remaining[:batch_size]
            mid_remaining = mid_remaining[batch_size:]
            Debug.elimination(f"  🔎 常规探测 → 中层预消元 {len(batch)} 环（剩余 {len(mid_remaining)}）")
            for idx, (pivot, cycle) in enumerate(batch):
                if len(state.valid_basis) >= self.global_target_rank:
                    leftover_batch = batch[idx:]
                    self.update_pending(leftover_batch + mid_remaining + outer_items + remaining)
                    state._reserved_cycles = []
                    self.switch_mode(self.Mode.COMPLETED)
                    return
                added = self.reducer.add_candidate(cycle)
                if added is not None:
                    edges = added[1]
                    if edges:
                        state.add_basis(added, edges)
                    else:
                        state.failed_cycles.append(cycle)
                else:
                    state.failed_cycles.append(cycle)
            # 批次结束后检查黑洞闭合
            if self._evolve_blackhole():
                Debug.info("  ⚫ 中层批次处理完毕，黑洞闭合，触发交替湮灭")
                self.update_pending(mid_remaining + outer_items + remaining)
                state._reserved_cycles = []
                state.clear_failed()
                self.switch_mode(self.Mode.ALTERNATING_ANNIHILATION)
                return

        # ---------- 2. 处理外环（outer），分批处理直到耗尽或达标 ----------
        outer_remaining = list(outer_items)
        while outer_remaining:
            if len(state.valid_basis) >= self.global_target_rank:
                self.update_pending(outer_remaining + remaining)
                state._reserved_cycles = []
                self.switch_mode(self.Mode.COMPLETED)
                return
            batch_size = min(max(self.global_target_rank // 10, 1), len(outer_remaining))
            batch = outer_remaining[:batch_size]
            outer_remaining = outer_remaining[batch_size:]
            Debug.elimination(f"  🔍 常规探测 → 外层预消元 {len(batch)} 环（剩余 {len(outer_remaining)}）")
            for idx, (pivot, cycle) in enumerate(batch):
                if len(state.valid_basis) >= self.global_target_rank:
                    leftover_batch = batch[idx:]
                    self.update_pending(leftover_batch + outer_remaining + remaining)
                    state._reserved_cycles = []
                    self.switch_mode(self.Mode.COMPLETED)
                    return
                added = self.reducer.add_candidate(cycle)
                if added is not None:
                    edges = added[1]
                    if edges:
                        state.add_basis(added, edges)
                    else:
                        state.failed_cycles.append(cycle)
                else:
                    state.failed_cycles.append(cycle)
            # 批次结束后检查黑洞闭合
            if self._evolve_blackhole():
                Debug.info("  ⚫ 外层批次处理完毕，黑洞闭合，触发交替湮灭")
                self.update_pending(outer_remaining + remaining)
                state._reserved_cycles = []
                state.clear_failed()
                self.switch_mode(self.Mode.ALTERNATING_ANNIHILATION)
                return

        # ---------- 3. 中环和外环已全部处理完，剩余仅有批次外 remaining ----------
        current_pending = list(remaining)

        # ---------- 4. 黑洞闭合检测 ----------
        if self._evolve_blackhole():
            Debug.info("  ⚫ 预消元后黑洞闭合，立即触发交替湮灭")
            all_left = current_pending + state._reserved_cycles
            self.update_pending(all_left)
            state._reserved_cycles = []
            state.clear_failed()
            self.switch_mode(self.Mode.ALTERNATING_ANNIHILATION)
            return

        # ---------- 5. 处理内环 ----------
        if inner_cycles:
            inner_items = [cycle_to_item[c] for c in inner_cycles]
            state._reserved_cycles = current_pending + state._reserved_cycles
            self.update_pending(inner_items)
            self.switch_mode(self.Mode.SAFE_ELIMINATION)
            Debug.elimination(f"  🔍 常规探测 → 发送 {len(inner_items)} 内环到安全消元")
            return

        # ---------- 6. 无内环，返回常规探测 ----------
        self.update_pending(current_pending + state._reserved_cycles)
        state._reserved_cycles = []
        self.switch_mode(self.Mode.STANDARD_PROBE)
        Debug.elimination("  🔍 预消元结束 → 返回常规探测重新分层")

    # ---------- 安全消元 ----------
    def _safe_elimination(self):
        state = self.state
        if state is None:
            return

        if not state.pending_cycles:
            if state._reserved_cycles:
                self.update_pending(state._reserved_cycles)
                state._reserved_cycles = []
            else:
                self.switch_mode(self.Mode.STANDARD_PROBE)
            return

        batch = list(state.pending_cycles)
        added_count = 0
        check_interval = max(1, self.global_target_rank // 50)

        for idx, (pivot, cycle) in enumerate(batch):
            if len(state.valid_basis) >= self.global_target_rank:
                self.update_pending(batch[idx:] + state._reserved_cycles)
                state._reserved_cycles = []
                self.switch_mode(self.Mode.COMPLETED)
                return
            state._processed_count += 1
            added = self.reducer.add_candidate(cycle)
            if added is not None:
                edges = added[1]
                if edges:
                    state.add_basis(added, edges)
                    added_count += 1
                    if added_count % check_interval == 0 and self._evolve_blackhole():
                        Debug.elimination(f"  ⚫ 安全消元中途（已吞{added_count}环）黑洞闭合，立即触发交替湮灭")
                        self.update_pending(batch[idx+1:] + state._reserved_cycles)
                        state._reserved_cycles = []
                        state.clear_failed()
                        self.switch_mode(self.Mode.ALTERNATING_ANNIHILATION)
                        return
                else:
                    state.failed_cycles.append(cycle)
            else:
                state.failed_cycles.append(cycle)

        self.update_pending([])
        if self._evolve_blackhole():
            Debug.elimination("  ⚫ 安全消元批次完成，黑洞闭合")
            self.update_pending(state._reserved_cycles)
            state._reserved_cycles = []
            state.clear_failed()
            self.switch_mode(self.Mode.ALTERNATING_ANNIHILATION)
        else:
            if state._reserved_cycles:
                self.update_pending(state._reserved_cycles)
                state._reserved_cycles = []
            self.switch_mode(self.Mode.STANDARD_PROBE)
            now = time.time()
            if now - state.last_switch_log_time >= 1.0:
                Debug.elimination(f"  🔓 安全消元结束，返回常规探测，基底: {len(state.valid_basis)}")
                state.last_switch_log_time = now

        state.safe_elimination_count += 1
        self._render_progress()

    # ---------- 黑洞演化 ----------
    def _evolve_blackhole(self) -> bool:
        state = self.state
        if not state.valid_basis or len(state.valid_basis) < 20:
            if state:
                state.is_blackhole_active = False
            return False
        t0 = time.time()
        basis_edges = set()
        nodes = set()
        for edges in state.valid_basis_edges:
            if not edges:
                continue
            basis_edges.update(edges)
            for u, v in edges:
                nodes.update({u, v})
        if not basis_edges:
            return False
        E = len(basis_edges)
        V = len(nodes)
        parent = {n: n for n in nodes}
        def find(i):
            if parent[i] != i:
                parent[i] = find(parent[i])
            return parent[i]
        components = V
        for u, v in basis_edges:
            ru, rv = find(u), find(v)
            if ru != rv:
                parent[ru] = rv
                components -= 1
        theoretical_rank = E - V + components
        state._bh_call_count += 1
        state._bh_total_time += (time.time() - t0)
        if len(state.valid_basis) == theoretical_rank:
            state.blackhole_edges = basis_edges
            if not state.is_blackhole_active:
                state.is_blackhole_active = True
                now = time.time()
                if now - state.last_bh_log_time >= 3.0:
                    Debug.fuse(f"  🌌 黑洞视界闭合！基底: {len(state.valid_basis)}/{theoretical_rank}")
                    state.last_bh_log_time = now
            return True
        state.is_blackhole_active = False
        state.blackhole_edges.clear()
        return False

    # ---------- 交替湮灭 ----------
    def _alternating_annihilation(self):
        state = self.state
        if state is None:
            return

        all_cycles = state.pending_cycles + state._reserved_cycles
        if not all_cycles:
            self.switch_mode(self.Mode.STANDARD_PROBE)
            return

        old_total = len(all_cycles)
        surviving = [item for item in all_cycles
                     if item[1][1] and not item[1][1].issubset(state.blackhole_edges)]

        state.clear_failed()
        state.is_blackhole_active = False
        state.blackhole_edges.clear()

        self.update_pending(surviving)
        state._reserved_cycles = []

        discarded = old_total - len(state.pending_cycles)
        state.annihilation_count += 1
        Debug.elimination(f"  ⚫ 交替湮灭 #{state.annihilation_count} 完成，"
                   f"丢弃 {discarded} 个冗余环，保留 {len(state.pending_cycles)} 个环，"
                   f"进入常规探测")
        self.switch_mode(self.Mode.STANDARD_PROBE)
        self._render_progress()

    def _execute(self) -> Tuple[List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]], bool]:
        while self.state.pending_cycles or self.state._reserved_cycles:
            if len(self.state.valid_basis) >= self.global_target_rank:
                if self.enable_progress_bar:
                    Debug.newline()
                Debug.done("🎯 目标秩达成！")
                return self.state.valid_basis, True

            mode = self.state.current_mode
            if mode == self.Mode.SAFE_ELIMINATION:
                self._safe_elimination()
            elif mode == self.Mode.STANDARD_PROBE:
                self._handle_probe()
            elif mode == self.Mode.ALTERNATING_ANNIHILATION:
                self._alternating_annihilation()
            elif mode == self.Mode.COMPLETED:
                break

        if len(self.state.valid_basis) >= self.global_target_rank:
            if self.enable_progress_bar:
                Debug.newline()
            Debug.done("🎯 目标秩达成！")
            return self.state.valid_basis, True

        if self.enable_progress_bar:
            Debug.newline()
        self._render_progress()
        return self.state.valid_basis, False
    
    @staticmethod
    def _final_incremental_reduction(global_edges, candidates, global_target_rank):
        start_time = time.time()
        Debug.info(f"🚀 CSRBlackholeDevourer 启动，候选环数: {len(candidates)}，目标秩: {global_target_rank}")
        
        devourer = CSRBlackholeDevourer(
            global_edges,
            candidates,
            global_target_rank,
            enable_progress_bar=False,
        )
        result = devourer._execute()
        
        elapsed = time.time() - start_time
        Debug.timing(f"CSRBlackholeDevourer 完成，耗时 {elapsed:.3f}s", elapsed)
        return result




# ==========================================
# 无弦环和无弦路径挖掘器 (CyclesAndPathsFinder)
# ==========================================
class CyclesAndPathsFinder:
    """图环与路径查找器 - 自包含版（所有辅助函数已内联）"""

    # =========================================================
    # 辅助函数（原样保留，仅作类内静态方法）
    # =========================================================

    @staticmethod
    def extract_chord_set(global_edges: Set[Tuple[int, int]]):
        """
        确定性地提取弦边集和树边集。

        ✅ 低度优先策略: 邻接点按度从小到大排序，度低的点优先遍历、优先进树
        """
        normalized_global = set()
        full_adj: DefaultDict[int, List[int]] = defaultdict(list)

        nodes_set = set()
        for u, v in global_edges:
            u, v = (u, v) if u < v else (v, u)
            normalized_global.add((u, v))
            full_adj[u].append(v)
            full_adj[v].append(u)
            nodes_set.add(u)
            nodes_set.add(v)

        node_degree = {node: len(neighbors) for node, neighbors in full_adj.items()}

        for node in full_adj:
            full_adj[node].sort(key=lambda neighbor: (node_degree[neighbor], neighbor))

        visited = set()
        tree_edges = set()
        tree_adj: DefaultDict[int, List[int]] = defaultdict(list)

        all_nodes = sorted(nodes_set, key=lambda node: (node_degree[node], node))

        for start_node in all_nodes:
            if start_node not in visited:
                queue = deque([(start_node, -1)])
                visited.add(start_node)

                while queue:
                    curr, parent = queue.popleft()

                    for neighbor in full_adj[curr]:
                        if neighbor == parent:
                            continue

                        if neighbor not in visited:
                            visited.add(neighbor)
                            edge = (min(curr, neighbor), max(curr, neighbor))
                            tree_edges.add(edge)

                            tree_adj[curr].append(neighbor)
                            tree_adj[neighbor].append(curr)

                            queue.append((neighbor, curr))

        chord_edges = normalized_global - tree_edges

        return chord_edges, tree_edges, tree_adj

    @staticmethod
    def verify_chordless_path(path: List[int], adj: Dict[int, Set[int]]) -> bool:
        """验证给定路径是否为无弦路径"""
        path_set = set(path)
        if len(path_set) < 3:
            return False

        # 连通性检查（内联 BFS）
        start = next(iter(path_set))
        visited = {start}
        queue = deque([start])
        while queue:
            node = queue.popleft()
            for neighbor in adj[node]:
                if neighbor in path_set and neighbor not in visited:
                    visited.add(neighbor)
                    queue.append(neighbor)
        if len(visited) != len(path_set):
            return False

        midpoints = []
        endpoints = []
        for node in path_set:
            deg = len(adj[node] & path_set - {node})
            if deg > 2:
                return False
            elif deg == 2:
                midpoints.append(node)
            elif deg == 1:
                endpoints.append(node)

        if len(endpoints) != 2:
            return False
        if len(midpoints) != len(path_set) - len(endpoints):
            return False
        return True

    @staticmethod
    def verify_chordless_cycle(path: List[int], adj: Dict[int, Set[int]]) -> bool:
        """验证给定路径是否为无弦环"""
        path_set = set(path)
        if len(path_set) < 3:
            return False

        # 连通性检查（内联 BFS）
        start = next(iter(path_set))
        visited = {start}
        queue = deque([start])
        while queue:
            node = queue.popleft()
            for neighbor in adj[node]:
                if neighbor in path_set and neighbor not in visited:
                    visited.add(neighbor)
                    queue.append(neighbor)
        if len(visited) != len(path_set):
            return False

        midpoints = []
        endpoints = []
        for node in path_set:
            deg = len(adj[node] & path_set - {node})
            if deg > 2:
                return False
            elif deg == 2:
                midpoints.append(node)
            elif deg == 1:
                endpoints.append(node)

        if len(endpoints) != 0:
            return False
        if len(midpoints) != len(path_set):
            return False
        return True

    @staticmethod
    def generate_chordless_mapping(path: List[int], adj: Dict[int, Set[int]]) -> Tuple[List[int], List[int]]:
        """生成给定路径的无弦路径映射"""
        path_set = set(path)
        if len(path_set) < 3:
            return [], []

        # 连通性检查（内联 BFS）
        start = next(iter(path_set))
        visited = {start}
        queue = deque([start])
        while queue:
            node = queue.popleft()
            for neighbor in adj[node]:
                if neighbor in path_set and neighbor not in visited:
                    visited.add(neighbor)
                    queue.append(neighbor)
        if len(visited) != len(path_set):
            return [], []

        midpoints = []
        endpoints = []
        for node in path_set:
            deg = len(adj[node] & path_set - {node})
            if deg > 2:
                return [], []
            elif deg == 2:
                midpoints.append(node)
            elif deg == 1:
                endpoints.append(node)

        if len(endpoints) != 2:
            return [], []
        if len(midpoints) != len(path_set) - len(endpoints):
            return [], []
        return endpoints, midpoints

    @staticmethod
    def _make_triplet_inline(
        nodes: List[int],
        adj: Dict[int, Set[int]],
        edge_to_eid: Dict[Tuple[int, int], int]
    ) -> Optional[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
        """内联版三元组构造器（严格校验模式）"""
        node_set = frozenset(nodes)
        if len(node_set) < 2:
            return (frozenset(), frozenset(), frozenset())

        edges_set = frozenset(
            (u, v) for u in node_set
            for v in adj[u] if v in node_set and u < v
        )

        eids_list = []
        missing_edges = []
        for e in edges_set:
            eid = edge_to_eid.get(e)
            if eid is None:
                missing_edges.append(e)
            else:
                eids_list.append(eid)

        if missing_edges:
            Debug.warn(
                f"⚠️ 三元组构造失败 | 节点集大小={len(node_set)} | "
                f"诱导边数={len(edges_set)} | 缺失边数={len(missing_edges)} | "
                f"缺失边样本={missing_edges[:5]}"
            )
            return None

        return (frozenset(eids_list), edges_set, node_set)


    # =========================================================
    # 生成器：3-环 / 3-路径
    # =========================================================

    @staticmethod
    def find_three_cycles_and_paths(
        global_edges: Set[Tuple[int, int]],
        chord_edges: Optional[Set[Tuple[int, int]]] = None,
        choice: Optional[str] = None,
        adj: Optional[Dict[int, Set[int]]] = None,
        edge_to_eid: Optional[Dict[Tuple[int, int], int]] = None,
        global_target_rank: Optional[int] = None,
    ) -> Generator[Tuple[bool, List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]], None, None]:
        """生成所有长度为3的无弦环（True）或无弦路径（False）"""
        start_time = time.time()
        normalized = {(min(u, v), max(u, v)) for u, v in global_edges if u != v}
        chords = chord_edges if chord_edges is not None else normalized

        Debug.info(f"🚀 find_three_cycles_and_paths 启动 | 边数: {len(normalized)}, 弦边数: {len(chords)}, 选择: {choice}")
        count = 0
        loop_count = 0
        target_len = 10
        cycles_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        paths_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []

        if adj is None or edge_to_eid is None or global_target_rank is None:
            data_init = DataInitialization(global_edges)
            adj = adj or data_init.adj
            edge_to_eid = edge_to_eid or data_init.edge_to_eid
            global_target_rank = global_target_rank or data_init.target_rank

        if choice == "path":
            for u, v in chords:
                edge0 = (min(u, v), max(u, v))
                for w in adj[u] - adj[v]:
                    edge1 = (min(u, w), max(u, w))
                    triplet = (frozenset([edge_to_eid[edge0], edge_to_eid[edge1]]), frozenset([edge0, edge1]), frozenset([u, v, w]))
                    paths_basis.append(triplet)
                for w in adj[v] - adj[u]:
                    edge2 = (min(v, w), max(v, w))
                    triplet = (frozenset([edge_to_eid[edge0], edge_to_eid[edge2]]), frozenset([edge0, edge2]), frozenset([u, v, w]))
                    paths_basis.append(triplet)
                    count += 1
                    if count >= global_target_rank * target_len:   # 只保留分批阈值
                        paths_basis, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                            global_edges=global_edges,
                            candidates=list(set(paths_basis)),
                            global_target_rank=global_target_rank,
                        )
                        if is_full:
                            yield False, list(paths_basis)
                            return
                        yield False, list(paths_basis)
                        count = 0

            if paths_basis:
                yield False, list(paths_basis)

        else:
            for u, v in chords:
                edge0 = (min(u, v), max(u, v))
                for w in adj[u] & adj[v]:
                    edge1 = (min(u, w), max(u, w))
                    edge2 = (min(v, w), max(v, w))
                    triplet = (frozenset([edge_to_eid[edge0], edge_to_eid[edge1], edge_to_eid[edge2]]), frozenset([edge0, edge1, edge2]), frozenset([u, v, w]))
                    cycles_basis.append(triplet)
                    count += 1
                    if count >= global_target_rank * target_len:
                        cycles_basis, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                            global_edges=global_edges,
                            candidates=list(set(cycles_basis)),
                            global_target_rank=global_target_rank,
                        )
                        if is_full:
                            yield True, list(cycles_basis)
                            return
                        yield True, list(cycles_basis)
                        count = 0
                            
            if cycles_basis:
                yield True, list(cycles_basis)

    # =========================================================
    # 生成器：4-环 / 4-路径
    # =========================================================

    @staticmethod
    def find_four_cycles_and_paths(
        global_edges: Set[Tuple[int, int]],
        chord_edges: Optional[Set[Tuple[int, int]]] = None,
        choice: Optional[str] = None,
        adj: Optional[Dict[int, Set[int]]] = None,
        edge_to_eid: Optional[Dict[Tuple[int, int], int]] = None,
        global_target_rank: Optional[int] = None,
    ) -> Generator[Tuple[bool, List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]], None, None]:
        """生成所有长度为3的无弦环（True）或无弦路径（False）"""
        start_time = time.time()
        normalized = {(min(u, v), max(u, v)) for u, v in global_edges if u != v}
        chords = chord_edges if chord_edges is not None else normalized
        if adj is None or edge_to_eid is None or global_target_rank is None:
            data_init = DataInitialization(global_edges)
            adj = adj or data_init.adj
            edge_to_eid = edge_to_eid or data_init.edge_to_eid
            global_target_rank = global_target_rank or data_init.target_rank

        Debug.info(f"🚀 find_four_cycles_and_paths 启动 | 边数: {len(normalized)}, 弦边数: {len(chords)}, 选择: {choice}")
        count = 0

        target_len = 10
        cycles_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        paths_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []


        if choice == "path":
            for u, v in chords:
                unique_neighbors_u = adj[u] - (adj[u] & adj[v])
                unique_neighbors_v = adj[v] - (adj[u] & adj[v])
                for u_mid, v_mid in itertools.product(unique_neighbors_u, unique_neighbors_v):
                    if (min(u_mid, v_mid), max(u_mid, v_mid)) in normalized:
                        continue
                    nodes = [u, u_mid, v_mid, v]
                    if len(set(nodes)) == 4:
                        edge1 = (min(u, v), max(u, v))
                        edge2 = (min(u, u_mid), max(u, u_mid))
                        edge3 = (min(v, v_mid), max(v, v_mid))
                        triplet = (frozenset([edge_to_eid[edge1], edge_to_eid[edge2], edge_to_eid[edge3]]), frozenset([edge1, edge2, edge3]), frozenset([u, u_mid, v_mid, v]))
                        paths_basis.append(triplet)
                        count += 1
                        if count >= global_target_rank * target_len:   # 只保留分批阈值
                            paths_basis, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                                global_edges=global_edges,
                                candidates=list(set(paths_basis)),
                                global_target_rank=global_target_rank,
                            )
                            if is_full:
                                yield False, list(paths_basis)
                                return
                            yield False, list(paths_basis)
                            count = 0

            if paths_basis:                                              # 末尾无条件 flush
                yield False, list(paths_basis)
        else:
            for u, v in chords:
                unique_neighbors_u = adj[u] - (adj[u] & adj[v])
                unique_neighbors_v = adj[v] - (adj[u] & adj[v])
                for u_mid, v_mid in itertools.product(unique_neighbors_u, unique_neighbors_v):
                    if (min(u_mid, v_mid), max(u_mid, v_mid)) not in normalized:
                        continue
                    nodes = [u, u_mid, v_mid, v]
                    if len(set(nodes)) == 4:
                        edge1 = (min(u, v), max(u, v))
                        edge2 = (min(u, u_mid), max(u, u_mid))
                        edge3 = (min(v, v_mid), max(v, v_mid))
                        edge4 = (min(u_mid, v_mid), max(u_mid, v_mid))

                        triplet = (frozenset([edge_to_eid[edge1], edge_to_eid[edge2], edge_to_eid[edge3], edge_to_eid[edge4]]), frozenset([edge1, edge2, edge3, edge4]), frozenset([u, u_mid, v_mid, v]))
                        cycles_basis.append(triplet)
                        count += 1
                        if count >= global_target_rank * target_len:   # 只保留分批阈值
                            cycles_basis, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                                global_edges=global_edges,
                                candidates=list(set(cycles_basis)),
                                global_target_rank=global_target_rank,
                            )
                            if is_full:
                                yield True, list(cycles_basis)
                                return
                            yield True, list(cycles_basis)
                            count = 0
                                    
            if cycles_basis:
                yield True, list(cycles_basis)

    # =========================================================
    # 生成器：5-环 / 5-路径
    # =========================================================


    @staticmethod
    def find_five_cycles_and_paths(
        global_edges: Set[Tuple[int, int]],
        chord_edges: Optional[Set[Tuple[int, int]]] = None,
        choice: Optional[str] = None,
        adj: Optional[Dict[int, Set[int]]] = None,
        edge_to_eid: Optional[Dict[Tuple[int, int], int]] = None,
        global_target_rank: Optional[int] = None,
    ) -> Generator[Tuple[bool, List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]], None, None]:
        """生成所有长度为5的无弦环（True）或无弦路径（False）"""
        start_time = time.time()
        normalized = {(min(u, v), max(u, v)) for u, v in global_edges}
        chords = chord_edges if chord_edges is not None else normalized
        if adj is None or edge_to_eid is None or global_target_rank is None:
            normalized = {(min(u, v), max(u, v)) for u, v in global_edges}
            data_init = DataInitialization(normalized)
            adj, edge_to_eid, global_target_rank = data_init.adj, data_init.edge_to_eid, data_init.target_rank

        Debug.info(f"🚀 find_five_cycles_and_paths 启动 | 边数: {len(normalized)}, 弦边数: {len(chords)}, 选择: {choice}")
        count = 0


        cycles_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        paths_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        mid_paths_set: Set[Tuple[Tuple[int, int], Tuple[int, ...]]] = set()
        target_len = 15
        node_to_paths_frozenset_mapping: Dict[int, Set[FrozenSet[int]]] = defaultdict(set)
        endpoints_set: Set[Tuple[int, int]] = set()
        chords_nodes: Set[int] = set(node for u, v in chords for node in (u, v))

        # 1. 构建全量无弦 5 节点路径 mid_paths_set
        for u, v in normalized:
            unique_neighbors_u = adj[u] - (adj[u] & adj[v])
            unique_neighbors_v = adj[v] - (adj[u] & adj[v])
            for node in unique_neighbors_u:
                endpoints_set.add((min(v, node), max(v, node)))
                mid_paths_set.add(((min(v, node), max(v, node)), (u,)))
                node_to_paths_frozenset_mapping[node].add(frozenset([u, v]))
            for node in unique_neighbors_v:
                endpoints_set.add((min(u, node), max(u, node)))
                mid_paths_set.add(((min(u, node), max(u, node)), (v,)))
                node_to_paths_frozenset_mapping[node].add(frozenset([u, v]))

        if choice == "path":
            for endpoints, midpoints in mid_paths_set:
                paths_u = node_to_paths_frozenset_mapping[min(endpoints)]
                paths_v = node_to_paths_frozenset_mapping[max(endpoints)]
                for path in (paths_u | paths_v) - (paths_u & paths_v):
                    if (min(path), max(path)) in chords:
                        nodes = list(set(list(path) + list(midpoints) + list(endpoints)))
                        if len(nodes) == 5:
                            if CyclesAndPathsFinder.verify_chordless_path(nodes, adj):
                                triplet = CyclesAndPathsFinder._make_triplet_inline(nodes, adj, edge_to_eid)
                                if triplet is not None:
                                    paths_basis.append(triplet)
                                    count += 1
                                    if count >= global_target_rank * target_len:   # 只保留分批阈值
                                        paths_basis, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                                            global_edges=global_edges,
                                            candidates=list(set(paths_basis)),
                                            global_target_rank=global_target_rank,
                                        )
                                        if is_full:
                                            yield False, list(paths_basis)
                                            return
                                        yield False, list(paths_basis)
                                        count = 0

            if paths_basis:
                yield False, list(paths_basis)

        else:
            for endpoints, midpoints in mid_paths_set:
                paths_u = node_to_paths_frozenset_mapping[min(endpoints)]
                paths_v = node_to_paths_frozenset_mapping[max(endpoints)]
                for path in paths_u & paths_v:
                    if (min(path), max(path)) in chords:
                        nodes = list(set(list(path) + list(midpoints) + list(endpoints)))
                        if len(nodes) == 5:
                            if CyclesAndPathsFinder.verify_chordless_cycle(nodes, adj):
                                triplet = CyclesAndPathsFinder._make_triplet_inline(nodes, adj, edge_to_eid)
                                if triplet is not None:
                                    cycles_basis.append(triplet)
                                    count += 1
                                    if count >= global_target_rank * target_len:
                                        cycles_basis, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                                            global_edges=global_edges,
                                            candidates=list(set(cycles_basis)),
                                            global_target_rank=global_target_rank,
                                        )
                                        if is_full:
                                            yield True, list(cycles_basis)
                                            return
                                        yield True, list(cycles_basis)
                                        count = 0
                                    
            if cycles_basis:
                yield True, list(cycles_basis)



# ==========================================
# 单维度环提取器 (DimensionCycleExtractor)
# ==========================================
class DimensionCycleExtractor:
    """
    核心功能：
    1. 仅接收全图边和指定维度。
    2. 3 <= 维度 <= 9 时，调用内置静态函数挖出该维度原始环并进行无弦验证与消元。
    """
    def __init__(self, global_edges: Set[Tuple[int, int]], target_dim: int, history_cycles: Optional[List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]] = None):
        self.global_edges = set((min(u, v), max(u, v)) for u, v in global_edges)
        self.target_dim = target_dim
        self.current_tree_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        self.chord_edges: Set[Tuple[int, int]] = set()
        self.tree_edges: Set[Tuple[int, int]] = set()
        self.anchor_edges: Set[Tuple[int, int]] = set()
        # 外部传入的历史环基底，作为只读参考，避免直接对其重新赋值导致引用断裂
        self.history_cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = history_cycles if history_cycles is not None else []
        self.history_cycles_set: Set[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = set(self.history_cycles)
        self.global_adj = defaultdict(set)
        for u, v in self.global_edges:
            self.global_adj[u].add(v)
            self.global_adj[v].add(u)
            
        self.global_data_init = DataInitialization(self.global_edges)
        self.global_edge_to_eid = self.global_data_init.edge_to_eid
        self.global_target_rank = self.global_data_init.target_rank
        self.chord_edges, self.tree_edges, self.tree_adj = StaticMethod.extract_chord_set(self.global_edges)
        self.tree_basis = self.global_data_init.basis
        self.tree_basis_chordless = [cyc for cyc in self.tree_basis if StaticMethod.verify_chordless_cycle(cyc, self.global_adj)]
        self.tree_basis_chorded = [cyc for cyc in self.tree_basis if not StaticMethod.verify_chordless_cycle(cyc, self.global_adj)]
        core_cycle_reducer = BlockwiseCycleReducer(global_edges, self.history_cycles)
        for cycle in self.tree_basis:
            if core_cycle_reducer.check_independent(cycle):
                self.chord_edges.update(cycle[1])
                self.current_tree_basis.append(cycle)
            else:
                self.tree_edges.update(cycle[1])
        self.anchor_edges.update(self.chord_edges - self.tree_edges)

    def generate_target_cycles(self):
        if self.target_dim == 3:
            if not len(self.history_cycles) == 0:
                self.chord_edges = self.anchor_edges
            for is_cycle, target_cycles in CyclesAndPathsFinder.find_three_cycles_and_paths(self.global_edges, self.chord_edges, "cycle"):
                self.history_cycles.extend(target_cycles)
                self.history_cycles = list(set(self.history_cycles))
                self.history_cycles, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                    self.global_edges, self.history_cycles, self.global_target_rank
                )
                if is_full or (self.global_target_rank - len(self.history_cycles)) < self.target_dim:
                    yield target_cycles
                    return
                yield target_cycles
        elif self.target_dim == 4:
            if not len(self.history_cycles) == 0:
                self.chord_edges = self.anchor_edges
            for is_cycle, target_cycles in CyclesAndPathsFinder.find_four_cycles_and_paths(self.global_edges, self.chord_edges, "cycle"):
                self.history_cycles.extend(target_cycles)
                self.history_cycles = list(set(self.history_cycles))
                self.history_cycles, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                    self.global_edges, self.history_cycles, self.global_target_rank
                )
                if is_full or (self.global_target_rank - len(self.history_cycles)) < self.target_dim:
                    yield target_cycles
                    return
                yield target_cycles
        elif self.target_dim == 5:
            if not len(self.history_cycles) == 0:
                self.chord_edges = self.anchor_edges
            for is_cycle, target_cycles in CyclesAndPathsFinder.find_five_cycles_and_paths(self.global_edges, self.chord_edges, "cycle"):
                self.history_cycles.extend(target_cycles)
                self.history_cycles = list(set(self.history_cycles))
                self.history_cycles, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                    self.global_edges, self.history_cycles, self.global_target_rank
                )
                if is_full or (self.global_target_rank - len(self.history_cycles)) < self.target_dim:
                    yield target_cycles
                    return
                yield target_cycles
        elif self.target_dim == 6:
            if not len(self.history_cycles) == 0:
                self.chord_edges = self.anchor_edges
            for is_cycle, target_cycles in CyclesAndPathsFinder.find_five_cycles_and_paths(self.global_edges, self.chord_edges, "cycle"):
                self.history_cycles.extend(target_cycles)
                self.history_cycles = list(set(self.history_cycles))
                self.history_cycles, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                    self.global_edges, self.history_cycles, self.global_target_rank
                )
                if is_full or (self.global_target_rank - len(self.history_cycles)) < self.target_dim:
                    yield target_cycles
                    return
                yield target_cycles
        else:
            yield self.history_cycles

    # ================================================================
    # 5. 生成目标弦边集合（剔除冗余边后）
    # ================================================================

    @staticmethod
    def generate_target_chord_edges(
        global_edges: Set[Tuple[int, int]],
        current_tree_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
        history_cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
        global_target_rank: int,
    ) -> Tuple[Set[Tuple[int, int]], Set[Tuple[int, int]], List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]]:
        edge_to_tree_cycles_mapping: Dict[Tuple[int, int], Set[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]] = defaultdict(set)
        for cycle in current_tree_basis:
            for edge in cycle[1]:
                edge_to_tree_cycles_mapping[edge].add(cycle)

        chord_to_tree_cycle_mapping: Dict[Tuple[int, int], Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = defaultdict(lambda: (frozenset(), frozenset(), frozenset()))
        chord_edges: Set[Tuple[int, int]] = set()
        for edge, cycles in edge_to_tree_cycles_mapping.items():
            if len(cycles) == 1:
                chord_edges.add(edge)
                chord_to_tree_cycle_mapping[edge] = cycles.pop()
        tree_edges = global_edges - chord_edges

        final_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        redundant_edges: Set[Tuple[int, int]] = set()
        remind_edges: Set[Tuple[int, int]] = set()
        history_cycles, is_full = CSRBlackholeDevourer._final_incremental_reduction(global_edges, history_cycles, global_target_rank)
        core_reducer = BlockwiseCycleReducer(global_edges, history_cycles)

        current_tree_basis_set = set(current_tree_basis)
        for edge, cycle in chord_to_tree_cycle_mapping.items():
            if cycle not in current_tree_basis_set:
                continue
            if core_reducer.check_independent(cycle):
                final_basis.append(cycle)
                remind_edges.add(edge)
            else:
                redundant_edges.update(cycle[1])

        final_chord_edges = remind_edges
        final_tree_edges = redundant_edges

        Debug.info(
            f"🚀 generate_target_chord_edges 完成 | "
            f"弦边有效边：{len(final_chord_edges)} | "
            f"树边有效边：{len(final_tree_edges)}"
        )

        return final_chord_edges, final_tree_edges, final_basis




# ==========================================
# 4. 高维图边启动加载器 (High-Dimensional Edge Bootstrapper)
# ==========================================
class HighDimEdgeCycleReducer:
    """
    高维图边启动加载器 (High-Dimensional Edge Bootstrapper)
    【三参数统一标准】：完全符合底层数据隔离与一次性全量初始化的原则，不保留中途状态。
    【融合升级】：内部集成了基于 Triad(三元组) 的高维线图拓扑生成，以及完美的“字符串定长切片”降维防溢出机制。
    """
    def __init__(self, global_edges: Set[Tuple[int, int]], candidate_cycles: List[FrozenSet[int]], global_target_rank: int):
        import time
        import itertools
        from collections import defaultdict
        
        # 1. 全局参数接收
        self.global_edges = set((min(u, v), max(u, v)) for u, v in global_edges)
        self.candidate_cycles = candidate_cycles
        self.global_target_rank = global_target_rank

        # 2. 用 4 环及以上的环（len >= 4）提取局部真实边集 (new_edges)
        global_adj: Dict[int, Set[int]] = defaultdict(set)
        for u, v in self.global_edges:
            global_adj[u].add(v)
            global_adj[v].add(u)

        self.long_candidate_cycles = [c for c in self.candidate_cycles if len(c) >= 4]
        self.new_edges = set()
        for cycle_nodes in self.long_candidate_cycles:
            for u in cycle_nodes:
                for v in global_adj[u]:
                    if v in cycle_nodes and u < v:
                        self.new_edges.add((u, v))

        # 3. 延迟计算局部 DataInitialization（仅 run_reduction 需要时再初始化）
        self.local_data_init = None
        self.local_target_rank = 0

        # 4. 构建局部邻接表
        self.adj: Dict[int, Set[int]] = defaultdict(set)
        for u, v in self.new_edges:
            self.adj[u].add(v)
            self.adj[v].add(u)

        # 5. 【高维防撞核心】：计算统一的节点补零长度 (pad_len)
        self.original_node_len = 0
        for cycle_nodes in self.candidate_cycles:
            for node in cycle_nodes:
                self.original_node_len = max(self.original_node_len, len(str(node)))
        # 如果图为空，给个默认值防止报错
        if self.original_node_len == 0:
            self.original_node_len = 1

        # 6. 执行高维转换 (生成 self.high_edges 和 self.high_cycles)
        self._generate_high_universe()
        self.high_tree_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        if self.high_edges and StaticMethod.compute_components_and_rank(self.high_edges)[1] > 0:
            raw_high_tb, _ = DataInitialization(self.high_edges, debug=False).build_global_spanning_tree_basis()
            high_adj: Dict[int, Set[int]] = defaultdict(set)
            for hu, hv in self.high_edges:
                high_adj[hu].add(hv)
                high_adj[hv].add(hu)
            self.high_tree_basis = [
                hc for hc in raw_high_tb if StaticMethod.verify_chordless_cycle(hc, high_adj)
            ]

    def _make_hd_node(self, u: int, v: int) -> int:
        """【完美字符串序列化】：将两个节点格式化为定长字符串并拼接为大整数"""
        u_str = f"{min(u, v):0{self.original_node_len}d}"
        v_str = f"{max(u, v):0{self.original_node_len}d}"
        return int(u_str + v_str)

    def _generate_high_universe(self):
        """先用无弦 3-路径生成全量高维边，再用 >=4 环内部边两两组合过滤"""
        import itertools
        self.high_edges = set()
        self.high_cycles = set()
        if not self.new_edges:
            return

        raw_high_edges = set()
        for u, v in self.new_edges:
            hd_uv = self._make_hd_node(u, v)
            for w in self.adj[u] - self.adj[v]:
                if w != v:
                    hd_uw = self._make_hd_node(u, w)
                    raw_high_edges.add((min(hd_uv, hd_uw), max(hd_uv, hd_uw)))
            for w in self.adj[v] - self.adj[u]:
                if w != u:
                    hd_vw = self._make_hd_node(v, w)
                    raw_high_edges.add((min(hd_uv, hd_vw), max(hd_uv, hd_vw)))

        for cycle_nodes in self.long_candidate_cycles:
            hd_cycle_nodes = [
                self._make_hd_node(u, v)
                for u in cycle_nodes
                for v in self.adj[u]
                if v in cycle_nodes and u < v
            ]
            for h1, h2 in itertools.combinations(hd_cycle_nodes, 2):
                he = (min(h1, h2), max(h1, h2))
                if he in raw_high_edges:
                    self.high_edges.add(he)
            if hd_cycle_nodes:
                self.high_cycles.add(frozenset(hd_cycle_nodes))

# ==========================================
# 吞噬黑洞构建器 (Devouring Blackhole Builder)
# ==========================================
class DevouringBlackholeBuilder:
    """吞噬黑洞构建器 - FrozenSet[int] 逻辑标准的 Tuple 环存储统一版"""

    def __init__(self, global_edges: Set[Tuple[int, int]], candidates: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]) -> None:
        start_time = time.time()
        Debug.info(f"🚀 DevouringBlackholeBuilder 初始化 | 候选环数: {len(candidates)} | 边数: {len(global_edges)}")

        # 1. 全局图
        self.global_edges = self._normalize_edges(global_edges)
        self.global_data_init = DataInitialization(self.global_edges)
        self.global_adj = self.global_data_init.adj
        self.global_edge_to_eid = self.global_data_init.edge_to_eid
        self.global_target_rank = self.global_data_init.target_rank
        self.global_tree_basis = self._normalize_cycle_list(self.global_data_init.basis)

        # =========================================================
        # 闭包绑定：将依赖 global_adj 的验证函数绑定为实例方法（完全内联实现）
        # =========================================================

        _adj = self.global_adj

        def _verify_chordless_cycle(
            cycle: Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]
        ) -> bool:
            """验证给定环是否为无弦环（完全内联，不调用外部函数）"""
            if not cycle:
                return False

            path_set = set(cycle[2])
            path_edges = set(cycle[1])

            # 0. 基本结构检查
            if len(path_set) < 3:
                return False
            if len(path_edges) != len(path_set):
                return False

            # 所有边必须完全属于 path_set
            for u, v in path_edges:
                if u == v:
                    return False
                if u not in path_set or v not in path_set:
                    return False

            # 1. 构建局部邻接
            local_adj: Dict[int, Set[int]] = defaultdict(set)
            for u, v in path_edges:
                local_adj[u].add(v)
                local_adj[v].add(u)

            # 2. 连通性检查
            start = next(iter(path_set))
            visited = {start}
            queue = deque([start])
            while queue:
                node = queue.popleft()
                for neighbor in local_adj.get(node, set()):
                    if neighbor not in visited:
                        visited.add(neighbor)
                        queue.append(neighbor)
            if len(visited) != len(path_set):
                return False

            # 3. 环结构 + 无弦检查
            for node in path_set:
                local_deg = len(local_adj.get(node, set()))
                global_induced_deg = len(_adj.get(node, set()) & path_set)
                # 环中每个节点局部度数必须为2
                if local_deg != 2:
                    return False
                # 无弦要求全局诱导度数也必须为2
                if global_induced_deg != 2:
                    return False

            return True

        def _verify_chordless_path(
            cycle: Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]
        ) -> bool:
            """验证给定路径是否为无弦路径（完全内联，不调用外部函数）"""
            path_set = set(cycle[2])
            path_edges = set(cycle[1])

            # 0. 基本结构检查
            if len(path_set) < 3:
                return False
            if len(path_edges) != len(path_set) - 1:
                return False

            # 所有边必须完全落在 path_set 内
            for u, v in path_edges:
                if u == v:
                    return False
                if u not in path_set or v not in path_set:
                    return False

            # 1. 构建局部邻接
            local_adj: Dict[int, Set[int]] = defaultdict(set)
            for u, v in path_edges:
                local_adj[u].add(v)
                local_adj[v].add(u)

            # 2. 连通性检查
            start = next(iter(path_set))
            visited = {start}
            queue = deque([start])
            while queue:
                node = queue.popleft()
                for neighbor in local_adj.get(node, set()):
                    if neighbor not in visited:
                        visited.add(neighbor)
                        queue.append(neighbor)
            if len(visited) != len(path_set):
                return False

            # 3. 局部路径结构 + 全局无弦检查
            endpoints = 0
            for node in path_set:
                local_deg = len(local_adj.get(node, set()))
                global_induced_deg = len(_adj.get(node, set()) & path_set)

                # 无弦要求：全局诱导度数 == 局部路径度数
                if local_deg != global_induced_deg:
                    return False

                # 路径端点
                if local_deg == 1:
                    endpoints += 1
                # 路径内部节点
                elif local_deg == 2:
                    pass
                # 其它度数全部非法
                else:
                    return False

            return endpoints == 2

        # 其余三个闭包保持不变（仍依赖 StaticMethod 或已内联）
        def _verify_chordless_path_nodes(nodes: FrozenSet[int]) -> bool:
            node_set = set(nodes)
            if len(node_set) < 2:
                return False
            local_edges = {(u, v) for u in node_set for v in _adj.get(u, set()) if v in node_set and u < v}
            if len(local_edges) != len(node_set) - 1:
                return False
            local_adj = defaultdict(set)
            for u, v in local_edges:
                local_adj[u].add(v)
                local_adj[v].add(u)
            endpoints = 0
            for node in node_set:
                local_degree = len(local_adj[node])
                induced_degree = len(_adj.get(node, set()) & node_set)
                if local_degree != induced_degree:
                    return False
                if local_degree == 1:
                    endpoints += 1
                elif local_degree != 2:
                    return False
            return endpoints == 2

        def _verify_chordless_cycle_nodes(nodes: FrozenSet[int]) -> bool:
            node_set = set(nodes)
            if len(node_set) < 3:
                return False
            return all(len(_adj.get(n, set()) & node_set) == 2 for n in node_set)

        def _generate_chordless_mapping_nodes(nodes: FrozenSet[int]) -> Tuple[List[int], List[int]]:
            node_set = set(nodes)
            local_adj = defaultdict(set)
            for u in node_set:
                for v in _adj.get(u, set()):
                    if v in node_set:
                        local_adj[u].add(v)
            endpoints, midpoints = [], []
            for node in node_set:
                degree = len(local_adj[node])
                induced_degree = len(_adj.get(node, set()) & node_set)
                if degree != induced_degree:
                    return [], []
                if degree == 1:
                    endpoints.append(node)
                elif degree == 2:
                    midpoints.append(node)
                else:
                    return [], []
            return (endpoints, midpoints) if len(endpoints) == 2 else ([], [])

        # 绑定到实例
        self._verify_chordless_cycle = _verify_chordless_cycle
        self._verify_chordless_path = _verify_chordless_path
        self._verify_chordless_path_nodes = _verify_chordless_path_nodes
        self._verify_chordless_cycle_nodes = _verify_chordless_cycle_nodes
        self._generate_chordless_mapping_nodes = _generate_chordless_mapping_nodes

        # 2. 全局生成树基分类
        self.tree_basis_chordless: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        self.tree_basis_chorded: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        for cyc in self.global_tree_basis:
            if self._verify_chordless_cycle(cyc):
                self.tree_basis_chordless.append(cyc)
            else:
                self.tree_basis_chorded.append(cyc)

        # 3. 保存原始候选环
        self.original_candidates = self._normalize_cycle_list(candidates)
        original_candidates_edges: Set[Tuple[int, int]] = {edge for cycle in self.original_candidates for edge in cycle[1]}
        self.original_candidates_edges = self._normalize_edges(original_candidates_edges)
        self.core_tree_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        self.current_tree_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        self.blackhole_tree_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []

        self.core_edges: Set[Tuple[int, int]] = set()
        self.current_edges: Set[Tuple[int, int]] = set()
        self.blackhole_edges: Set[Tuple[int, int]] = set()
        self.onion_edges: Set[Tuple[int, int]] = set()
        self.all_edges: Set[Tuple[int, int]] = set()

        # 4. 由候选环构造 core_edges
        self.all_cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = list(self.original_candidates)
        self.core_edges, self.current_edges, self.blackhole_edges, self.onion_edges = self.generate_core_edges()
        self.all_edges = self.original_candidates_edges | self.onion_edges

        self.all_cycles = self.get_correst_rest_cycles()

        # 核心图 —— 核心中的核心
        if len(self.core_edges) > 0:
            self.core_data_init = DataInitialization(self.core_edges)
            self.core_adj = self.core_data_init.adj
            self.core_edge_to_eid = self.core_data_init.edge_to_eid
            self.core_target_rank = self.core_data_init.target_rank
            self.core_tree_basis = self._normalize_cycle_list(self.core_data_init.basis)

        # 当前图 —— 核心中的候选
        if len(self.current_edges) > 0:
            self.current_data_init = DataInitialization(self.current_edges)
            self.current_adj = self.current_data_init.adj
            self.current_edge_to_eid = self.current_data_init.edge_to_eid
            self.current_target_rank = self.current_data_init.target_rank
            self.current_tree_basis = self._normalize_cycle_list(self.current_data_init.basis)

        # 黑洞图 —— 核心中的生成树
        if len(self.blackhole_edges) > 0:
            self.blackhole_data_init = DataInitialization(self.blackhole_edges)
            self.blackhole_adj = self.blackhole_data_init.adj
            self.blackhole_edge_to_eid = self.blackhole_data_init.edge_to_eid
            self.blackhole_target_rank = self.blackhole_data_init.target_rank
            self.blackhole_tree_basis = self._normalize_cycle_list(self.blackhole_data_init.basis)

        # 洋葱辅助结构
        self.onion_node_to_edges: Dict[FrozenSet[int], Set[FrozenSet[int]]] = defaultdict(set)
        self.onion_edge_to_nodes: Dict[FrozenSet[int], Set[FrozenSet[int]]] = defaultdict(set)
        self.onion_best_edges_adj: Dict[FrozenSet[int], Set[FrozenSet[int]]] = defaultdict(set)
        self.tree_chordless_cycles_edges: Set[Tuple[int, int]] = set()
        self.tree_chordless_cycles_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        self.current_components_count: int = 0

        Debug.fuse(f"[DevouringBlackholeBuilder] 初始化完成 | 基底环数: {len(self.original_candidates)}")
        Debug.timing("DevouringBlackholeBuilder 初始化完成", time.time() - start_time)

    # =========================================================
    # 一、辅助工具函数（类方法 / 静态方法 / 不依赖实例状态的辅助）
    # =========================================================

    @classmethod
    def _normalize_cycle(cls, cycle) -> Optional[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
        """统一将输入环转换成 Tuple 三元组"""
        if isinstance(cycle, tuple) and len(cycle) == 3:
            return (
                frozenset(cycle[0]),
                frozenset((min(u, v), max(u, v)) for u, v in cycle[1]),
                frozenset(cycle[2])
            )
        return None

    @classmethod
    def _normalize_cycle_list(cls, cycles) -> List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
        result = []
        for cycle in cycles or []:
            normalized = cls._normalize_cycle(cycle)
            if normalized is not None:
                result.append(normalized)
        return list(set(result))

    @staticmethod
    def _normalize_edges(edges: Set[Tuple[int, int]]) -> Set[Tuple[int, int]]:
        return {(min(u, v), max(u, v)) for u, v in edges if u != v}

    @staticmethod
    def _edges_to_cycles_mapping(global_edges: Set[Tuple[int, int]], global_tree_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]
        ) -> Tuple[Set[Tuple[int, int]], Set[Tuple[int, int]], Dict[int, Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]], Dict[Tuple[int, int], Set[int]]]:
        """从黑洞资产提取真实边集"""
        edges: Set[Tuple[int, int]] = set()
        
        # 建立 Cycle 到 EID 的映射
        cycle_to_eid: Dict[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]], int] = {
            cycle: i for i, cycle in enumerate(sorted(global_tree_basis))
        }
        eid_to_cycle: Dict[int, Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = {
            i: cycle for cycle, i in cycle_to_eid.items()
        }
        
        # 初始化所有全局边的映射集合
        edges_to_cycles_eids_mapping: Dict[Tuple[int, int], Set[int]] = {edge: set() for edge in global_edges}
        
        # 填充映射
        for cycle in global_tree_basis:
            if isinstance(cycle, tuple) and len(cycle) == 3:
                for u, v in cycle[1]:
                    edge = (min(u, v), max(u, v))
                    edges.add(edge)
                    edges_to_cycles_eids_mapping[edge].add(cycle_to_eid[cycle])
                    
        chord_edges: Set[Tuple[int, int]] = set()
        tree_edges: Set[Tuple[int, int]] = set()
        
        # 修正：精确分离 弦边、树边、游离边
        for edge, cycle_eids in edges_to_cycles_eids_mapping.items():
            if len(cycle_eids) > 1:
                tree_edges.add(edge)
            elif len(cycle_eids) == 1:
                chord_edges.add(edge)
                
        return chord_edges, tree_edges, eid_to_cycle, edges_to_cycles_eids_mapping

    def generate_core_edges(self) -> Tuple[Set[Tuple[int, int]], Set[Tuple[int, int]], Set[Tuple[int, int]], Set[Tuple[int, int]]]:
        """从 self.all_cycles 得到核心边集（加入连通性自愈机制）"""
        start_time = time.time()  # 计时开始

        self.core_edges: Set[Tuple[int, int]] = set()
        self.current_edges: Set[Tuple[int, int]] = set()
        self.blackhole_edges: Set[Tuple[int, int]] = set()
        self.onion_edges: Set[Tuple[int, int]] = set()

        current_basis, is_full = CSRBlackholeDevourer._final_incremental_reduction(
            self.global_edges, list(set(self.all_cycles + self.tree_basis_chordless)), self.global_target_rank
        )
        current_cycles_sorted = sorted(current_basis, key=lambda c: len(c[2]))
        Debug.info(f"[DEBUG] 当前基底数量: {len(current_cycles_sorted)}, 原始候选环数量: {len(self.all_cycles)}")
        if is_full:
            elapsed = time.time() - start_time
            Debug.info(f"[⏱️ 耗时] generate_core_edges: {elapsed:.4f} 秒")
            return self.core_edges, self.current_edges, self.blackhole_edges, self.global_edges

        global_chord_edges, global_tree_edges, global_eid_to_cycle, global_edges_to_cycles_eids_mapping = self._edges_to_cycles_mapping(self.global_edges, self.global_tree_basis)
        _, _, original_eid_to_cycle, original_edges_to_cycles_eids_mapping = self._edges_to_cycles_mapping(self.global_edges, self.original_candidates)
        
        core_edges_list: List[Set[Tuple[int, int]]] = []
        core_reducer = BlockwiseCycleReducer(self.global_edges, current_cycles_sorted)
        for edge in global_chord_edges:
            temp_core_edges: Set[Tuple[int, int]] = set()
            for cycle_eid in global_edges_to_cycles_eids_mapping[edge]:
                if core_reducer.check_independent(global_eid_to_cycle[cycle_eid]):
                    temp_core_edges.add(edge)
            if len(temp_core_edges) > 0:
                core_edges_list.append(temp_core_edges)
                
        core_edges_count: Dict[Tuple[int, int], int] = {edge: 0 for edge in self.global_edges}
        core_edge_list: List[Tuple[int, int]] = [edge for edges in core_edges_list for edge in edges]
        core_edges_count = Counter(core_edge_list)
        
        # 1. 原始聚合
        raw_core = set()
        for edge, count in core_edges_count.items():
            if original_edges_to_cycles_eids_mapping[edge]:
                for cycle_eid in original_edges_to_cycles_eids_mapping[edge]:
                    raw_core.update(original_eid_to_cycle[cycle_eid][1])
                    
        raw_current = set()
        raw_blackhole = set()
        for edge in raw_core:
            raw_current.add(edge)
            for cycle_eid in original_edges_to_cycles_eids_mapping[edge]:
                raw_current.update(original_eid_to_cycle[cycle_eid][1])
                
            raw_blackhole.add(edge)
            if edge in global_chord_edges:
                for cycle_eid in global_edges_to_cycles_eids_mapping[edge]:
                    raw_blackhole.update(global_eid_to_cycle[cycle_eid][1])

        # =================================================================
        # 🛡️ 连通性自愈机制 (Topological Self-Healing)
        # =================================================================
        def heal_edge_set(edges: Set[Tuple[int, int]], mapping: Dict, eid_to_cycle: Dict, name: str) -> Set[Tuple[int, int]]:
            if not edges:
                return edges
                
            # 如果连通量为 1，直接放行
            if DataInitialization(edges).connected_components_count == 1:
                return edges
                
            Debug.warn(f"[{name}] 连通分量 > 1 (已碎裂)！启动最长无弦环自愈重建...")
            
            # 找到最长的无弦环（定海神针）
            if not self.tree_basis_chordless:
                return edges  # 兜底：如果没有无弦环则返回原状
            longest_cyc = max(self.tree_basis_chordless, key=lambda c: len(c[2]))
            
            # 以最长环的边为骨架，吸附所有相关环
            healed_edges = set(longest_cyc[1])
            for e in longest_cyc[1]:
                if e in mapping:
                    for cycle_eid in mapping[e]:
                        healed_edges.update(eid_to_cycle[cycle_eid][1])
                        
            Debug.done(f"[{name}] 🩹 自愈完成！利用长为 {len(longest_cyc[1])} 的骨架环，重构为连通边集 (边数={len(healed_edges)})")
            return healed_edges

        # 2. 执行自愈检查，生成最终的绝对连通集
        self.core_edges = heal_edge_set(
            raw_core, original_edges_to_cycles_eids_mapping, original_eid_to_cycle, "CoreEdges"
        )
        self.current_edges = heal_edge_set(
            raw_current, original_edges_to_cycles_eids_mapping, original_eid_to_cycle, "CurrentEdges"
        )
        self.blackhole_edges = heal_edge_set(
            raw_blackhole, global_edges_to_cycles_eids_mapping, global_eid_to_cycle, "BlackholeEdges"
        )

        self.onion_edges: Set[Tuple[int, int]] = set()
        for two_edges in itertools.combinations([self.core_edges, self.current_edges, self.blackhole_edges], 2):
            if two_edges[0] & two_edges[1]:
                self.onion_edges = self.onion_edges | (two_edges[0] | two_edges[1])


        elapsed = time.time() - start_time
        Debug.info(f"[⏱️ 耗时] generate_core_edges: {elapsed:.4f} 秒, 汇总连通边集：{len(self.onion_edges)}")
        return self.core_edges, self.current_edges, self.blackhole_edges, self.onion_edges

    @staticmethod
    def run_localized_horton(
        global_edges: Set[Tuple[int, int]],
        seed_nodes: Set[int],
        current_cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
    ) -> List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
        """
        局部定向 Horton 扫尾探测。

        Args:
            global_edges: 全局边集
            seed_nodes: 种子节点集合
            current_cycles: 当前环基

        Returns:
            更新后的环基
        """
        start_time = time.time()  # 计时开始

        if not seed_nodes:
            elapsed = time.time() - start_time
            Debug.info(f"[⏱️ 耗时] run_localized_horton: {elapsed:.4f} 秒")
            return current_cycles

        # 构建邻接与 EID
        g_adj: Dict[int, Set[int]] = defaultdict(set)
        nodes: Set[int] = set()
        for u, v in global_edges:
            g_adj[u].add(v)
            g_adj[v].add(u)
            nodes.update((u, v))

        edge_to_eid = {e: i for i, e in enumerate(sorted(global_edges))}

        # 连通分量 & 目标秩
        visited: Set[int] = set()
        components = 0
        for n in nodes:
            if n not in visited:
                components += 1
                q = deque([n])
                visited.add(n)
                while q:
                    c = q.popleft()
                    for nb in g_adj[c]:
                        if nb not in visited:
                            visited.add(nb)
                            q.append(nb)
        target_rank = len(global_edges) - len(nodes) + components

        Debug.info(f"▶ Horton精准点杀 | 种子点数: {len(seed_nodes)}")

        # 全源 BFS
        all_paths: Dict[int, Dict[int, List[int]]] = {}
        for s in seed_nodes:
            paths: Dict[int, List[int]] = {s: [s]}
            q = deque([s])
            while q:
                v = q.popleft()
                for w in g_adj[v]:
                    if w not in paths:
                        paths[w] = paths[v] + [w]
                        q.append(w)
            all_paths[s] = paths

        # 枚举环
        horton_cycles = []
        seen: Set[FrozenSet[int]] = set()
        for x, y in global_edges:
            for s in seed_nodes:
                px = all_paths[s].get(x)
                py = all_paths[s].get(y)
                if px is None or py is None:
                    continue

                # LCA 必须为种子点本身
                last_common = None
                for i in range(min(len(px), len(py))):
                    if px[i] == py[i]:
                        last_common = px[i]
                    else:
                        break
                if last_common != s:
                    continue

                sig = frozenset(px + py)
                if len(sig) < 3 or sig in seen:
                    continue
                seen.add(sig)

                c_edges = frozenset(e for e in global_edges if e[0] in sig and e[1] in sig)
                c_eids = frozenset(edge_to_eid[e] for e in c_edges)
                temp = (c_eids, c_edges, sig)

                if StaticMethod.verify_chordless_cycle(temp, g_adj):
                    horton_cycles.append(temp)

        horton_cycles.sort(key=lambda c: len(c[2]))

        result, _ = CSRBlackholeDevourer._final_incremental_reduction(
            global_edges=global_edges,
            candidates=current_cycles + horton_cycles,
            global_target_rank=target_rank,
        )
        elapsed = time.time() - start_time
        Debug.info(f"[⏱️ 耗时] run_localized_horton: {elapsed:.4f} 秒")
        return result

    # =========================================================
    # 二、核心逻辑函数
    # =========================================================
    def get_correst_rest_cycles(self) -> List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
        """
        【合并重构版】增量消元与基底提纯（实例方法）
        """
        start_time = time.time()  # 计时开始
        
        is_connected, is_local_rank, is_global_edges = StaticMethod.verify_local_blackhole(
            global_edges=self.global_edges, candidates=self.all_cycles,
        )
        if is_connected and (is_local_rank or is_global_edges):
            return list(set(self.all_cycles))
        if len(self.all_edges) < len(self.original_candidates_edges) + len(self.onion_edges) and len(self.all_edges) < len(self.global_edges):
            all_data_init = DataInitialization(self.all_edges)
            all_adj = all_data_init.adj
            all_edge_to_eid = all_data_init.edge_to_eid
            all_target_rank = all_data_init.target_rank
            all_tree_basis = self._normalize_cycle_list(all_data_init.basis)
            all_tree_basis_chordless = [cyc for cyc in all_tree_basis if self._verify_chordless_cycle(cyc)]
            self.all_cycles.extend(all_tree_basis_chordless)
            self.all_cycles = list(set(self.all_cycles))
            self.core_edges, self.current_edges, self.blackhole_edges, self.onion_edges = self.generate_core_edges()

        elapsed = time.time() - start_time
        Debug.info(f"[⏱️ 耗时] get_correst_rest_cycles: {elapsed:.4f} 秒")
        return list(set(self.all_cycles))

    def get_blackhole_basis(self) -> List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
        """黑洞基底提取 - 重复调用 generate_core_edges + get_correst_rest_cycles 直至无弦环数量稳定"""
        start_time = time.time()
        Debug.info(f"[DEBUG] 开始提取黑洞基底 (迭代精炼版)")

        # 初始化候选环池：原始候选环 + 全局树基中的无弦环
        self.all_cycles = list(set(self.original_candidates + self.tree_basis_chordless))

        prev_chordless_count = -1
        iteration = 0

        while True:
            iteration += 1
            Debug.info(f"--- 黑洞提取迭代 {iteration} ---")

            # ① 用当前候选环重新生成核心/当前/黑洞/洋葱边集
            self.core_edges, self.current_edges, self.blackhole_edges, self.onion_edges = \
                self.generate_core_edges()

            # ② 扩展候选环（内部可能再次调用 generate_core_edges）
            self.all_cycles = self.get_correst_rest_cycles()

            # ③ 统计当前无弦环数量
            chordless_count = len([c for c in self.all_cycles if self._verify_chordless_cycle(c)])
            Debug.info(f"    当前无弦环数量: {chordless_count}")

            # ④ 无弦环数量不再增长则收敛退出
            if chordless_count == prev_chordless_count:
                Debug.info(f"✅ 无弦环数量稳定在 {chordless_count}，停止迭代")
                break

            prev_chordless_count = chordless_count

        # 最终筛选无弦环并进行线性无关约简
        chordless_pool = [c for c in self.all_cycles if self._verify_chordless_cycle(c)]
        final_basis, is_full = CSRBlackholeDevourer._final_incremental_reduction(
            self.global_edges, chordless_pool, self.global_target_rank
        )

        Debug.info(f"📈 [环数量追踪 - 黑洞] 最终确认纯净无弦环总数: {len(final_basis)}")
        Debug.timing("get_blackhole_basis 完成", time.time() - start_time)
        return final_basis

    def get_onion_basis(self) -> List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
        """洋葱式生长提取 (自适应形态：密集边界直接重构，稀疏断桥贪心延长)"""
        start_time = time.time()
        Debug.info("\n" + "="*60)
        Debug.info("🧅 get_onion_basis 启动")
        Debug.info(f"  当前 all_cycles 数量: {len(self.all_cycles)}")
        Debug.info(f"  全局边数: {len(self.global_edges)}, 目标秩: {self.global_target_rank}")

        # =================================================================
        # 1. 提取维度空洞，试探外部边界 (3节点探针)
        # =================================================================
        Debug.info("\n[阶段1] 提取锚点边（弦边）...")
        chord_edges, tree_edges, global_tree_basis = (
            DimensionCycleExtractor.generate_target_chord_edges(
                self.global_edges, self.global_tree_basis, self.all_cycles, self.global_target_rank,
            )
        )
        anchor_edges = chord_edges
        Debug.info(f"  锚点边数量: {len(anchor_edges)}, 树边数量: {len(tree_edges)}")

        # =================================================================
        # 2. 策略 B：贪心延长路径 (针对“独木桥”稀疏断桥)
        # =================================================================
        Debug.info("\n[阶段2] 查找独立路径（长度4）...")
        independent_paths: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        for is_cycle, paths_batch in CyclesAndPathsFinder.find_four_cycles_and_paths(self.global_edges, anchor_edges, "path"):
            if not is_cycle and len(paths_batch) > 0:
                independent_paths.extend(paths_batch)
        Debug.info(f"  原始路径数量: {len(independent_paths)}")

        best_edges: Set[Tuple[int, int]] = set()
        _, independent_paths, _, is_full = StaticMethod._final_incremental_reduction(
            self.global_edges, independent_paths, self.global_target_rank,
        )
        Debug.info(f"  约简后独立路径数量: {len(independent_paths)}, 满秩: {is_full}")
        if not is_full:
            Debug.info(f"⚠️ 警告：独立路径尚未满秩，差额: {self.global_target_rank - len(independent_paths)}")
        for path in independent_paths:
            best_edges.update(path[1])
        Debug.info(f"  收集到的种子边数量: {len(best_edges)}")

        # ---------- 第三步：构建节点/边映射，准备洋葱生长 ----------
        Debug.info("\n[阶段3] 构建拓扑映射...")
        best_edges_frozenset_adj: Dict[FrozenSet[int], Set[FrozenSet[int]]] = defaultdict(set)
        node_to_edges: Dict[FrozenSet[int], Set[FrozenSet[int]]] = defaultdict(set)
        edge_to_nodes: Dict[FrozenSet[int], Set[FrozenSet[int]]] = defaultdict(set)
        best_nodes_int_set: Set[int] = set(node for edge in best_edges for node in edge)
        Debug.info(f"  种子边覆盖节点数: {len(best_nodes_int_set)}")
        for edge in best_edges:
            u, v = edge
            best_edges_frozenset_adj[frozenset([u])].add(frozenset([v]))
            best_edges_frozenset_adj[frozenset([v])].add(frozenset([u]))
            unique_neighbors = (
                (self.global_adj[u] | self.global_adj[v])
                - {u, v}
                - (self.global_adj[u] & self.global_adj[v])
            ) & best_nodes_int_set
            for neighbor in unique_neighbors:
                node_to_edges[frozenset([neighbor])].add(frozenset([u, v]))
                edge_to_nodes[frozenset([u, v])].add(frozenset([neighbor]))

        # ==========================================
        # 方式一：洋葱基底提取
        # ==========================================
        Debug.info("\n[阶段4] 洋葱路径生长...")
        chordless_paths: Set[FrozenSet[int]] = set()
        total_start_nodes = len(node_to_edges)
        processed_nodes = 0
        for start_node, edges in node_to_edges.items():
            processed_nodes += 1
            if len(edges) == 0:
                continue
            if processed_nodes % 10 == 0 or processed_nodes == total_start_nodes:
                Debug.info(f"  处理节点 {processed_nodes}/{total_start_nodes}, 已发现无弦路径: {len(chordless_paths)}")

            visited = next(iter(edges))
            start_node_neighbors_set = frozenset()
            for node in best_edges_frozenset_adj[start_node]:
                start_node_neighbors_set = start_node_neighbors_set | node

            extend_nodes = edge_to_nodes[visited] & best_edges_frozenset_adj[visited - start_node_neighbors_set]
            if len(extend_nodes) >= 1:
                next_node = next(iter(extend_nodes))
                visited = visited | next_node
                next_edges = [e for e in node_to_edges[next_node] if len(e & visited) == 0]
                if len(next_edges) >= 1:
                    next_edge = next(iter(next_edges))
                    visited = visited | next_edge
                    path = visited
                    if CyclesAndPathsFinder.verify_chordless_path(list(path), self.global_adj):
                        endpoints, midpoints = CyclesAndPathsFinder.generate_chordless_mapping(list(path), self.global_adj)
                        if len(frozenset(endpoints) & start_node_neighbors_set) == 1 and len(endpoints) == 2:
                            next_node = frozenset(endpoints) - (frozenset(endpoints) & start_node_neighbors_set)
                            visited = visited | next_node
                            next_edges = [e for e in node_to_edges[next_node] if len(e & visited) == 0]
                            if len(next_edges) >= 1:
                                next_edge = next(iter(next_edges))
                                visited = visited | next_edge
                                path = visited
                            else:
                                continue
                            path_len_list: List[int] = []
                            while True:
                                if len(path_len_list) > 3 and path_len_list[-1] == path_len_list[-2] == path_len_list[-3]:
                                    chordless_paths.add(frozenset(list(path)))
                                    break
                                path_len_list.append(len(path))
                                if CyclesAndPathsFinder.verify_chordless_path(list(path), self.global_adj):
                                    endpoints, midpoints = CyclesAndPathsFinder.generate_chordless_mapping(list(path), self.global_adj)
                                    if len(frozenset(endpoints) & start_node_neighbors_set) == 1 and len(endpoints) == 2:
                                        next_node = frozenset(endpoints) - (frozenset(endpoints) & start_node_neighbors_set)
                                        visited = visited | next_node
                                        path = visited
                                        next_edges = [e for e in node_to_edges[next_node] if len(e & visited) == 0]
                                        if len(next_edges) >= 1:
                                            next_edge = next(iter(next_edges))
                                            visited = visited | next_edge
                                            path = visited
                                            if CyclesAndPathsFinder.verify_chordless_path(list(path), self.global_adj) or CyclesAndPathsFinder.verify_chordless_cycle(list(path), self.global_adj):
                                                continue
                                        else:
                                            if CyclesAndPathsFinder.verify_chordless_path(list(path), self.global_adj) or CyclesAndPathsFinder.verify_chordless_cycle(list(path), self.global_adj):
                                                continue
                                            else:
                                                break
                                    else:
                                        if CyclesAndPathsFinder.verify_chordless_path(list(path), self.global_adj) or CyclesAndPathsFinder.verify_chordless_cycle(list(path), self.global_adj):
                                            continue
                                        else:
                                            break
        Debug.info(f"  洋葱路径生长完成，共找到无弦路径: {len(chordless_paths)}")

        # 将节点集合转换为标准三元组
        new_chordless_paths: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        for path in chordless_paths:
            triplet = CyclesAndPathsFinder._make_triplet_inline(list(path), self.global_adj, self.global_edge_to_eid)
            if triplet is not None:
                new_chordless_paths.append(triplet)
        Debug.info(f"  转换为三元组的路径数量: {len(new_chordless_paths)}")

        # ---------- 第五步：路径闭合为环 ----------
        Debug.info("\n[阶段5] 路径闭合为环...")
        onion_chordless = []
        for idx, nodes in enumerate(new_chordless_paths):
            if CyclesAndPathsFinder.verify_chordless_cycle(list(nodes[2]), self.global_adj):
                triplet = CyclesAndPathsFinder._make_triplet_inline(list(nodes[2]), self.global_adj, self.global_edge_to_eid)
                if triplet is not None:
                    onion_chordless.append(triplet)
            elif CyclesAndPathsFinder.verify_chordless_path(list(nodes[2]), self.global_adj):
                endpoints, midpoints = CyclesAndPathsFinder.generate_chordless_mapping(list(nodes[2]), self.global_adj)
                nodes_forbid = set()
                for node in midpoints:
                    nodes_forbid.update(self.global_adj[node])
                nodes_closed = self.global_adj[min(endpoints)] & self.global_adj[max(endpoints)] - set(midpoints) - nodes_forbid
                for node in nodes_closed:
                    cycle_nodes = sorted(set(endpoints + midpoints + [node]))
                    if CyclesAndPathsFinder.verify_chordless_cycle(cycle_nodes, self.global_adj):
                        triplet = CyclesAndPathsFinder._make_triplet_inline(cycle_nodes, self.global_adj, self.global_edge_to_eid)
                        if triplet is not None:
                            onion_chordless.append(triplet)
        Debug.info(f"  最终生成洋葱无弦环数量: {len(onion_chordless)}")
        Debug.info("="*60 + "\n")

        Debug.done(f"[run_new_class] 洋葱环提取完成 | 无弦环数量: {len(onion_chordless)}")
        return onion_chordless

    def get_more_long_cycles(self) -> List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
        # =====================================================================
        # 阶段一：黑洞吞噬
        # =====================================================================
        start_time = time.time()  # 计时开始

        original_candidates = [cyc for cyc in self.get_blackhole_basis() if self._verify_chordless_cycle(cyc)]
        final_result, is_full = CSRBlackholeDevourer._final_incremental_reduction(
            global_edges=self.global_edges,
            candidates=list(set(original_candidates)),
            global_target_rank=self.global_target_rank
        )
        if is_full:
            elapsed = time.time() - start_time
            Debug.info(f"[⏱️ 耗时] get_more_long_cycles: {elapsed:.4f} 秒")
            return final_result

        # =====================================================================
        # 阶段二：洋葱爆破 (附带状态强制同步)
        # =====================================================================

        # 否则洋葱算法内部会读到空的 blackhole_edges！
        self.blackhole_basis = final_result
        Debug.info(f"🎯 [黑洞吞噬] 数量: {len(self.blackhole_basis)}")

        onion_assets = self.get_onion_basis()
        Debug.info(f"🎯 [洋葱爆破] 数量: {len(onion_assets)}")
        # 收集洋葱资产的节点，交给后续 Horton 作为最强诱饵，决不直接塞进 final_result 污染基底！
        onion_seed_nodes = set()
        for asset in onion_assets:
            onion_seed_nodes.update(asset[2])
        final_result = onion_assets + self.blackhole_basis
        final_result = list(set(final_result))
        final_result, is_full = CSRBlackholeDevourer._final_incremental_reduction(
            global_edges=self.global_edges,
            candidates=list(set(final_result + self.original_candidates)),
            global_target_rank=self.global_target_rank
        )
        Debug.fuse(f"黑洞算法和洋葱算法最终返回 {len(final_result)} 个无弦环")
        if is_full:
            elapsed = time.time() - start_time
            Debug.info(f"[⏱️ 耗时] get_more_long_cycles: {elapsed:.4f} 秒")
            return final_result
        

        # =====================================================================
        # 阶段三 + 阶段四：高维枢纽树扩展 & Horton 弦边定位（基底更新即中断重来）
        # =====================================================================
        core_reducer = BlockwiseCycleReducer(self.global_edges, final_result)
        tried_hub_nodes: Set[int] = set()
        tried_chord_edges: Set[Tuple[int, int]] = set()
        tried_56_chord_edges: Set[Tuple[int, int]] = set()
        sorted_chorded = sorted(self.tree_basis_chorded, key=lambda c: len(c[2]))

        while not is_full:
            basis_updated = False
            remaining_chord_edges: Set[Tuple[int, int]] = set()
            for cycle in sorted_chorded:
                if not core_reducer.check_independent(cycle):
                    continue
                cnodes = cycle[2]
                cedges = cycle[1]
                for u in cnodes:
                    for v in (self.global_adj[u] & cnodes):
                        if u < v and (u, v) not in cedges and (u, v) not in tried_chord_edges:
                            remaining_chord_edges.add((u, v))

            if remaining_chord_edges:
                new_edges = remaining_chord_edges - tried_56_chord_edges
                if new_edges:
                    tried_56_chord_edges.update(new_edges)
                    for finder in (
                        CyclesAndPathsFinder.find_four_cycles_and_paths,
                    ):
                        for is_cycle, target_cycles in finder(
                            self.global_edges,
                            new_edges,
                            "cycle",
                            adj=self.global_adj,
                            edge_to_eid=self.global_edge_to_eid,
                            global_target_rank=self.global_target_rank,
                        ):
                            if is_cycle:
                                for cyc in target_cycles:
                                    if core_reducer.add_candidate(cyc):
                                        final_result.append(cyc)
                                        basis_updated = True
                                        if len(final_result) >= self.global_target_rank:
                                            is_full = True
                                            break
                            if is_full:
                                break
                        if is_full:
                            break

                if is_full:
                    break

                ce_adj: Dict[int, Set[int]] = defaultdict(set)
                for u, v in remaining_chord_edges:
                    ce_adj[u].add(v)
                    ce_adj[v].add(u)
                ce_vis: Set[int] = set()
                ce_comps: List[Set[int]] = []
                for start_u in ce_adj:
                    if start_u in ce_vis:
                        continue
                    comp_nodes: Set[int] = {start_u}
                    ce_vis.add(start_u)
                    cq = deque([start_u])
                    while cq:
                        cu = cq.popleft()
                        for cv in ce_adj[cu]:
                            if cv not in ce_vis:
                                ce_vis.add(cv)
                                comp_nodes.add(cv)
                                cq.append(cv)
                    ce_comps.append(comp_nodes)

                ce_comps.sort(key=lambda c: len(c), reverse=True)
                for comp_nodes in ce_comps:
                    for u in comp_nodes:
                        for v in ce_adj[u]:
                            if u < v:
                                tried_chord_edges.add((u, v))
                    prev_set = set(final_result)
                    new_history = DevouringBlackholeBuilder.run_localized_horton(self.global_edges, comp_nodes, final_result)
                    if set(new_history) != prev_set:
                        for nc in new_history:
                            if nc not in prev_set:
                                core_reducer.add_candidate(nc)
                        final_result = new_history
                        if len(final_result) >= self.global_target_rank:
                            is_full = True
                        basis_updated = True
                        break

            if not basis_updated:
                break

        history_cycles = final_result
        Debug.info(f"🚀 [Horton扫尾结果] 已生成 {len(history_cycles)} 个无弦环，差额: {self.global_target_rank - len(history_cycles)}")

        elapsed = time.time() - start_time
        Debug.info(f"[⏱️ 耗时] get_more_long_cycles: {elapsed:.4f} 秒")
        return history_cycles

    @staticmethod
    def get_all_cycles(
        global_edges: Set[Tuple[int, int]],
        candidates: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
    ) -> List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
        if not global_edges:
            return list(candidates or [])
        norm_global_edges = {(u, v) if u < v else (v, u) for u, v in global_edges if u != v}
        builder = DevouringBlackholeBuilder(norm_global_edges, list(candidates or []))
        ultimate_basis = builder.get_more_long_cycles()
        if len(ultimate_basis) >= builder.global_target_rank:
            return ultimate_basis
        all_cands = sorted(set(ultimate_basis) | set(builder.original_candidates), key=lambda c: len(c[2]))
        cycles_basis, is_full = CSRBlackholeDevourer._final_incremental_reduction(
            global_edges=norm_global_edges,
            candidates=all_cands,
            global_target_rank=builder.global_target_rank,
        )
        if is_full:
            cycles_basis = list(set(cycles_basis) - {next(iter(cycles_basis))})
            return cycles_basis

        return cycles_basis



# ==========================================
# 主流程调用器 (Main Controller)
# ==========================================
class MainController:
    """主流程控制器：3–5 环增量提取、三级分流补全与最终满秩交付。"""
    def __init__(self, global_edges: Set[Tuple[int, int]], history_cycles: Optional[List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]] = None, history_cycles_len: Optional[List[int]] = None):
        self.global_edges = set((min(u, v), max(u, v)) for u, v in global_edges)
        self.data_init = DataInitialization(self.global_edges)
        self.global_target_rank = self.data_init.target_rank
        self.global_adj = self.data_init.adj
        self.global_edge_to_eid = self.data_init.edge_to_eid
        self.final_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        
        Debug.section(f"主模块初始化 | 全局边数: {len(self.global_edges)}, 目标秩: {self.global_target_rank}")
        self.tree_edges: Set[Tuple[int, int]] = set()
        self.tree_basis_chordless: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        self.tree_basis = self.data_init.basis

    @staticmethod
    def generate_target_cycles_original(global_edges: Set[Tuple[int, int]]):
        """提取 3–5 环并增量消元，满秩或仅差 1 秩时提前退出。"""
        history_cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        is_full: bool = False
        # 抽离统一执行流程
        global_data_init = DataInitialization(global_edges)
        global_target_rank, global_adj = global_data_init.target_rank, global_data_init.adj
        count_by_dim: Dict[int, int] = {}

        for target_dim in range(3, 6):
            DimensionCycle = DimensionCycleExtractor(global_edges=global_edges, target_dim=target_dim, history_cycles=history_cycles)
            for target_cycles in DimensionCycle.generate_target_cycles():
                history_cycles.extend(target_cycles)
            history_cycles = list(set(history_cycles))
            history_cycles, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                global_edges, history_cycles, global_target_rank
            )
            count_by_dim[target_dim] = len(history_cycles)
            max_history_cycle_len = max(len(cyc[2]) for cyc in history_cycles) if history_cycles else 0
            if is_full or (global_target_rank - len(history_cycles)) <= 1:
                return history_cycles, is_full, target_dim
        return history_cycles, is_full, 6


    @staticmethod
    def _try_high_dim_horton_before_devourer(
        global_edges: Set[Tuple[int, int]],
        history_cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
    ) -> Tuple[List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]], bool]:
        """在进入吞噬类前：用 len>4 长环构造 high_edges，按 min_len+1（最高6环）生成高维新环并跑局部 Horton。"""
        if not history_cycles:
            return history_cycles, False

        cand_fs = {c[2] for c in history_cycles if len(c[2]) >= 3}
        if not cand_fs:
            return history_cycles, False

        gen_dim = min(len(c) for c in cand_fs) + 1

        data_init = DataInitialization(global_edges, debug=False)
        global_target_rank = data_init.target_rank
        global_adj = data_init.adj
        global_edge_to_eid = data_init.edge_to_eid

        all_new_triplets = []
        seen_high_edges: Set[FrozenSet[Tuple[int, int]]] = set()

        all_new_triplets, is_full = CSRBlackholeDevourer._final_incremental_reduction(global_edges, history_cycles, global_target_rank)
        if is_full:
            return all_new_triplets, is_full
        merged = list(set(history_cycles) | set(all_new_triplets))
        chordless = sorted(
            [c for c in merged if StaticMethod.verify_chordless_cycle(c, global_adj)],
            key=lambda c: len(c[2]),
        )
        res = DevouringBlackholeBuilder.get_all_cycles(global_edges, chordless)
        return res, len(res) >= global_target_rank

    # ==================== 主迭代逻辑 ====================
    def iterate_target_cycles(self):
        """按 3–5 环提取 → 三级分流（gap==1 / <=10% 高维 Horton / 吞噬黑洞）补全无弦环基。"""
        # 第一阶段：提取 3–5 环并做增量消元
        history_cycles, is_full, exit_dim = self.generate_target_cycles_original(self.global_edges)
        self._early_exit_dim = exit_dim
        self._iter_is_full = is_full
        history_cycles_chordless = sorted(
            [cyc for cyc in history_cycles if StaticMethod.verify_chordless_cycle(cyc, self.global_adj)],
            key=lambda cyc: len(cyc[2]),
        )
        history_cycles, is_full = CSRBlackholeDevourer._final_incremental_reduction(
            self.global_edges, history_cycles_chordless, self.global_target_rank
        )
        self._iter_is_full = is_full
        if is_full:
            yield from history_cycles
            return
        else:
            gap = self.global_target_rank - len(history_cycles)
            if gap == 1:
                gap_reducer = BlockwiseCycleReducer(self.global_edges, history_cycles)
                for c in self.tree_basis:
                    if not gap_reducer.check_independent(c):
                        continue
                    if StaticMethod.verify_chordless_cycle(c, self.global_adj):
                        history_cycles.append(c)
                        self._iter_is_full = True
                        yield from history_cycles
                        return
                    cnodes = c[2]
                    init_sub = {(u, v) for u in cnodes for v in (self.global_adj[u] & cnodes) if u < v}
                    sub_q = deque([init_sub])
                    seen_subs = {frozenset(cnodes)}
                    while sub_q:
                        cur_sub = sub_q.popleft()
                        sub_basis = DataInitialization(cur_sub, debug=False).basis
                        for sc in sorted(sub_basis, key=lambda x: len(x[2])):
                            if StaticMethod.verify_chordless_cycle(sc, self.global_adj):
                                if gap_reducer.check_independent(sc):
                                    history_cycles.append(sc)
                                    self._iter_is_full = True
                                    yield from history_cycles
                                    return
                            else:
                                sc_nodes = sc[2]
                                if len(sc_nodes) < len({u for e in cur_sub for u in e}) and sc_nodes not in seen_subs:
                                    seen_subs.add(sc_nodes)
                                    sub_q.append({(u, v) for u in sc_nodes for v in (self.global_adj[u] & sc_nodes) if u < v})
                        # 若当前子图仍未拆出独立无弦环，从子图度>=3的节点起跑一次BFS生成树
                        sub_adj_loc: Dict[int, List[int]] = defaultdict(list)
                        for su, sv in cur_sub:
                            sub_adj_loc[su].append(sv)
                            sub_adj_loc[sv].append(su)
                        hubs = [u for u, nbrs in sub_adj_loc.items() if len(nbrs) >= 3]
                        if hubs:
                            root = hubs[0]
                            par: Dict[int, Optional[int]] = {root: None}
                            dep: Dict[int, int] = {root: 0}
                            q_b = deque([root])
                            te_loc: Set[Tuple[int, int]] = set()
                            while q_b:
                                u_b = q_b.popleft()
                                for v_b in sub_adj_loc[u_b]:
                                    if v_b not in par:
                                        par[v_b] = u_b
                                        dep[v_b] = dep[u_b] + 1
                                        te_loc.add((u_b, v_b) if u_b < v_b else (v_b, u_b))
                                        q_b.append(v_b)
                            for su, sv in cur_sub:
                                e_s = (su, sv) if su < sv else (sv, su)
                                if e_s in te_loc or su not in par or sv not in par:
                                    continue
                                a: Optional[int] = su
                                b: Optional[int] = sv
                                cs: Set[int] = set()
                                while a is not None and b is not None and dep[a] > dep[b]:
                                    cs.add(a); a = par[a]
                                while a is not None and b is not None and dep[b] > dep[a]:
                                    cs.add(b); b = par[b]
                                while a is not None and b is not None and a != b:
                                    cs.add(a); cs.add(b); a = par[a]; b = par[b]
                                if a is not None:
                                    cs.add(a)
                                if len(cs) >= 3:
                                    sc_t = CyclesAndPathsFinder._make_triplet_inline(list(cs), self.global_adj, self.global_edge_to_eid)
                                    if sc_t and StaticMethod.verify_chordless_cycle(sc_t, self.global_adj) and gap_reducer.check_independent(sc_t):
                                        history_cycles.append(sc_t)
                                        self._iter_is_full = True
                                        yield from history_cycles
                                        return
                    break
            elif self.global_target_rank > 0 and gap <= 0.1 * self.global_target_rank:
                history_cycles, is_full = self._try_high_dim_horton_before_devourer(self.global_edges, history_cycles)
                self._iter_is_full = is_full
                if is_full:
                    yield from history_cycles
                    return
            DevouringBlackhole = DevouringBlackholeBuilder(self.global_edges, history_cycles)
            basis = DevouringBlackhole.get_more_long_cycles()
            history_cycles.extend(basis)
            history_cycles = list(set(history_cycles))
            history_cycles, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                self.global_edges, history_cycles, self.global_target_rank
            )
            self._iter_is_full = is_full
            if is_full:
                yield from history_cycles
                return
            else:
                yield from history_cycles





    # ═════════════════════════════════════════════════════════
    # 清洗 + 最终交付
    # ═════════════════════════════════════════════════════════
    def get_more_long_cycles(self):
        start_time = time.time()
        Debug.section("MORE 进入")
        generated_basis = list(self.iterate_target_cycles())
        Debug.section(f"MORE iterate 返回 basis={len(generated_basis)}")
        if getattr(self, "_iter_is_full", False):
            final_basis = generated_basis
            is_full = True
        else:
            final_basis = []
            for cycle in generated_basis:
                if not isinstance(cycle, tuple) or len(cycle) != 3:
                    continue
                if not cycle[1] or not cycle[2]:
                    continue
                if StaticMethod.verify_chordless_cycle(cycle, self.global_adj):
                    final_basis.append(cycle)
            final_basis = list(set(final_basis))

            if len(final_basis) >= self.global_target_rank:
                final_basis.sort(key=lambda cycle: len(cycle[2]))
                final_basis, is_full = CSRBlackholeDevourer._final_incremental_reduction(
                    global_edges=self.global_edges,
                    candidates=final_basis,
                    global_target_rank=self.global_target_rank,
                )
            else:
                is_full = False

        from collections import Counter
        dist = Counter(len(c[2]) for c in final_basis)
        elapsed = time.time() - start_time

        if is_full:
            Debug.timing(
                f"[MORE][EXIT-01][满秩交付] 🎯 "
                f"环数={len(final_basis)} 分布={dict(sorted(dist.items()))}",
                elapsed,
            )
        else:
            Debug.timing(
                f"[MORE][EXIT-02][未满秩交付] ⚠️ "
                f"环数={len(final_basis)}/{self.global_target_rank} "
                f"gap={self.global_target_rank - len(final_basis)} "
                f"分布={dict(sorted(dist.items()))}",
                elapsed,
            )
        return final_basis


# ==============================================================================
# 🗜️ 环基后处理压缩模块
# ==============================================================================
class BlackholeBasis:
    """环基后处理压缩模块：联动 MainController / DevouringBlackholeBuilder / _final_incremental_reduction。"""

    def __init__(self, edges: Any, cycles: Any = None, auto_seed: bool = True):
        if isinstance(edges, str):
            raw = _load_edges(edges)
        elif callable(getattr(edges, "get_edgelist", None)):
            raw = list(edges.get_edgelist())
        elif callable(getattr(edges, "edges", None)):
            raw = list(edges.edges())
        else:
            raw = list(edges)
        self._edges, self._sorted_long_ints, self._long_int_to_orig = IntPairBijectiveCodec.build_long_int_mapping(raw)
        self._orig_to_idx = {(type(self._long_int_to_orig[li]), self._long_int_to_orig[li]): idx for idx, li in enumerate(self._sorted_long_ints)}
        self._adj: Dict[int, Set[int]] = defaultdict(set)
        for u, v in self._edges:
            self._adj[u].add(v)
            self._adj[v].add(u)
        self._edge_to_eid = {e: i for i, e in enumerate(sorted(self._edges))}
        comp, rank, _, v_cnt, e_cnt = StaticMethod.compute_components_and_rank(self._edges) if self._edges else (0, 0, 0, 0, 0)
        self.num_components, self.target_rank, self.num_nodes, self.num_edges = comp, rank, v_cnt, e_cnt
        if not self._edges:
            self._init_triplets = []
        elif cycles is not None:
            self._init_triplets = self._encode_triplets(cycles)
        elif auto_seed:
            self._init_triplets, _, _ = MainController.generate_target_cycles_original(self._edges)
        else:
            self._init_triplets = []
        self._controller = None
        self._builder = None

    @property
    def controller(self):
        if self._controller is None and self._edges:
            self._controller = MainController(self._edges)
        return self._controller

    @property
    def builder(self):
        if self._builder is None and self._edges:
            self._builder = DevouringBlackholeBuilder(self._edges, self._init_triplets)
        return self._builder

    def _decode_triplets(self, triplets, as_edges: bool = False, output_file: Optional[str] = None):
        _orig = lambda idx: self._long_int_to_orig[self._sorted_long_ints[idx]]
        v_cycs, e_cycs = [], []
        for cyc in triplets:
            if not cyc or len(cyc) < 3:
                continue
            rn = {_orig(n) for n in cyc[2]}
            if not rn:
                continue
            re_ = []
            for ui, vi in cyc[1]:
                ru, rv = _orig(ui), _orig(vi)
                try:
                    re_.append((min(ru, rv), max(ru, rv)))
                except TypeError:
                    re_.append((ru, rv) if (type(ru).__qualname__, str(ru)) <= (type(rv).__qualname__, str(rv)) else (rv, ru))
            v_cycs.append(rn)
            e_cycs.append(frozenset(re_))
        res = e_cycs if as_edges else v_cycs
        if output_file:
            _write_cycles(output_file, res, (lambda e: f"{e[0]}-{e[1]}") if as_edges else str)
        return res

    def _encode_triplets(self, cycles):
        triplets = []
        for cyc in (cycles or ()):
            items = list(cyc)
            if not items:
                continue
            first = items[0]
            is_edge = (
                isinstance(first, tuple) and len(first) == 2
                and (type(first[0]), first[0]) in self._orig_to_idx and (type(first[1]), first[1]) in self._orig_to_idx
                and (lambda a, b: (a, b) if a < b else (b, a))(self._orig_to_idx[(type(first[0]), first[0])], self._orig_to_idx[(type(first[1]), first[1])]) in self._edge_to_eid
            )
            cyc_edges, cyc_nodes, valid = set(), set(), True
            if is_edge:
                for it in items:
                    if not (isinstance(it, tuple) and len(it) == 2):
                        valid = False; break
                    ku, kv = (type(it[0]), it[0]), (type(it[1]), it[1])
                    if ku not in self._orig_to_idx or kv not in self._orig_to_idx:
                        valid = False; break
                    iu, iv = self._orig_to_idx[ku], self._orig_to_idx[kv]
                    e = (iu, iv) if iu < iv else (iv, iu)
                    if e not in self._edge_to_eid:
                        valid = False; break
                    cyc_edges.add(e); cyc_nodes.update((iu, iv))
            else:
                for u in items:
                    ku = (type(u), u)
                    if ku not in self._orig_to_idx:
                        valid = False; break
                    cyc_nodes.add(self._orig_to_idx[ku])
                if valid:
                    cyc_edges = {(iu, iv) for iu in cyc_nodes for iv in self._adj.get(iu, ()) if iv in cyc_nodes and iu < iv}
            if valid and len(cyc_nodes) >= 3:
                eids = frozenset(self._edge_to_eid[e] for e in cyc_edges if e in self._edge_to_eid)
                triplets.append((eids, frozenset(cyc_edges), frozenset(cyc_nodes)))
        return triplets

    @staticmethod
    def _verify_full_rank_chordless(
        edges: Set[Tuple[int, int]],
        cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
    ) -> Tuple[List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]], bool]:
        """第一步：消元验证是否满秩无弦；满秩无弦直接返回，不满秩用黑洞类补成满秩。"""
        reduced_cycles, is_full = BlackholeBasis._reduce_valid(edges, cycles)
        if is_full:
            return reduced_cycles, True
        pool = list(reduced_cycles) + DevouringBlackholeBuilder(edges, []).get_more_long_cycles()
        target_rank = StaticMethod.compute_components_and_rank(edges)[1] if edges else 0
        res, _, _, is_full = StaticMethod._final_incremental_reduction(edges, pool, target_rank)
        return res, is_full

    @staticmethod
    def _is_valid_chordless_cycle(
        c: Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]],
        adj: Dict[int, Set[int]],
    ) -> bool:
        if not c or len(c) < 3 or not StaticMethod.verify_chordless_cycle(c, adj):
            return False
        nodes = c[2]
        start = next(iter(nodes))
        visited, q = {start}, deque([start])
        while q:
            for nxt in adj.get(q.popleft(), ()):
                if nxt in nodes and nxt not in visited:
                    visited.add(nxt); q.append(nxt)
        return len(visited) == len(nodes)

    @staticmethod
    def _build_adj_and_rank(edges: Iterable[Tuple[int, int]]) -> Tuple[Dict[int, Set[int]], int]:
        edge_set = set(edges)
        adj: Dict[int, Set[int]] = defaultdict(set)
        for u, v in edge_set:
            adj[u].add(v); adj[v].add(u)
        rank = StaticMethod.compute_components_and_rank(edge_set)[1] if edge_set else 0
        return adj, rank

    @staticmethod
    def _reduce_valid(
        edges: Set[Tuple[int, int]],
        cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
    ) -> Tuple[List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]], bool]:
        adj, target_rank = BlackholeBasis._build_adj_and_rank(edges)
        dedup, seen = [], set()
        for c in cycles:
            if c and len(c) >= 3 and c[2] not in seen and BlackholeBasis._is_valid_chordless_cycle(c, adj):
                seen.add(c[2]); dedup.append(c)
        res, _, _, is_full = StaticMethod._final_incremental_reduction(edges, dedup, target_rank)
        return res, is_full

    @staticmethod
    def _edges_to_cycles_mapping(
        global_edges: Set[Tuple[int, int]],
        cycles_basis: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
    ) -> Tuple[
        Set[Tuple[int, int]],
        Set[Tuple[int, int]],
        Dict[Tuple[int, int], Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
        Dict[Tuple[int, int], Set[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]],
        Dict[int, Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
        Dict[Tuple[int, int], Set[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]],
    ]:
        cycle_to_eid = {cycle: i for i, cycle in enumerate(sorted(cycles_basis))}
        eid_to_cycle = {i: cycle for cycle, i in cycle_to_eid.items()}
        edges_to_cycles_mapping: Dict[Tuple[int, int], Set[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]] = defaultdict(set)
        chord_edges: Set[Tuple[int, int]] = set()
        tree_edges: Set[Tuple[int, int]] = set()
        chord_edge_to_cycle: Dict[Tuple[int, int], Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = defaultdict(lambda: (frozenset(), frozenset(), frozenset()))
        tree_edge_to_cycles: Dict[Tuple[int, int], Set[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]] = defaultdict(set)

        for cycle in cycles_basis:
            for u, v in cycle[1]:
                edge = (u, v) if u < v else (v, u)
                edges_to_cycles_mapping[edge].add(cycle)

        for edge, cycles in edges_to_cycles_mapping.items():
            if len(cycles) > 1:
                tree_edges.add(edge)
                tree_edge_to_cycles[edge] = set(cycles)
            else:
                chord_edges.add(edge)
                chord_edge_to_cycle[edge] = next(iter(cycles))
        return chord_edges, tree_edges, chord_edge_to_cycle, tree_edge_to_cycles, eid_to_cycle, edges_to_cycles_mapping

    @staticmethod
    def _peel_long_cycle_tree_edges(
        edges: Set[Tuple[int, int]],
        cycles: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
    ) -> Tuple[List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]], Set[Tuple[int, int]], List[int]]:
        cycles, _ = BlackholeBasis._verify_full_rank_chordless(edges, cycles)
        adj, target_rank = BlackholeBasis._build_adj_and_rank(edges)
        short_thresh = max(6, min((len(c[2]) for c in cycles), default=0))
        short_basis = sorted((c for c in cycles if len(c[2]) <= short_thresh), key=lambda c: (len(c[2]), sorted(c[2])))
        long_cycs_sorted = sorted((c for c in cycles if len(c[2]) > short_thresh), key=lambda c: (len(c[2]), sorted(c[2])))
        short_edges = {e for c in short_basis for e in c[1]}
        chord_edges, tree_edges_map, chord_edge_to_cycle, tree_edge_to_cycles, eid_to_cycle, edges_to_cycles_mapping = BlackholeBasis._edges_to_cycles_mapping(edges, short_basis + long_cycs_sorted)
        edge_to_eid = {e: i for i, e in enumerate(sorted(edges))}
        cur_basis = list(cycles)
        cur_sigs = {c[2] for c in cur_basis}
        cur_weight = sum(len(c[2]) for c in cur_basis)
        tree_edges: Set[Tuple[int, int]] = set()
        seed_nodes: List[int] = []
        stuck_long_nodes: Set[int] = set()

        def _bfs_chordless(sub_edges: Set[Tuple[int, int]], roots: Iterable[int]) -> List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
            sub_adj: Dict[int, Set[int]] = defaultdict(set)
            for u, v in sub_edges:
                sub_adj[u].add(v); sub_adj[v].add(u)
            found_cl, seen_fs = [], set()
            for root in roots:
                if root not in sub_adj:
                    continue
                parent: Dict[int, Optional[int]] = {root: None}
                depth: Dict[int, int] = {root: 0}
                q_bfs, te_local = deque([root]), set()
                while q_bfs:
                    u = q_bfs.popleft()
                    for v in sub_adj[u]:
                        if v not in parent:
                            parent[v], depth[v] = u, depth[u] + 1
                            te_local.add((u, v) if u < v else (v, u))
                            q_bfs.append(v)
                for eu, ev in sub_edges:
                    if (eu, ev) in te_local or eu not in parent or ev not in parent:
                        continue
                    a, b, cs = eu, ev, set()
                    while depth[a] > depth[b]: cs.add(a); a = parent[a]  # type: ignore[assignment]
                    while depth[b] > depth[a]: cs.add(b); b = parent[b]  # type: ignore[assignment]
                    while a != b: cs.update((a, b)); a, b = parent[a], parent[b]  # type: ignore[assignment]
                    cs.add(a)
                    fs = frozenset(cs)
                    if len(fs) >= 3 and fs not in seen_fs and all(len(adj.get(x, set()) & fs) == 2 for x in fs):
                        seen_fs.add(fs)
                        t = CyclesAndPathsFinder._make_triplet_inline(list(fs), adj, edge_to_eid)
                        if t:
                            found_cl.append(t)
            return found_cl

        def _expand_chorded_and_reduce(
            ext_edges: Set[Tuple[int, int]],
            e2c_map: Dict[Tuple[int, int], Set[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]],
        ) -> Tuple[
            List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
            List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]],
        ]:
            if not ext_edges or StaticMethod.compute_components_and_rank(ext_edges)[1] <= 0:
                return [], []
            gtc, _ = DataInitialization(ext_edges, debug=False).build_global_spanning_tree_basis()
            gtc_cl = [tc for tc in gtc if BlackholeBasis._is_valid_chordless_cycle(tc, adj)]
            gtc_cd = [tc for tc in gtc if not BlackholeBasis._is_valid_chordless_cycle(tc, adj)]
            return gtc_cl, gtc_cd

        acc_cl: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        acc_cd: List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]] = []
        long_cycs_desc = sorted(
            (c for c in cur_basis if len(c[2]) > short_thresh),
            key=lambda c: (-len(c[2]), sorted(c[2])),
        )
        chord_edges, tree_edges_map, chord_edge_to_cycle, tree_edge_to_cycles, eid_to_cycle, edges_to_cycles_mapping = BlackholeBasis._edges_to_cycles_mapping(edges, cur_basis)
        covered_sigs: Set[FrozenSet[int]] = set()
        skipped_count = 0
        processed_count = 0
        idx = 0
        while idx < len(long_cycs_desc):
            lc = long_cycs_desc[idx]
            idx += 1
            if lc[2] not in cur_sigs or lc[2] in covered_sigs:
                skipped_count += 1
                continue
            processed_count += 1
            assoc_short_list = [
                c for e in lc[1] for c in edges_to_cycles_mapping.get(e, ())
                if c != lc and len(c[2]) <= short_thresh
            ]
            short_freq = Counter(assoc_short_list)
            top_short_cycle = short_freq.most_common(1)[0][0] if short_freq else None
            top_short_edges = set(top_short_cycle[1]) if top_short_cycle else set()
            mapped_long_cycles = {
                c for e in top_short_edges for c in edges_to_cycles_mapping.get(e, ())
                if len(c[2]) > short_thresh
            }
            cur_edges = set(lc[1]) | top_short_edges | {ce for c in mapped_long_cycles for ce in c[1]}
            sub_chordless = _bfs_chordless(cur_edges, sorted(top_short_cycle[2])) if top_short_cycle else []
            if sub_chordless:
                acc_cl.extend(sub_chordless)
                covered_sigs.add(lc[2])
                covered_sigs.update(c[2] for c in mapped_long_cycles)
                rel_short = {c for e in lc[1] for c in edges_to_cycles_mapping.get(e, ()) if len(c[2]) <= short_thresh}
                ext_edges = set(lc[1]) | {ce for c in rel_short for ce in c[1]}
                gtc_cl, gtc_cd = _expand_chorded_and_reduce(ext_edges, edges_to_cycles_mapping)
                acc_cl.extend(gtc_cl)
                if not gtc_cd:
                    merged_basis, _ = BlackholeBasis._reduce_valid(edges, cur_basis + acc_cl)
                    acc_cl.clear()
                    if sum(len(c[2]) for c in merged_basis) < cur_weight:
                        cur_basis = merged_basis
                        cur_sigs = {c[2] for c in cur_basis}
                        cur_weight = sum(len(c[2]) for c in cur_basis)
                        long_cycs_desc = sorted(
                            (c for c in cur_basis if len(c[2]) > short_thresh),
                            key=lambda c: (-len(c[2]), sorted(c[2])),
                        )
                        chord_edges, tree_edges_map, chord_edge_to_cycle, tree_edge_to_cycles, eid_to_cycle, edges_to_cycles_mapping = BlackholeBasis._edges_to_cycles_mapping(edges, cur_basis)
                    break
                else:
                    acc_cd.extend(gtc_cd)
            else:
                stuck_long_nodes.update(lc[2])

        if acc_cl:
            merged_basis, _ = BlackholeBasis._reduce_valid(edges, cur_basis + acc_cl)
            if sum(len(c[2]) for c in merged_basis) < cur_weight:
                cur_basis = merged_basis
                cur_sigs = {c[2] for c in cur_basis}
                cur_weight = sum(len(c[2]) for c in cur_basis)

        Debug.info(f"[BlackholeBasis] 长环总数: {len(long_cycs_desc)}, 跳过次数: {skipped_count}, 实际处理: {processed_count}, 累计无弦: {len(acc_cl)}, 累计有弦: {len(acc_cd)}, 权重: {cur_weight}")

        if acc_cd:
            cur_short = [c for c in cur_basis if len(c[2]) <= short_thresh]
            cd_reducer = BlockwiseCycleReducer(edges, cur_short)
            indep_cd = [c for c in sorted(acc_cd, key=lambda c: len(c[2])) if cd_reducer.add_candidate(c)]
            cur_short_edges = {e for c in cur_short for e in c[1]}
            core_cd = [c for c in indep_cd if c[1] & cur_short_edges]
            seen_cd_states: Set[FrozenSet[Tuple[int, int]]] = set()
            while core_cd:
                top_core = max(core_cd, key=lambda c: len(c[2]))
                cd_edges = set(top_core[1])
                rel_all = {s for e in cd_edges for s in edges_to_cycles_mapping.get(e, ())}
                cd_sub_edges = cd_edges | {se for s in rel_all for se in s[1]}
                st = frozenset(cd_sub_edges)
                if st in seen_cd_states:
                    break
                seen_cd_states.add(st)
                cd_gtc, _ = DataInitialization(cd_sub_edges, debug=False).build_global_spanning_tree_basis()
                cd_cl = [tc for tc in cd_gtc if BlackholeBasis._is_valid_chordless_cycle(tc, adj)]
                cd_cd = [tc for tc in cd_gtc if not BlackholeBasis._is_valid_chordless_cycle(tc, adj)]
                Debug.info(f"[BlackholeBasis] 核心有弦环: 核心={len(core_cd)}(len={len(top_core[2])}), 子图边={len(cd_sub_edges)}, 生成树无弦={len(cd_cl)}, 有弦={len(cd_cd)}")
                if not cd_cl:
                    break
                h_basis, _ = BlackholeBasis._reduce_valid(edges, cur_basis + cd_cl)
                new_h_w = sum(len(c[2]) for c in h_basis)
                if new_h_w >= cur_weight:
                    break
                cur_basis = h_basis
                cur_sigs = {c[2] for c in cur_basis}
                cur_weight = new_h_w
                cur_short = [c for c in cur_basis if len(c[2]) <= short_thresh]
                cur_short_edges = {e for c in cur_short for e in c[1]}
                chord_edges, tree_edges_map, chord_edge_to_cycle, tree_edge_to_cycles, eid_to_cycle, edges_to_cycles_mapping = BlackholeBasis._edges_to_cycles_mapping(edges, cur_basis)
                core_cd = [tc for tc in cd_cd if tc[1] & cur_short_edges]
            if core_cd:
                cd_nodes = {u for c in core_cd for u in c[2]}
                reorg_cd_edges = {e for e in edges if e[0] in cd_nodes and e[1] in cd_nodes}
                if StaticMethod.compute_components_and_rank(reorg_cd_edges)[1] > 0:
                    r_cd_gtc, _ = DataInitialization(reorg_cd_edges, debug=False).build_global_spanning_tree_basis()
                    r_cd_cl = [tc for tc in r_cd_gtc if BlackholeBasis._is_valid_chordless_cycle(tc, adj)]
                    Debug.info(f"[BlackholeBasis] 有弦环内部重组: 点={len(cd_nodes)}, 边={len(reorg_cd_edges)}, 生成树无弦={len(r_cd_cl)}")
                    if r_cd_cl:
                        h_basis, _ = BlackholeBasis._reduce_valid(edges, cur_basis + r_cd_cl)
                        if sum(len(c[2]) for c in h_basis) < cur_weight:
                            cur_basis = h_basis
                            cur_sigs = {c[2] for c in cur_basis}
                            cur_weight = sum(len(c[2]) for c in cur_basis)

        if stuck_long_nodes:
            reorg_edges = {e for e in edges if e[0] in stuck_long_nodes and e[1] in stuck_long_nodes}
            if StaticMethod.compute_components_and_rank(reorg_edges)[1] > 0:
                r_gtc, _ = DataInitialization(reorg_edges, debug=False).build_global_spanning_tree_basis()
                r_cl = [tc for tc in r_gtc if BlackholeBasis._is_valid_chordless_cycle(tc, adj)]
                if r_cl:
                    cur_basis, _ = BlackholeBasis._reduce_valid(edges, cur_basis + r_cl)
                tree_edges = reorg_edges - short_edges
                t_adj: Dict[int, Set[int]] = defaultdict(set)
                for u, v in tree_edges:
                    t_adj[u].add(v); t_adj[v].add(u)
                deg2 = {u for u, nbrs in t_adj.items() if len(nbrs) == 2}
                int_nodes = {u for x, y in tree_edges if x in deg2 and y in deg2 for u in (x, y)}
                short_nodes = {u for c in short_basis for u in c[2]}
                seed_nodes = sorted((deg2 - int_nodes) - short_nodes)

        return cur_basis, tree_edges, seed_nodes

    @staticmethod
    def _bfs_seed_cycles(
        edges: Set[Tuple[int, int]],
        seed_nodes: List[int],
    ) -> List[Tuple[FrozenSet[int], FrozenSet[Tuple[int, int]], FrozenSet[int]]]:
        if not seed_nodes:
            return []
        adj, _ = BlackholeBasis._build_adj_and_rank(edges)
        edge_to_eid = {e: i for i, e in enumerate(sorted(edges))}
        found, seen_ep = [], set()
        for root in seed_nodes:
            parent: Dict[int, Optional[int]] = {root: None}
            depth: Dict[int, int] = {root: 0}
            q_bfs, te_local = deque([root]), set()
            while q_bfs:
                u = q_bfs.popleft()
                for v in adj.get(u, ()):
                    if v not in parent:
                        parent[v], depth[v] = u, depth[u] + 1
                        te_local.add((u, v) if u < v else (v, u)); q_bfs.append(v)
            for eu, ev in edges:
                if (eu, ev) in te_local or eu not in parent or ev not in parent:
                    continue
                a, b, cs = eu, ev, set()
                while depth[a] > depth[b]: cs.add(a); a = parent[a]  # type: ignore[assignment]
                while depth[b] > depth[a]: cs.add(b); b = parent[b]  # type: ignore[assignment]
                while a != b: cs.update((a, b)); a, b = parent[a], parent[b]  # type: ignore[assignment]
                cs.add(a)
                fs = frozenset(cs)
                if len(fs) >= 3 and fs not in seen_ep and all(len(adj.get(x, set()) & fs) == 2 for x in fs):
                    seen_ep.add(fs)
                    t = CyclesAndPathsFinder._make_triplet_inline(list(fs), adj, edge_to_eid)
                    if t:
                        found.append(t)
        return found

    @staticmethod
    def _compress_core(
        edges: Any,
        cycles: Iterable[Iterable[Any]],
        as_edges: bool = False,
        output_file: Optional[str] = None,
    ) -> List[Any]:
        bh = BlackholeBasis(edges, auto_seed=False)
        if not bh._edges:
            return []
        reduced_cycles, is_full = BlackholeBasis._verify_full_rank_chordless(bh._edges, bh._encode_triplets(cycles))

        if reduced_cycles and not any(len(c[2]) <= 6 for c in reduced_cycles):
            gtc0, _ = DataInitialization(bh._edges, debug=False).build_global_spanning_tree_basis()
            tree_chordless = [tc for tc in gtc0 if BlackholeBasis._is_valid_chordless_cycle(tc, bh._adj)]
            tried0, _ = MainController._try_high_dim_horton_before_devourer(bh._edges, tree_chordless or reduced_cycles)
            if tried0 or tree_chordless:
                reduced_cycles, _ = BlackholeBasis._reduce_valid(
                    bh._edges, list(tree_chordless) + list(reduced_cycles) + list(tried0 or ())
                )

        while reduced_cycles:
            prev_min_len = min((len(c[2]) for c in reduced_cycles), default=0)
            prev_weight = sum(len(c[2]) for c in reduced_cycles)
            short_thresh = max(6, prev_min_len)
            if not any(len(c[2]) > short_thresh for c in reduced_cycles):
                break
            cur_basis, tree_edges, seed_nodes = BlackholeBasis._peel_long_cycle_tree_edges(bh._edges, reduced_cycles)
            bfs_cycs = BlackholeBasis._bfs_seed_cycles(bh._edges, seed_nodes)
            reduced_cycles, _ = BlackholeBasis._reduce_valid(bh._edges, cur_basis + bfs_cycs + list(reduced_cycles))
            if sum(len(c[2]) for c in reduced_cycles) < prev_weight and tree_edges and seed_nodes:
                cur_short = [c for c in reduced_cycles if len(c[2]) <= short_thresh]
                h_cycs = DevouringBlackholeBuilder.run_localized_horton(bh._edges, set(seed_nodes), cur_short)
                if h_cycs:
                    reduced_cycles, _ = BlackholeBasis._reduce_valid(bh._edges, list(reduced_cycles) + h_cycs)
            if sum(len(c[2]) for c in reduced_cycles) >= prev_weight:
                break

        return bh._decode_triplets(reduced_cycles, as_edges=as_edges, output_file=output_file)

    @staticmethod
    def compress(edges: Any, cycles: Iterable[Iterable[Any]]) -> List[Set[Any]]:
        return BlackholeBasis._compress_core(edges, cycles)

    @staticmethod
    def compress_basis(edges: Any, cycles: Iterable[Iterable[Any]]) -> List[Set[Any]]:
        return BlackholeBasis._compress_core(edges, cycles)


# ==============================================================================
# 🌐 公开 API
# ==============================================================================

def _load_edges(edges):
    """统一加载边集：支持文件路径或任意边集合，原样交由 IntPairBijectiveCodec 编码归一化。"""
    if isinstance(edges, str):
        return StaticMethod.input_file_lines(edges)
    return list(edges)


def _run_encoded_pipeline(raw_edges):
    """统一通过 IntPairBijectiveCodec 编码、MainController 求解并还原节点与边集合。"""
    start_time = time.time()
    Debug.section("开始收集最终结果...")

    edges, sorted_long_ints, long_int_to_orig = IntPairBijectiveCodec.build_long_int_mapping(raw_edges)
    controller = MainController(edges)
    final_basis = controller.get_more_long_cycles()

    def _orig(idx: int):
        return long_int_to_orig[sorted_long_ints[idx]]

    vertex_cycles = []
    edge_cycles = []
    for cyc in final_basis:
        if not cyc or len(cyc) < 3:
            continue
        real_nodes = {_orig(node) for node in cyc[2]}
        if not real_nodes:
            continue
        real_edges = []
        for u_idx, v_idx in cyc[1]:
            ru, rv = _orig(u_idx), _orig(v_idx)
            try:
                real_edges.append((min(ru, rv), max(ru, rv)))
            except TypeError:
                real_edges.append((ru, rv) if (type(ru).__qualname__, str(ru)) <= (type(rv).__qualname__, str(rv)) else (rv, ru))
        vertex_cycles.append(real_nodes)
        edge_cycles.append(frozenset(real_edges))

    Debug.timing(
        f"get_cycles_results 完成 | 共 {len(vertex_cycles)} 个环",
        time.time() - start_time,
    )
    Debug.done(f"RESULT EXIT=01 共 {len(vertex_cycles)} 个环")
    return vertex_cycles, edge_cycles


def get_cycles_results(raw_edges):
    vertex_cycles, _ = _run_encoded_pipeline(raw_edges)
    return vertex_cycles


def _write_cycles(output_file: str, cycles, fmt) -> None:
    def _safe_key(x):
        return (type(x).__qualname__, str(x))

    with open(output_file, "w", encoding="utf-8") as f:
        for cyc in cycles:
            try:
                ordered = sorted(cyc)
            except TypeError:
                ordered = sorted(cyc, key=_safe_key)
            f.write(" ".join(fmt(item) for item in ordered) + "\n")


def chordless_cycle_basis(edges, output_file=None):
    """
    纯 Python 满秩无弦环基 —— 顶点集合版。

    完全依赖三层实现：
      - IntPairBijectiveCodec: 原始边 -> 整数节点编码
      - DataInitialization   : 邻接表 / 目标秩 / 生成树基础环
      - MainController       : 主环生成 + 反解回原始节点（get_cycles_results）

    Args:
        edges: Iterable[Tuple[Any, Any]] 或 文件路径 (str)
        output_file: 可选，输出文件路径（每行一个环，空格分隔顶点）

    Returns:
        List[Set[Any]] — 满秩无弦环基，每个环为原始节点集合
    """
    raw = _load_edges(edges)
    result = get_cycles_results(raw)
    if output_file:
        _write_cycles(output_file, result, str)
    return result


def chordless_cycle_basis_edges(edges, output_file=None):
    """
    纯 Python 满秩无弦环基 —— 边集合版。

    通过 IntPairBijectiveCodec 编码与 MainController 求解，
    直接将环边反解回原始节点对，避免自环与混合类型排序异常。

    Args:
        edges: Iterable[Tuple[Any, Any]] 或 文件路径 (str)
        output_file: 可选，输出文件路径（每行一个环，u-v 空格分隔）

    Returns:
        List[FrozenSet[Tuple[Any, Any]]] — 满秩无弦环基，每个环为原始边集合
    """
    raw = _load_edges(edges)
    _, result = _run_encoded_pipeline(raw)
    if output_file:
        _write_cycles(output_file, result, lambda e: f"{e[0]}-{e[1]}")
    return result


def compress_chordless_cycle_basis(
    edges: Any,
    cycles: Iterable[Iterable[Any]],
    output_file: Optional[str] = None,
) -> List[Set[Any]]:
    """环基后处理压缩公开 API —— 顶点集合版。"""
    return BlackholeBasis._compress_core(edges, cycles, as_edges=False, output_file=output_file)


def compress_chordless_cycle_basis_edges(
    edges: Any,
    cycles: Iterable[Iterable[Any]],
    output_file: Optional[str] = None,
) -> List[FrozenSet[Tuple[Any, Any]]]:
    """环基后处理压缩公开 API —— 边集合版。"""
    return BlackholeBasis._compress_core(edges, cycles, as_edges=True, output_file=output_file)


# ==============================================================================
# 🚪 命令行入口
# ==============================================================================
if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] in ("-v", "--version"):
        print(f"blackhole-diffusion {__version__}")
        sys.exit(0)

    if len(sys.argv) < 2:
        print(f"blackhole-diffusion v{__version__}")
        print("用法: python blackhole_diffusion.py <input_file> [output_file]")
        print("示例: python blackhole_diffusion.py edge007.txt out.txt")
        sys.exit(1)

    input_file = sys.argv[1]
    output_file = sys.argv[2] if len(sys.argv) > 2 else "out.txt"

    t0 = time.perf_counter()
    basis = chordless_cycle_basis(input_file, output_file)
    elapsed = time.perf_counter() - t0

    print(f"✅ [v{__version__}] 完成: {len(basis)} 个无弦环, 最长环 {max(len(c) for c in basis) if basis else 0}, 耗时 {elapsed:.2f}s")

