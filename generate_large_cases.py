import sys
import io
import os
import shutil
import math
import random
from collections import deque
from typing import Any

# 注：部分生成拓扑（如 Circulant、高密/大尺度图）在运行 igraph.minimum_cycle_basis() 时耗时极慢，基准对比时建议跳过或按需抽测。

# ---------- UTF-8 输出保障 ----------
if isinstance(sys.stdout, io.TextIOWrapper):
    sys.stdout.reconfigure(encoding='utf-8')
if isinstance(sys.stderr, io.TextIOWrapper):
    sys.stderr.reconfigure(encoding='utf-8')

import networkx as nx

# ---------- 全局可复现种子 ----------
SEED = 20261209
random.seed(SEED)
NX_SEED = SEED


# ==================== 类型安全 helper ====================

def _to_int_nodes(G: Any, offset: int = 0) -> nx.Graph:
    """
    把任意 Graph（可能含 tuple/str 节点）重编号为 0+offset .. n-1+offset。
    统一替代 nx.convert_node_labels_to_integers，
    规避 Pylance 对 Graph[tuple, ...] → Graph[Hashable, ...] 的 variance 报错。
    """
    node_map: dict[Any, int] = {node: i + offset for i, node in enumerate(G.nodes())}
    H: nx.Graph = nx.Graph()
    H.add_nodes_from(node_map.values())
    for u, v in G.edges():
        H.add_edge(node_map[u], node_map[v])
    return H


def _is_prime(n: int) -> bool:
    """替代 nx.is_prime（networkx 无此函数）。"""
    if n < 2:
        return False
    if n < 4:
        return True
    if n % 2 == 0:
        return False
    i = 3
    while i * i <= n:
        if n % i == 0:
            return False
        i += 2
    return True


def save_graph(G: nx.Graph, filename: str) -> None:
    """以边列表形式保存图（清理自环，确保输出干净）"""
    G.remove_edges_from(nx.selfloop_edges(G))
    with open(filename, 'w', encoding='utf-8') as f:
        for u, v in G.edges():
            f.write(f'{u} {v}\n')
    print(f'已生成 {filename}，包含 {G.number_of_nodes()} 个节点和 {G.number_of_edges()} 条边。')


def clear_existing_edge_files(directory: str = 'edge') -> None:
    """安全删除并重建指定目录"""
    abs_path = os.path.abspath(directory)
    dangerous = {'/', 'C:\\', os.path.expanduser('~')}
    if abs_path in dangerous:
        raise ValueError(f'拒绝删除危险路径: {abs_path}')
    if os.path.exists(abs_path):
        shutil.rmtree(abs_path)
        print(f'已删除目录: {abs_path}')
    os.makedirs(abs_path, exist_ok=True)
    print(f'已重建目录: {abs_path}')


# ==================== 01 ~ 10：经典拓扑构件 ====================

def erdos_renyi_dense_cluster(target_edges: int, scale_factor: float = 4.0) -> nx.Graph:
    """01 & 02：高密团簇图（点数少，边极密，全 L3/L4，测试密集矩阵消元）"""
    N = max(int(math.sqrt(target_edges * scale_factor)), 5)
    max_possible = N * (N - 1) / 2
    p = min(target_edges / max_possible, 0.95) if max_possible > 0 else 0.0
    return nx.erdos_renyi_graph(N, p, seed=NX_SEED)


def barabasi_albert(target_edges: int, m: int) -> nx.Graph:
    """03 & 04：BA 无标度幂律网络"""
    N = max(target_edges // m, m + 1)
    return nx.barabasi_albert_graph(N, m, seed=NX_SEED)


def watts_strogatz(target_edges: int, k: int, p: float) -> nx.Graph:
    """05 & 06：WS 小世界网络"""
    N = max(target_edges * 2 // k, k + 1)
    k = max(2, k)
    if k % 2 != 0:
        k += 1
    N = max(N, k + 1)
    return nx.watts_strogatz_graph(N, k, p, seed=NX_SEED)


def grid_2d(target_edges: int) -> nx.Graph:
    """07：纯 2D 平面网格（全 L4）"""
    L = max(int(math.sqrt(target_edges / 2)), 3)
    return _to_int_nodes(nx.grid_2d_graph(L, L))


def grid_with_random_chords(target_edges: int, chord_ratio: float = 0.1) -> nx.Graph:
    """08：2D 网格 + 10% 随机远距弦"""
    G = grid_2d(target_edges)
    nodes = list(G.nodes())
    n_chord = int(target_edges * chord_ratio)
    added = 0
    max_tries = n_chord * 50
    tries = 0
    while added < n_chord and tries < max_tries:
        tries += 1
        u, v = random.choice(nodes), random.choice(nodes)
        if u != v and not G.has_edge(u, v):
            G.add_edge(u, v)
            added += 1
    return G


def grid_with_holes(target_edges: int, hole_ratio: float = 0.08, hole_size: int = 2) -> nx.Graph:
    """带真实方形孔洞的 2D 网格（围绕孔洞产生 L12 等空腔边界环）"""
    L = max(int(math.sqrt(target_edges / 2)), 8)
    G = nx.grid_2d_graph(L, L)  # 内部保持 tuple 节点操作
    centers = []
    removed_nodes: set[Any] = set()
    n_hole = max(int((L * L) * hole_ratio) // (hole_size * hole_size), 1)
    max_tries = n_hole * 100
    tries = 0
    while len(centers) < n_hole and tries < max_tries:
        tries += 1
        cr = random.randint(2, L - hole_size - 2)
        cc = random.randint(2, L - hole_size - 2)
        if any(abs(cr - pr) < hole_size + 2 and abs(cc - pc) < hole_size + 2
               for pr, pc in centers):
            continue
        centers.append((cr, cc))
        for i in range(hole_size):
            for j in range(hole_size):
                if (cr + i, cc + j) in G:
                    removed_nodes.add((cr + i, cc + j))
    G.remove_nodes_from(removed_nodes)
    if not nx.is_connected(G) and len(G) > 0:
        largest_cc = max(nx.connected_components(G), key=len)
        G = G.subgraph(largest_cc).copy()
    return _to_int_nodes(G)


def grid_holes_plus_long_strings(
    target_edges: int,
    hole_ratio: float = 0.06,
    chord_count: int | None = None,
    min_manhattan_frac: float = 0.6
) -> nx.Graph:
    """09：★ 带真孔网格 + 跨网格长弦对抗样本"""
    G = grid_with_holes(target_edges, hole_ratio=hole_ratio, hole_size=2)
    alive = list(G.nodes())
    if not alive:
        return G

    sample_size = min(30, len(alive))
    sample_nodes = random.sample(alive, sample_size)
    dist_maps: dict[int, dict[int, int]] = {}
    diam = 0
    for src in sample_nodes:
        d = {src: 0}
        q = deque([src])
        while q:
            u = q.popleft()
            for w in G[u]:
                if w not in d:
                    d[w] = d[u] + 1
                    q.append(w)
        dist_maps[src] = d
        diam = max(diam, max(d.values()))

    threshold = max(int(diam * min_manhattan_frac), 8)
    if chord_count is None:
        chord_count = max(int(target_edges * 0.015), 8)

    candidates = []
    for a, da in dist_maps.items():
        for b, db in da.items():
            if a < b and db >= threshold:
                candidates.append((a, b))
    random.shuffle(candidates)

    added = 0
    for a, b in candidates:
        if added >= chord_count:
            break
        if not G.has_edge(a, b):
            G.add_edge(a, b)
            added += 1
    return G


def random_regular(target_edges: int, d: int) -> nx.Graph:
    """10：随机 d-正则图"""
    N = max(target_edges * 2 // d, d + 1)
    if (N * d) % 2 != 0:
        N += 1
    return nx.random_regular_graph(d, N, seed=NX_SEED)


# ==================== 11 ~ 20：十大极限盲区对抗拓扑 ====================

def erdos_renyi_true_sparse(target_edges: int, avg_degree: float = 3.5) -> nx.Graph:
    """11：真正的高稀疏度 ER 随机图（平均度 3.5，环长宽分布于 L5~L16）"""
    N = max(int(target_edges * 2 / avg_degree), 10)
    max_possible = N * (N - 1) / 2
    p = min(target_edges / max_possible, 0.9)
    G = nx.erdos_renyi_graph(N, p, seed=NX_SEED)
    if not nx.is_connected(G) and len(G) > 0:
        largest_cc = max(nx.connected_components(G), key=len)
        G = G.subgraph(largest_cc).copy()
    return _to_int_nodes(G)


def torus_2d(target_edges: int) -> nx.Graph:
    """12：2D 甜甜圈环面网格（无边界全对称，局部全 L4 + 全局经纬超长环）"""
    L = max(int(math.sqrt(target_edges / 2)), 4)
    return _to_int_nodes(nx.grid_2d_graph(L, L, periodic=True))


def hypercube_sliced(target_edges: int) -> nx.Graph:
    """13：高维超立方体 Q_k（极致对称偶环怪兽，攻击等距剪枝与平局决断）"""
    k = 3
    while (k + 1) * (1 << k) <= target_edges * 1.3 and k < 14:
        k += 1
    G = _to_int_nodes(nx.hypercube_graph(k))
    nodes = list(G.nodes())
    mask = (1 << (k - 1)) - 1
    while G.number_of_edges() < target_edges and len(nodes) > 10:
        u = random.choice(nodes)
        v = u ^ mask
        if u != v and 0 <= v < len(nodes) and not G.has_edge(u, v):
            G.add_edge(u, v)
        else:
            u2, v2 = random.choice(nodes), random.choice(nodes)
            if u2 != v2 and not G.has_edge(u2, v2):
                G.add_edge(u2, v2)
    return G


def long_chain_high_girth(target_edges: int, subdivide_k: int = 4) -> nx.Graph:
    """14：大围长“意大利面条”长链图（零短环，最小环 L15~L40 起步）"""
    base_edges = max(target_edges // subdivide_k, 30)
    base_G = random_regular(base_edges, d=3)
    G = nx.Graph()
    next_node = base_G.number_of_nodes()
    for u, v in base_G.edges():
        steps = random.randint(max(2, subdivide_k - 1), subdivide_k + 1)
        prev = u
        for _ in range(steps - 1):
            G.add_edge(prev, next_node)
            prev = next_node
            next_node += 1
        G.add_edge(prev, v)
    return _to_int_nodes(G)


def multi_biconnected_molecular(target_edges: int) -> nx.Graph:
    """15：多双连通块 + 桥 + 挂件死胡同树枝（类分子/路网）"""
    G = nx.Graph()
    num_blocks = max(int(math.sqrt(target_edges) / 3), 4)
    edges_per_block = max(int(target_edges * 0.85 / num_blocks), 15)

    block_anchors: list[tuple[int, int]] = []
    curr_offset = 0
    for b in range(num_blocks):
        if b % 2 == 0:
            L = max(int(math.sqrt(edges_per_block / 1.5)), 3)
            sub = nx.hexagonal_lattice_graph(L, L)   # tuple 节点
        else:
            sub = watts_strogatz(edges_per_block, k=4, p=0.15)  # int 节点
        sub = _to_int_nodes(sub, offset=curr_offset)
        G.add_edges_from(sub.edges())
        nodes = list(sub.nodes())
        if nodes:
            block_anchors.append((nodes[0], nodes[-1]))
        curr_offset += len(nodes)

    for i in range(len(block_anchors) - 1):
        u = block_anchors[i][1]
        v = block_anchors[i + 1][0]
        bridge_mid = curr_offset
        curr_offset += 1
        G.add_edge(u, bridge_mid)
        G.add_edge(bridge_mid, v)

    main_nodes = list(G.nodes())
    n_branches = int(target_edges * 0.10)
    for _ in range(n_branches):
        root = random.choice(main_nodes)
        leaf = curr_offset
        curr_offset += 1
        G.add_edge(root, leaf)
        main_nodes.append(leaf)

    return _to_int_nodes(G)


def hub_wheel_star(target_edges: int, num_hubs: int = 4) -> nx.Graph:
    """16：超级枢纽星型轮图（几千个短环共享度数上千的超级中心点）"""
    base_G = grid_2d(int(target_edges * 0.7))
    G = base_G.copy()
    periphery_nodes = list(G.nodes())
    next_id = len(periphery_nodes)

    spoke_budget = max(target_edges - G.number_of_edges(), 20)
    spokes_per_hub = max(spoke_budget // num_hubs, 5)

    for _ in range(num_hubs):
        hub_node = next_id
        next_id += 1
        targets = random.sample(periphery_nodes, min(spokes_per_hub, len(periphery_nodes)))
        for t in targets:
            G.add_edge(hub_node, t)

    return _to_int_nodes(G)


def lattice_3d(target_edges: int) -> nx.Graph:
    """17：★ 3D 立方体空间晶格（海量等长线性相关 L4 冗余环）"""
    L = max(int(round((target_edges / 3.0) ** (1.0 / 3.0))), 3)
    return _to_int_nodes(nx.grid_graph(dim=(L, L, L)))


def barbell_community_bottleneck(target_edges: int, num_communities: int = 4) -> nx.Graph:
    """18：★ 多社区哑铃瓶颈图（99% 环 L3/L4 + 少数 L20~L45 跨社区巨环）"""
    G = nx.Graph()
    edges_per_comm = max(int(target_edges * 0.96 / num_communities), 20)
    comm_nodes: list[list[int]] = []
    curr_offset = 0

    for _ in range(num_communities):
        sub = erdos_renyi_dense_cluster(edges_per_comm, scale_factor=8.0)
        sub = _to_int_nodes(sub, offset=curr_offset)
        G.add_edges_from(sub.edges())
        nodes = list(sub.nodes())
        if len(nodes) >= 4:
            comm_nodes.append(nodes)
        curr_offset += len(nodes)

    for i in range(len(comm_nodes)):
        c1 = comm_nodes[i]
        c2 = comm_nodes[(i + 1) % len(comm_nodes)]
        for _corridor in range(2):
            u = random.choice(c1)
            v = random.choice(c2)
            chain_len = random.randint(6, 12)
            prev = u
            for _ in range(chain_len - 1):
                G.add_edge(prev, curr_offset)
                prev = curr_offset
                curr_offset += 1
            G.add_edge(prev, v)

    return _to_int_nodes(G)


def pure_bipartite_even_monster(target_edges: int, avg_deg: float = 5.0) -> nx.Graph:
    """19：★ 纯二分图 / 偶环怪兽（全图 100% 只有偶环）"""
    N_half = max(int(target_edges / avg_deg), 6)
    p = min(target_edges / (N_half * N_half), 0.9)
    G = nx.bipartite.random_graph(N_half, N_half, p, seed=NX_SEED)
    if not nx.is_connected(G) and len(G) > 0:
        largest_cc = max(nx.connected_components(G), key=len)
        G = G.subgraph(largest_cc).copy()
    return _to_int_nodes(G)


def mobius_twisted_ladder(target_edges: int) -> nx.Graph:
    """20：★ 莫比乌斯扭结长梯 + 级联书页图"""
    num_rails = 4
    L = max(target_edges // 7, 10)
    G = nx.Graph()

    for step in range(L):
        for r in range(num_rails - 1):
            u = step * num_rails + r
            v = step * num_rails + (r + 1)
            G.add_edge(u, v)
        if step < L - 1:
            for r in range(num_rails):
                u = step * num_rails + r
                v = (step + 1) * num_rails + r
                G.add_edge(u, v)

    for r in range(num_rails):
        u = (L - 1) * num_rails + r
        v = 0 * num_rails + (num_rails - 1 - r)
        G.add_edge(u, v)

    extra_budget = max(target_edges - G.number_of_edges(), 10)
    for _ in range(extra_budget):
        s1 = random.randint(0, L - 1)
        s2 = (s1 + random.randint(5, max(6, L // 4))) % L
        r1 = random.randint(0, num_rails - 1)
        r2 = random.randint(0, num_rails - 1)
        u, v = s1 * num_rails + r1, s2 * num_rails + r2
        if u != v and not G.has_edge(u, v):
            G.add_edge(u, v)

    return _to_int_nodes(G)


# ==================== 21 ~ 40：第二轮极限对抗 ====================

def _circulant(n: int, offsets: list[int]) -> nx.Graph:
    """构造 Circulant 图 C(n, offsets)，去重并处理无向对称"""
    G = nx.Graph()
    G.add_nodes_from(range(n))
    seen: set[tuple[int, int]] = set()
    for o in offsets:
        o_mod = o % n
        for i in range(n):
            j = (i + o_mod) % n
            if i == j:
                continue
            key = (min(i, j), max(i, j))
            if key not in seen:
                seen.add(key)
                G.add_edge(i, j)
    return _to_int_nodes(G)


def petersen_graph(_: int) -> nx.Graph:
    """21：Petersen（3-reg, girth 5, 全 L5, 10n）"""
    return _to_int_nodes(nx.petersen_graph())


def heawood_graph(_: int) -> nx.Graph:
    """22：Heawood（3-reg, girth 6, 全 L6, 14n）"""
    return _to_int_nodes(nx.heawood_graph())


def mobius_kantor(_: int) -> nx.Graph:
    """23：Möbius–Kantor（girth 6, 16n）"""
    return _to_int_nodes(nx.moebius_kantor_graph())


def dodecahedral(_: int) -> nx.Graph:
    """24：Dodecahedron（girth 5, 20n）"""
    return _to_int_nodes(nx.dodecahedral_graph())


def desargues(_: int) -> nx.Graph:
    """25：Desargues（girth 6, 20n）"""
    return _to_int_nodes(nx.desargues_graph())


def circulant_p1(target_edges: int) -> nx.Graph:
    """26：Circulant C(n, {1, 2, 5})"""
    n = max(target_edges, 20)
    return _circulant(n, [1, 2, 5])


def circulant_p2(target_edges: int) -> nx.Graph:
    """27：Circulant C(n, {1, 3, 7, 11})"""
    n = max(target_edges, 30)
    return _circulant(n, [1, 3, 7, 11])


def rooks_graph(target_edges: int) -> nx.Graph:
    """28：Rook's graph K_n □ K_n（强正则）"""
    n = 3
    while n * n * (n - 1) < target_edges:
        n += 1
    prod = nx.cartesian_product(nx.complete_graph(n), nx.complete_graph(n))
    return _to_int_nodes(prod)


def johnson_graph_like(target_edges: int) -> nx.Graph:
    """29：Johnson J(n,2) = K_n 的线图"""
    n = 5
    while n * (n - 1) * (n - 2) / 2 < target_edges:
        n += 1
    return _to_int_nodes(nx.line_graph(nx.complete_graph(n)))


def paley_like(target_edges: int) -> nx.Graph:
    """30：Paley（素数 p ≡ 1 mod 4）— 极强对称"""
    p = 5
    while p * (p - 1) / 2 < target_edges:
        p += 4
        while not _is_prime(p):
            p += 4
    try:
        G = nx.paley_graph(p)
        return _to_int_nodes(G)
    except Exception:
        G = nx.Graph()
        G.add_nodes_from(range(p))
        qr = {(i * i) % p for i in range(1, p)}
        for i in range(p):
            for d in qr:
                j = (i + d) % p
                if i != j:
                    G.add_edge(i, j)
        return _to_int_nodes(G)


def ring_ladder_chords(target_edges: int, chord_ratio: float = 0.35) -> nx.Graph:
    """31：环形梯子 + 35% 随机弦 — 5~8 环数量爆炸"""
    n = max(target_edges // 3, 5)
    G = _to_int_nodes(nx.circular_ladder_graph(n))
    nodes = list(G.nodes())
    extra = int(target_edges * chord_ratio)
    tries = extra * 20
    added = 0
    while added < extra and tries > 0:
        tries -= 1
        u, v = random.choice(nodes), random.choice(nodes)
        if u != v and not G.has_edge(u, v):
            G.add_edge(u, v)
            added += 1
    return G


def gen_petersen(target_edges: int) -> nx.Graph:
    """32：广义 Petersen GP(n, k)"""
    n = max(target_edges // 3, 5)
    k = max(2, n // 4)
    return _to_int_nodes(nx.generalized_petersen_graph(n, k))


def complete_bipartite_dense(target_edges: int) -> nx.Graph:
    """33：K_{a,b} 完全二部 — 偶环地狱 + 极端对称"""
    a = max(int(math.sqrt(target_edges * 0.5)), 3)
    b = max(int(target_edges / a), 3)
    while a * b < target_edges:
        b += 1
    return _to_int_nodes(nx.complete_bipartite_graph(a, b))


def mycielski_chain(target_edges: int) -> nx.Graph:
    """34：Mycielski 链 — 高色数但无 L3"""
    G: nx.Graph = nx.cycle_graph(5)
    G = nx.mycielskian(G)          # Grötzsch (11n)
    G = nx.mycielskian(G)          # 23n
    while G.number_of_edges() < target_edges and G.number_of_nodes() < 400:
        G = nx.mycielskian(G)
    return _to_int_nodes(G)


def cubic_random_girth(target_edges: int) -> nx.Graph:
    """35：随机 3-regular（girth 分布 L4~L8）"""
    N = max(target_edges * 2 // 3, 10)
    if (N * 3) % 2 != 0:
        N += 1
    G = nx.random_regular_graph(3, N, seed=NX_SEED)
    if not nx.is_connected(G):
        G = G.subgraph(max(nx.connected_components(G), key=len)).copy()
    return _to_int_nodes(G)


def k_tree_chain(target_edges: int, k: int = 4) -> nx.Graph:
    """36：k-tree（树宽 k）— 无弦环全为 L3"""
    G: nx.Graph = nx.complete_graph(k + 1)
    cliques: list[list[int]] = [list(range(k + 1))]
    curr = k + 1
    while G.number_of_edges() < target_edges:
        clique = random.choice(cliques)
        new_node = curr
        curr += 1
        for u in clique:
            G.add_edge(u, new_node)
        drop = random.randrange(len(clique))
        cliques.append(clique[:drop] + clique[drop + 1:] + [new_node])
    return _to_int_nodes(G)


def halin_like(target_edges: int) -> nx.Graph:
    """37：Halin 类 — 二叉树 + 外层环"""
    depth = max(int(math.log2(max(target_edges / 4, 8))), 3)
    G = _to_int_nodes(nx.balanced_tree(3, depth))
    leaves = [n for n in G.nodes() if G.degree(n) == 1]
    for i in range(len(leaves)):
        G.add_edge(leaves[i], leaves[(i + 1) % len(leaves)])
    return G


def planar_triangulation(target_edges: int) -> nx.Graph:
    """38：平面三角剖分（全 L3）"""
    L = max(int(math.sqrt(max(target_edges, 9) / 3)), 3)
    return _to_int_nodes(nx.triangular_lattice_graph(L, L))


def torus_3d(target_edges: int) -> nx.Graph:
    """39：3D 周期环面（高维无边界 + 隐藏超长环）"""
    L = max(int(round((max(target_edges, 27) / 3) ** (1 / 3))), 3)
    return _to_int_nodes(nx.grid_graph(dim=(L, L, L), periodic=True))


def girth6_regular(target_edges: int) -> nx.Graph:
    """40：均匀 6-girth 正则图（Heawood 拼接 + 桥）"""
    unit = _to_int_nodes(nx.heawood_graph())
    G = nx.Graph()
    curr = 0
    anchors: list[int] = []
    while G.number_of_edges() < target_edges * 0.9:
        sub = _to_int_nodes(unit, offset=curr)
        G.add_edges_from(sub.edges())
        anchors.append(curr)
        curr += len(sub)
    for i in range(len(anchors) - 1):
        mid = curr
        curr += 1
        G.add_edge(anchors[i], mid)
        G.add_edge(mid, anchors[i + 1])
    return _to_int_nodes(G)


# ==================== 终极配方表：40 种全境对抗拓扑 ====================

RECIPES = [
    # --- 01~10：经典拓扑基底 ---
    ("01_超密团簇(全L3)",            lambda e: erdos_renyi_dense_cluster(e, 4)),
    ("02_次密团簇(L3/L4)",           lambda e: erdos_renyi_dense_cluster(e, 10)),
    ("03_BA无标度(m=3)",             lambda e: barabasi_albert(e, 3)),
    ("04_BA无标度(m=5)",             lambda e: barabasi_albert(e, 5)),
    ("05_WS小世界(k=6,p=.1)",        lambda e: watts_strogatz(e, 6, 0.1)),
    ("06_WS小世界(k=10,p=.2)",       lambda e: watts_strogatz(e, 10, 0.2)),
    ("07_纯2D网格(全L4)",            lambda e: grid_2d(e)),
    ("08_网格+10%随机长弦",          lambda e: grid_with_random_chords(e, 0.1)),
    ("09_★带真孔网格+长弦对抗",       lambda e: grid_holes_plus_long_strings(e)),
    ("10_随机正则(d=4)",             lambda e: random_regular(e, 4)),

    # --- 11~20：十大极限盲区对抗拓扑 ---
    ("11_★真稀疏ER(avg_d=3.5)",       lambda e: erdos_renyi_true_sparse(e, 3.5)),
    ("12_★2D甜甜圈环面(Torus)",       lambda e: torus_2d(e)),
    ("13_★高维超立方体(Q_k)",         lambda e: hypercube_sliced(e)),
    ("14_★大围长长链(L15~L40)",       lambda e: long_chain_high_girth(e, subdivide_k=4)),
    ("15_★多双连通分子+树枝",         lambda e: multi_biconnected_molecular(e)),
    ("16_★超级Hub星型轮图",           lambda e: hub_wheel_star(e, num_hubs=4)),
    ("17_★3D立方体空间晶格",          lambda e: lattice_3d(e)),
    ("18_★多社区哑铃+窄瓶颈大环",     lambda e: barbell_community_bottleneck(e, 4)),
    ("19_★纯二分图(100%偶环怪兽)",    lambda e: pure_bipartite_even_monster(e, 5.0)),
    ("20_★莫比乌斯扭结长梯(级联XOR)", lambda e: mobius_twisted_ladder(e)),

    # --- 21~40：第二轮极限对抗 ---
    ("21_★Petersen(全L5对称)",        lambda e: petersen_graph(e)),
    ("22_★Heawood(全L6对称)",         lambda e: heawood_graph(e)),
    ("23_★Möbius-Kantor(girth6)",     lambda e: mobius_kantor(e)),
    ("24_★Dodecahedron(girth5)",      lambda e: dodecahedral(e)),
    ("25_★Desargues(girth6)",         lambda e: desargues(e)),
    ("26_★Circulant{1,2,5}",          lambda e: circulant_p1(e)),
    ("27_★Circulant{1,3,7,11}",       lambda e: circulant_p2(e)),
    ("28_★Rook's图(强正则)",          lambda e: rooks_graph(e)),
    ("29_★Johnson J(n,2)",            lambda e: johnson_graph_like(e)),
    ("30_★Paley图(极对称)",           lambda e: paley_like(e)),
    ("31_★环形梯子+35%弦(环爆)",       lambda e: ring_ladder_chords(e, 0.35)),
    ("32_★广义Petersen",              lambda e: gen_petersen(e)),
    ("33_★完全二部K_{a,b}",            lambda e: complete_bipartite_dense(e)),
    ("34_★Mycielski(高色无L3)",        lambda e: mycielski_chain(e)),
    ("35_★随机3-regular",             lambda e: cubic_random_girth(e)),
    ("36_★k-tree(树宽4,无长环)",        lambda e: k_tree_chain(e, k=4)),
    ("37_★Halin类(树+外环)",           lambda e: halin_like(e)),
    ("38_★平面三角剖分(全L3)",          lambda e: planar_triangulation(e)),
    ("39_★3D周期环面(高维)",           lambda e: torus_3d(e)),
    ("40_★girth6拼接+桥",             lambda e: girth6_regular(e)),
]


def generate_group(target_edges: int, start_idx: int, output_dir: str = 'edge_large') -> None:
    for j, (name, fn) in enumerate(RECIPES):
        idx = start_idx + j
        try:
            G = fn(target_edges)
            save_graph(G, os.path.join(output_dir, f'edge{idx:03d}.txt'))
            print(f'  edge{idx:03d} [{name}] -> {G.number_of_nodes()}n/{G.number_of_edges()}e')
        except Exception as ex:
            print(f'  edge{idx:03d} [{name}] 生成失败: {ex}')


# ==================== 主入口 ====================

if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description='生成 40 种全境对抗拓扑测试集')
    parser.add_argument('--output-dir', default='edge_large', help='输出目录（默认 edge_large，避免覆盖现有 edge/）')
    parser.add_argument('--force', action='store_true', help='若输出目录已存在，允许清空并重建')
    args = parser.parse_args()

    script_dir = os.path.dirname(os.path.abspath(__file__))
    os.chdir(script_dir)
    out_dir = args.output_dir
    if os.path.exists(out_dir):
        if not args.force:
            raise SystemExit(f"目录 {out_dir!r} 已存在；为防误删现有数据，请使用新目录或显式传入 --force")
        clear_existing_edge_files(out_dir)
    else:
        os.makedirs(out_dir, exist_ok=True)

    num_recipes = len(RECIPES)  # 40 种
    num_recipes_num: int = 5     # 生成 5 个梯度 → 共 200 张图
    for i in range(num_recipes_num):
        group = i + 1
        target_edges = group * (1000 * (i + 1))  # 1k / 4k / 9k / 16k / 25k
        start_idx = (group - 1) * num_recipes + 1
        end_idx = group * num_recipes
        print(f"\n正在生成第 {group} 梯度：约 {target_edges:,} 条边的 {num_recipes} 种全境图数据 ({start_idx:03d}-{end_idx:03d})...")
        generate_group(target_edges, start_idx, output_dir=out_dir)

    print(f"\n✅ {num_recipes} 种全境拓扑（共 {num_recipes * num_recipes_num} 个测试文件）全部生成完毕！")