"""Pancake sorting lab.

Mo phong bai bao "A Four-Thirds Upper Bound for Pancake Sorting"
(Qin, Sun, Wang, arXiv:2612.29200, 17/12/2026): moi chong n pancake
sap duoc bang (4/3+o(1))n lan lat tien to, cai thien 18/11 (Chitturi
et al.) va 8/5 (Amano). Chung minh meet-in-the-middle: giu 1 cap ke
moi 3 pancake tu moi phia (tong 2 cap/3 phan tu), con ~4n/3 cap phai
giai quyet, chi phi phu o(n).

O quy mo do choi ta cai:
- oracle BFS toan bo S_n (n <= 9) cho khoang cach lat chinh xac va
  duong kinh f(n) cua pancake graph;
- cac thuat toan kinh dien: naive dua max xuong day (<= 2n), greedy
  tao adjacency (cap ke dung), greedy giam potential kieu Chitturi
  (18s+24b)/11 va trong so Amano (16/10 singleton, 21/10 run dai),
  beam search theo gap heuristic, A* chinh xac voi gap heuristic;
- ban do choi meet-in-the-middle dung cau truc chung minh: chon tap
  cap giu F tu P va E tu Q (triple xyz giu yz, ghep x voi ke tiep
  trong P), dem so duong di h, chi phi can n+h, va toi uu hoa chong
  trung gian M (thu tu + huong cac duong) bang khoang cach BFS;
- ho can duoi Heydari-Sudborough (1,7,5,3,6,4,2) lap tren cac khoang
  gia tri lien tiep (can 15n/14 lat);
- bien the burnt pancake (co dau) va lat bi gioi han k < n.

Quy uoc: chong viet trai sang phai, pancake tren cung o dau; lat k
(2 <= k <= n) dao nguoc k phan tu dau. Cap ke "dung" (adjacency) la
hai gia tri lien tiep nhau theo tri tuyet doi, ke ca cap (n, n+1)
voi sentinel duoi day chong.
"""

from __future__ import annotations

import heapq
import itertools
import random
from collections import deque
from fractions import Fraction


# ---------------------------------------------------------------- flips

def flip(p, k):
    """Dao nguoc k phan tu dau (2 <= k <= n). Tra tuple moi."""
    return p[:k][::-1] + p[k:]


def apply_flips(p, flips):
    for k in flips:
        p = flip(p, k)
    return p


def is_sorted(p):
    return all(p[i] < p[i + 1] for i in range(len(p) - 1))


def adjacencies(p):
    """So cap ke dung, tinh ca sentinel n+1 duoi day."""
    n = len(p)
    c = sum(1 for i in range(n - 1) if abs(p[i] - p[i + 1]) == 1)
    if p and p[-1] == n:
        c += 1
    return c


def gaps(p):
    """Gap heuristic: n - adjacencies. Moi lat tang adjacency toi da 1
    (lat k<n doi dung mot cap ke; lat n khong doi cap nao), nen gaps
    la can duoi admissible cho khoang cach lat."""
    return len(p) - adjacencies(p)


def runs(p):
    """Cac run cuc dai cua gia tri lien tiep (tang hoac giam), cho
    phep 1 va n cung mot run theo nghia vong (Gates-Papadimitriou).

    Tra ve (s, b): s = so singleton run, b = so run dai >= 2.
    """
    n = len(p)
    if n == 0:
        return (0, 0)
    # canh ke dung giua i va i+1 (vong: gia tri lien tiep modulo n)
    def linked(a, b):
        return abs(a - b) == 1 or {a, b} == {1, n}
    sizes = []
    cur = 1
    for i in range(n - 1):
        if linked(p[i], p[i + 1]):
            cur += 1
        else:
            sizes.append(cur)
            cur = 1
    sizes.append(cur)
    # noi vong: run dau va run cuoi co the la mot neu canh vong dung
    # (chi khi ca hai dau la 1/n o hai phia) -- kiem tra truc tiep
    if len(sizes) > 1 and linked(p[-1], p[0]) and {p[-1], p[0]} == {1, n}:
        sizes[0] += sizes[-1]
        sizes.pop()
    s = sum(1 for x in sizes if x == 1)
    b = sum(1 for x in sizes if x >= 2)
    return (s, b)


def potential_chitturi(p):
    s, b = runs(p)
    return Fraction(18 * s + 24 * b, 11)


def potential_amano(p):
    s, b = runs(p)
    return Fraction(16 * s + 21 * b, 10)


# ---------------------------------------------------------------- oracle

_BFS_CACHE = {}


def bfs_distances(n):
    """Khoang cach lat chinh xac tu moi hoan vi toi da sap xep.

    BFS tu identity tren pancake graph (do thi vo huong). n <= 9
    (362880 trang thai) chay vai giay; cache theo n.
    """
    if n in _BFS_CACHE:
        return _BFS_CACHE[n]
    start = tuple(range(1, n + 1))
    dist = {start: 0}
    frontier = [start]
    d = 0
    while frontier:
        d += 1
        nxt = []
        for p in frontier:
            for k in range(2, n + 1):
                q = flip(p, k)
                if q not in dist:
                    dist[q] = d
                    nxt.append(q)
        frontier = nxt
    _BFS_CACHE[n] = dist
    return dist


def diameter(n):
    return max(bfs_distances(n).values())


def exact_distance(p):
    """Khoang cach chinh xac bang BFS (n <= 9)."""
    return bfs_distances(len(p))[tuple(p)]


def distance_between(p, q):
    """d(P,Q): relabel Q thanh identity roi tra BFS."""
    pos = {v: i + 1 for i, v in enumerate(q)}
    relabeled = tuple(pos[v] for v in p)
    return exact_distance(relabeled)


# ---------------------------------------------------------------- algorithms

def naive_max(p):
    """Dua pancake lon nhat chua sap len tren roi lat xuong day. <= 2n-3."""
    p = list(p)
    flips = []
    for size in range(len(p), 1, -1):
        idx = p.index(size)
        if idx == size - 1:
            continue
        if idx != 0:
            flips.append(idx + 1)
            p = list(flip(tuple(p), idx + 1))
        flips.append(size)
        p = list(flip(tuple(p), size))
    return flips


def _greedy(p, score, tie="small_k", max_steps=None):
    """Greedy steepest descent theo score (nho hon tot hon).

    Moi buoc chon lat giam score nhieu nhat; neu khong lat nao giam
    duoc thi lat toan bo (k=n) de doi dau chong -- neu van ket thi
    ket thuc bang naive_max tren chong hien tai (van dung, chi la
    khong con "thuan greedy"). Tra (flips, so buoc fallback naive).
    """
    p = tuple(p)
    n = len(p)
    flips = []
    if max_steps is None:
        max_steps = 4 * n + 10
    stuck = 0
    while not is_sorted(p) and len(flips) < max_steps:
        cur = score(p)
        best = None
        for k in range(2, n + 1):
            q = flip(p, k)
            s = score(q)
            if s < cur:
                key = (s, k if tie == "small_k" else -k)
                if best is None or key < best[0]:
                    best = (key, k, q)
        if best is not None:
            flips.append(best[1])
            p = best[2]
            stuck = 0
        else:
            # khong lat nao cai thien: lat toan bo de thu lai
            flips.append(n)
            p = flip(p, n)
            stuck += 1
            if stuck >= 2:
                rest = naive_max(p)
                flips.extend(rest)
                return flips, len(rest)
    if not is_sorted(p):
        rest = naive_max(p)
        flips.extend(rest)
        return flips, len(rest)
    return flips, 0


def adjacency_delta(p, k):
    """Thay doi so adjacency khi lat k: chi cap ke o vet cat thay doi
    (lat k<n: {a_k,a_{k+1}} -> {a_1,a_{k+1}}; lat n: cap sentinel)."""
    n = len(p)
    if k < n:
        before = 1 if abs(p[k - 1] - p[k]) == 1 else 0
        after = 1 if abs(p[0] - p[k]) == 1 else 0
        return after - before
    before = 1 if p[-1] == n else 0
    after = 1 if p[0] == n else 0
    return after - before


def greedy_gap(p, tie="small_k"):
    """Greedy tao adjacency: moi buoc chon lat tang adjacency nhieu
    nhat (delta chi -1/0/+1 nen day la chon lat tao cap dung ma
    khong pha cap dung). Ket thi lat toan bo, ket hai lan thi
    ket thuc bang naive_max. Tra (flips, so buoc fallback)."""
    p = tuple(p)
    n = len(p)
    flips = []
    stuck = 0
    while not is_sorted(p) and len(flips) < 4 * n + 10:
        best_k, best_d = None, 0
        ks = range(2, n + 1) if tie == "small_k" else range(n, 1, -1)
        for k in ks:
            d = adjacency_delta(p, k)
            if d > best_d:
                best_d, best_k = d, k
        if best_k is not None:
            flips.append(best_k)
            p = flip(p, best_k)
            stuck = 0
        else:
            flips.append(n)
            p = flip(p, n)
            stuck += 1
            if stuck >= 2:
                rest = naive_max(p)
                flips.extend(rest)
                return flips, len(rest)
    if not is_sorted(p):
        rest = naive_max(p)
        flips.extend(rest)
        return flips, len(rest)
    return flips, 0


def greedy_potential(p, which="chitturi", tie="small_k"):
    score = potential_chitturi if which == "chitturi" else potential_amano
    return _greedy(p, score, tie=tie)


def beam_search(p, width=64):
    """Beam search theo gaps (tang dan O(1) moi lat nho
    adjacency_delta; trang thai dang bytes khi n <= 255).
    Tra (flips, so trang thai mo rong)."""
    p = tuple(p)
    n = len(p)
    if is_sorted(p):
        return [], 0
    start = bytes(p) if n <= 255 else p
    goal = bytes(range(1, n + 1)) if n <= 255 else tuple(range(1, n + 1))
    beam = [(start, gaps(p), ())]
    seen = {start}
    expanded = 0
    for _depth in range(4 * n + 10):
        cand = []
        for perm, g, fl in beam:
            expanded += 1
            for k in range(2, n + 1):
                q = perm[:k][::-1] + perm[k:]
                if q == goal:
                    return list(fl) + [k], expanded
                if q not in seen:
                    cand.append((g - adjacency_delta(perm, k), q, fl + (k,)))
        if not cand:
            break
        cand.sort(key=lambda t: t[0])
        beam = []
        for g, q, fl in cand:
            if q not in seen:
                seen.add(q)
                beam.append((q, g, fl))
                if len(beam) >= width:
                    break
    perm, _g, fl = beam[0]
    return list(fl) + naive_max(tuple(perm)), expanded


def astar(p, node_cap=2_000_000):
    """A* chinh xac voi gap heuristic. Tra (flips, so nut mo rong)
    hoac (None, nut) neu vuot node_cap."""
    p = tuple(p)
    n = len(p)
    goal = tuple(range(1, n + 1))
    if p == goal:
        return [], 0
    open_heap = [(gaps(p), 0, p)]
    came = {p: None}
    gscore = {p: 0}
    expanded = 0
    while open_heap:
        _f, g, perm = heapq.heappop(open_heap)
        if g > gscore.get(perm, 1 << 60):
            continue
        expanded += 1
        if expanded > node_cap:
            return None, expanded
        if perm == goal:
            flips = []
            node = perm
            while came[node] is not None:
                prev, k = came[node]
                flips.append(k)
                node = prev
            return flips[::-1], expanded
        for k in range(2, n + 1):
            q = flip(perm, k)
            ng = g + 1
            if ng < gscore.get(q, 1 << 60):
                gscore[q] = ng
                came[q] = (perm, k)
                heapq.heappush(open_heap, (ng + gaps(q), ng, q))
    return None, expanded


# ---------------------------------------------------------------- meet-in-the-middle toy

def triple_keep_sets(P, Q, offset=0, keep="yz", partner="succ"):
    """Cau truc giu cap cua bai bao.

    Viet Q thanh triple xyz (theo offset), giu cap yz (hoac xy) tu Q
    thanh tap E; ghep x voi ke tiep (succ) hoac ke truoc (pred) cua
    no trong P thanh tap F (neu co va khong trung cap da giu).
    Tra (F, E): hai tap cap khong thu tu {a, b}.
    """
    n = len(P)
    pos_in_P = {v: i for i, v in enumerate(P)}
    E = set()
    xs = []
    order = list(Q[offset:]) + list(Q[:offset])
    for i in range(0, n - 2, 3):
        x, y, z = order[i], order[i + 1], order[i + 2]
        xs.append(x)
        E.add(frozenset((y, z)) if keep == "yz" else frozenset((x, y)))
    F = set()
    for x in xs:
        i = pos_in_P[x]
        j = i + 1 if partner == "succ" else i - 1
        if 0 <= j < n:
            pair = frozenset((x, P[j]))
            if pair not in E:
                F.add(pair)
    return F, E


def kept_paths(n, F, E):
    """Hop F union E thanh cac duong di (path) tren {1..n}.

    Tra danh sach cac duong, moi duong la list theo thu tu. Neu hop
    chua chu trinh thi tra None (bai bao chon cap de tranh dieu nay;
    o do choi ta dem tan suat xay ra).
    """
    adj = {v: [] for v in range(1, n + 1)}
    for pair in F | E:
        a, b = tuple(pair)
        adj[a].append(b)
        adj[b].append(a)
    if any(len(adj[v]) > 2 for v in adj):
        return None
    seen = set()
    paths = []
    for v in range(1, n + 1):
        if v in seen:
            continue
        if len(adj[v]) == 2:
            continue  # xu ly tu dau mut; neu toan chu trinh se sot
        # di tu dau mut
        path = [v]
        seen.add(v)
        prev, cur = None, v
        while True:
            nxts = [w for w in adj[cur] if w != prev]
            if not nxts:
                break
            prev, cur = cur, nxts[0]
            if cur in seen:
                return None
            path.append(cur)
            seen.add(cur)
        paths.append(path)
    if len(seen) < n:
        return None  # con chu trinh tach roi
    return paths


def meet_middle_cost(P, Q, offset=0, keep="yz", partner="succ",
                     optimize_order=True, rng=None):
    """Chi phi meet-in-the-middle do choi.

    Dung cac duong tu F union E, chong trung gian M la mot cach xep
    cac duong (thu tu + huong). Chi phi = d(P,M) + d(M,Q) bang BFS
    chinh xac (n <= 9). Neu optimize_order thi thu moi thu tu/huong
    (h nho); nguoc lai dung thu tu duong nhu liet ke, huong goc.
    Tra dict: h, bound n+h, cost, direct d(P,Q), n_paths...
    hoac None neu F union E chua chu trinh/bac > 2.
    """
    n = len(P)
    F, E = triple_keep_sets(P, Q, offset, keep, partner)
    paths = kept_paths(n, F, E)
    if paths is None:
        return None
    h = len(paths)
    direct = distance_between(P, Q)
    if optimize_order:
        best = None
        for perm in itertools.permutations(paths):
            for signs in itertools.product([0, 1], repeat=h):
                M = []
                for path, s in zip(perm, signs):
                    M.extend(path[::-1] if s else path)
                M = tuple(M)
                cost = distance_between(P, M) + distance_between(M, Q)
                if best is None or cost < best:
                    best = cost
        cost = best
    else:
        M = tuple(v for path in paths for v in path)
        cost = distance_between(P, M) + distance_between(M, Q)
    return {
        "h": h,
        "bound": n + h,
        "cost": cost,
        "direct": direct,
        "kept_F": len(F),
        "kept_E": len(E),
    }


# ---------------------------------------------------------------- families

HS_PATTERN = (1, 7, 5, 3, 6, 4, 2)


def hs_family(blocks):
    """Ho can duoi Heydari-Sudborough: mau (1,7,5,3,6,4,2) lap tren
    cac khoang gia tri lien tiep. n = 7*blocks; can >= 15n/14 lat
    khi 14 | n (blocks chan)."""
    out = []
    for b in range(blocks):
        out.extend(v + 7 * b for v in HS_PATTERN)
    return tuple(out)


def random_perm(n, rng):
    p = list(range(1, n + 1))
    rng.shuffle(p)
    return tuple(p)


# ---------------------------------------------------------------- burnt pancake

def burnt_flip(p, k):
    """Lat co dau: dao nguoc k phan tu dau va doi dau tung phan tu."""
    return tuple(-x for x in p[:k][::-1]) + p[k:]


def burnt_bfs(n):
    """Khoang cach burnt pancake chinh xac, n <= 7 (2^n * n! trang thai)."""
    start = tuple(range(1, n + 1))
    dist = {start: 0}
    frontier = [start]
    d = 0
    while frontier:
        d += 1
        nxt = []
        for p in frontier:
            for k in range(1, n + 1):
                q = burnt_flip(p, k)
                if q not in dist:
                    dist[q] = d
                    nxt.append(q)
        frontier = nxt
    return dist


def restricted_bfs(n, max_k):
    """BFS chi cho lat k <= max_k (khong lat toan bo neu max_k < n).
    Tra dict khoang cach (co the khong phu het S_n)."""
    start = tuple(range(1, n + 1))
    dist = {start: 0}
    frontier = [start]
    d = 0
    while frontier:
        d += 1
        nxt = []
        for p in frontier:
            for k in range(2, max_k + 1):
                q = flip(p, k)
                if q not in dist:
                    dist[q] = d
                    nxt.append(q)
        frontier = nxt
    return dist
