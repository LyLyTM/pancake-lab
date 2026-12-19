"""Benchmark pancake-lab: 15 bang doi chieu moc bai bao
(4/3 vs 18/11 vs 8/5 vs 5/3 vs 2; can duoi 15/14, 13/12).

Chay: python3 benchmarks/bench_pancake.py
"""

import math
import random
import statistics
import sys
import time
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pancake_lab import core as C

rng = random.Random(20261219)


def mean(xs):
    return statistics.mean(xs)


def table(title):
    print(f"\n## {title}")


def main():
    t0 = time.time()

    table("1. Duong kinh f(n) chinh xac (BFS) vs cac he so can tren")
    print("n  f(n)  f/n   4n/3  8n/5  18n/11  5n/3  2n")
    for n in range(1, 10):
        f = C.diameter(n)
        print(f"{n}  {f:4d}  {f/n:.3f}  {4*n/3:5.2f} {8*n/5:5.2f} "
              f"{18*n/11:6.2f} {5*n/3:5.2f} {2*n:3d}")

    table("2. Phan phoi khoang cach lat (toan bo S_n)")
    print("n  mean  median  max  ti le o duong kinh  mean/n")
    for n in range(4, 10):
        d = list(C.bfs_distances(n).values())
        print(f"{n}  {mean(d):.3f}  {statistics.median(d):.0f}      "
              f"{max(d)}    {d.count(max(d))/len(d):.4f}            "
              f"{mean(d)/n:.3f}")

    table("3. Ti so so voi toi uu chinh xac, n=8, 300 hoan vi ngau nhien")
    dist8 = C.bfs_distances(8)
    methods = [
        ("naive_max", lambda p: len(C.naive_max(p))),
        ("greedy_gap", lambda p: len(C.greedy_gap(p)[0])),
        ("greedy_chitturi", lambda p: len(C.greedy_potential(p, "chitturi")[0])),
        ("greedy_amano", lambda p: len(C.greedy_potential(p, "amano")[0])),
        ("beam8", lambda p: len(C.beam_search(p, 8)[0])),
        ("beam64", lambda p: len(C.beam_search(p, 64)[0])),
    ]
    samples = [C.random_perm(8, rng) for _ in range(300)]
    print("method          mean flips  mean ratio  worst ratio  optimal %")
    for name, fn in methods:
        vals = [fn(p) for p in samples]
        ratios = [v / dist8[p] for v, p in zip(vals, samples) if dist8[p] > 0]
        opt = mean([1 if v == dist8[p] else 0 for v, p in zip(vals, samples)])
        print(f"{name:15s} {mean(vals):8.2f}    {mean(ratios):8.3f}    "
              f"{max(ratios):8.3f}    {opt:.3f}")
    print(f"{'exact':15s} {mean([dist8[p] for p in samples]):8.2f}")

    table("4. Mo rong n lon: flips/n trung binh (ngau nhien)")
    print("n   naive  greedy_gap  chitturi  beam16   (so mau)")
    for n, trials in [(30, 40), (60, 25), (90, 12)]:
        rows = {k: [] for k in ("naive", "greedy", "chit", "beam")}
        for _ in range(trials):
            p = C.random_perm(n, rng)
            rows["naive"].append(len(C.naive_max(p)) / n)
            rows["greedy"].append(len(C.greedy_gap(p)[0]) / n)
            if n <= 60:
                rows["chit"].append(
                    len(C.greedy_potential(p, "chitturi")[0]) / n)
            rows["beam"].append(len(C.beam_search(p, 16)[0]) / n)
        chit = f"{mean(rows['chit']):.3f}" if rows["chit"] else "  -  "
        print(f"{n:3d}  {mean(rows['naive']):.3f}   {mean(rows['greedy']):.3f}     "
              f"{chit}    {mean(rows['beam']):.3f}   ({trials})")

    table("5. Beam width: flips vs trang thai mo rong, n=40, 20 mau")
    print("width  mean flips  flips/n  mean expanded")
    base = [C.random_perm(40, rng) for _ in range(20)]
    for w in (1, 4, 16, 64, 256):
        res = [C.beam_search(p, w) for p in base]
        print(f"{w:5d}  {mean([len(r[0]) for r in res]):8.2f}    "
              f"{mean([len(r[0]) for r in res])/40:.3f}    "
              f"{mean([r[1] for r in res]):10.0f}")

    table("6. Greedy adjacency thuan: pha hoa va ti le ket (fallback naive)")
    print("tie       n=30 mean flips  fallback %   n=60 mean flips  fallback %")
    for tie in ("small_k", "large_k"):
        out = []
        for n in (30, 60):
            vals, fb = [], 0
            for _ in range(60):
                p = C.random_perm(n, rng)
                fl, f = C.greedy_gap(p, tie)
                vals.append(len(fl))
                fb += f > 0
            out.append((mean(vals), fb / 60))
        print(f"{tie:9s} {out[0][0]:10.1f}      {out[0][1]:.2f}        "
              f"{out[1][0]:10.1f}      {out[1][1]:.2f}")

    table("7. Greedy potential steepest-descent: ket va muc giam potential")
    print("potential  n=30 flips  flips/n  fallback %  giam TB/lat (phan greedy)")
    for which in ("chitturi", "amano"):
        vals, fb, drops = [], 0, []
        for _ in range(60):
            p = C.random_perm(30, rng)
            fl, f = C.greedy_potential(p, which)
            vals.append(len(fl))
            fb += f > 0
            score = (C.potential_chitturi if which == "chitturi"
                     else C.potential_amano)
            q = p
            for k in fl[:len(fl) - f]:
                drops.append(float(score(q) - score(C.flip(q, k))))
                q = C.flip(q, k)
        print(f"{which:10s} {mean(vals):8.1f}    {mean(vals)/30:.3f}    "
              f"{fb/60:.2f}        {mean(drops):.3f}")

    table("8. Ho can duoi Heydari-Sudborough (1,7,5,3,6,4,2) lap khoang")
    print("blocks  n   15n/14  naive  chitturi  beam64  beam64/n")
    for blocks in (1, 2, 4, 8):
        p = C.hs_family(blocks)
        n = len(p)
        beam = len(C.beam_search(p, 64)[0])
        exact = C.exact_distance(p) if n <= 9 else None
        print(f"{blocks:6d}  {n:3d}  {15*n/14:6.2f}  {len(C.naive_max(p)):5d}  "
              f"{len(C.greedy_potential(p, 'chitturi')[0]):8d}  {beam:6d}  "
              f"{beam/n:.3f}" + (f"  exact={exact}" if exact else ""))

    table("9. Meet-in-the-middle do choi (giu yz + x-successor, toi uu thu tu M)")
    print("n  mau dung duoc  h TB  can n+h  cost TB  direct TB  overhead  cost<=can %")
    for n in (6, 7, 8, 9):
        res = []
        trials = 60
        for _ in range(trials):
            r = C.meet_middle_cost(C.random_perm(n, rng),
                                   tuple(range(1, n + 1)))
            if r:
                res.append(r)
        print(f"{n}  {len(res)}/{trials}          {mean([r['h'] for r in res]):.2f}  "
              f"{mean([r['bound'] for r in res]):6.2f}  "
              f"{mean([r['cost'] for r in res]):6.2f}   "
              f"{mean([r['direct'] for r in res]):6.2f}    "
              f"{mean([r['cost']-r['direct'] for r in res]):+.2f}     "
              f"{mean([1 if r['cost'] <= r['bound'] else 0 for r in res]):.2f}")

    table("10. Meet-in-the-middle: tu do chon (offset x keep x partner = 12 bien the)")
    print("n  overhead ban goc  overhead best-of-12  overhead thu tu co dinh  ti le best=0")
    for n in (8, 9):
        base_ov, best_ov, fixed_ov = [], [], []
        for _ in range(40):
            p = C.random_perm(n, rng)
            Q = tuple(range(1, n + 1))
            r = C.meet_middle_cost(p, Q)
            r0 = C.meet_middle_cost(p, Q, optimize_order=False)
            if r:
                base_ov.append(r["cost"] - r["direct"])
            if r0:
                fixed_ov.append(r0["cost"] - r0["direct"])
            cands = []
            for off in range(3):
                for keep in ("yz", "xy"):
                    for partner in ("succ", "pred"):
                        rr = C.meet_middle_cost(p, Q, offset=off, keep=keep,
                                                partner=partner)
                        if rr:
                            cands.append(rr["cost"] - rr["direct"])
            if cands:
                best_ov.append(min(cands))
        print(f"{n}  {mean(base_ov):+.2f}            {mean(best_ov):+.2f}              "
              f"{mean(fixed_ov):+.2f}                 "
              f"{mean([1 if x == 0 else 0 for x in best_ov]):.2f}")

    table("11. Kinh te adjacency tren duong toi uu (n=8, 300 mau)")
    deltas = Counter()
    chains = []
    for _ in range(300):
        p = C.random_perm(8, rng)
        path = [p]
        while dist8[p] > 0:
            for k in range(2, 9):
                q = C.flip(p, k)
                if dist8[q] == dist8[p] - 1:
                    deltas[C.adjacency_delta(p, k)] += 1
                    path.append(q)
                    p = q
                    break
        run = 0
        for a, b in zip(path, path[1:]):
            k = next(k for k in range(2, 9) if C.flip(a, k) == b)
            if C.adjacency_delta(a, k) == 1:
                run += 1
            else:
                if run:
                    chains.append(run)
                run = 0
        if run:
            chains.append(run)
    total = sum(deltas.values())
    print("delta adjacency moi lat toi uu:",
          {d: round(deltas[d] / total, 3) for d in (-1, 0, 1)})
    print(f"chuoi lat tao adjacency lien tiep: mean {mean(chains):.2f}, "
          f"max {max(chains)}, phan phoi {dict(sorted(Counter(chains).items()))}")

    table("12. Gap heuristic va A*: sai so heuristic (toan bo S_8) + nut mo rong")
    err = [dist8[p] - C.gaps(p) for p in dist8]
    print(f"sai so d-gaps: mean {mean(err):.3f}, max {max(err)}, "
          f"chinh xac {mean([1 if e == 0 else 0 for e in err]):.3f}")
    print("n   mean dist (A*)  median nodes  max nodes  (10 mau)")
    for n in (9, 11, 13, 15):
        ds, ns = [], []
        for _ in range(10):
            fl, nodes = C.astar(C.random_perm(n, rng))
            ds.append(len(fl))
            ns.append(nodes)
        print(f"{n:3d}  {mean(ds):8.2f}       {statistics.median(ns):8.0f}     "
              f"{max(ns):8d}")

    table("13. Hill-climbing doi khang n=24 (1500 buoc doi cho, giu neu khong te hon)")
    for name, fn in [("naive", lambda p: len(C.naive_max(p))),
                     ("chitturi", lambda p: len(C.greedy_potential(p, "chitturi")[0])),
                     ("beam16", lambda p: len(C.beam_search(p, 16)[0]))]:
        p = C.random_perm(24, rng)
        best = fn(p)
        for _ in range(1500):
            i, j = rng.sample(range(24), 2)
            q = list(p)
            q[i], q[j] = q[j], q[i]
            q = tuple(q)
            s = fn(q)
            if s >= best:
                p, best = q, s
        print(f"{name:9s} worst tim duoc {best} flips = {best/24:.3f}n")

    table("14. Burnt pancake (co dau) vs unsigned")
    print("n  burnt diameter  2n  burnt mean  unsigned f(n)  unsigned mean")
    for n in range(2, 8):
        bd = C.burnt_bfs(n)
        ud = C.bfs_distances(n)
        print(f"{n}  {max(bd.values()):14d}  {2*n:2d}  {mean(list(bd.values())):10.3f}  "
              f"{max(ud.values()):13d}  {mean(list(ud.values())):13.3f}")

    table("15. Lat gioi han k<n va cac ho dac biet (chinh xac)")
    print("n  trang thai toi duoc k<n  n!     duong kinh k<n  f(n-1)")
    for n in range(3, 9):
        d = C.restricted_bfs(n, n - 1)
        print(f"{n}  {len(d):22d}  {math.factorial(n):6d}  {max(d.values()):14d}  "
              f"{C.diameter(n-1)}")
    for n in (7, 8, 9):
        rev = tuple(range(n, 0, -1))
        rot = tuple(list(range(2, n + 1)) + [1])
        odds_evens = tuple(list(range(1, n + 1, 2)) + list(range(2, n + 1, 2)))
        print(f"n={n}: dao nguoc d={C.exact_distance(rev)}, "
              f"xoay trai d={C.exact_distance(rot)}, "
              f"le-truoc-chan d={C.exact_distance(odds_evens)}, f(n)={C.diameter(n)}")

    print(f"\nTong thoi gian: {time.time()-t0:.1f} giay")


if __name__ == "__main__":
    main()
