import itertools
import random
import unittest
from fractions import Fraction

from pancake_lab import core as C


class TestFlips(unittest.TestCase):
    def test_flip(self):
        self.assertEqual(C.flip((1, 2, 3, 4), 3), (3, 2, 1, 4))
        self.assertEqual(C.flip((1, 2, 3, 4), 4), (4, 3, 2, 1))
        self.assertEqual(C.flip((2, 1), 2), (1, 2))

    def test_flip_involution(self):
        rng = random.Random(0)
        for _ in range(50):
            p = C.random_perm(9, rng)
            for k in range(2, 10):
                self.assertEqual(C.flip(C.flip(p, k), k), p)

    def test_adjacencies_sentinel(self):
        self.assertEqual(C.adjacencies((1, 2, 3, 4)), 4)
        self.assertEqual(C.adjacencies((4, 3, 2, 1)), 3)  # sentinel khong dung
        self.assertEqual(C.adjacencies((2, 4, 1, 3)), 0)
        self.assertEqual(C.gaps((1, 2, 3, 4)), 0)

    def test_adjacency_delta_matches(self):
        rng = random.Random(1)
        for _ in range(100):
            p = C.random_perm(8, rng)
            for k in range(2, 9):
                self.assertEqual(
                    C.adjacencies(C.flip(p, k)) - C.adjacencies(p),
                    C.adjacency_delta(p, k),
                )
                self.assertIn(C.adjacency_delta(p, k), (-1, 0, 1))

    def test_runs(self):
        self.assertEqual(C.runs((1, 2, 3, 4)), (0, 1))
        # 1 va n ke nhau cung mot run: (2,4,1,3) -> [2],[4,1],[3]
        self.assertEqual(C.runs((2, 4, 1, 3)), (2, 1))
        self.assertEqual(C.runs((2, 5, 3, 6, 4, 1)), (6, 0))
        self.assertEqual(C.runs((3, 2, 5, 4, 1)), (1, 2))
        # 1 va n cung mot run vong: (4,1,3,2) -> run {4,1} + run {3,2}
        self.assertEqual(C.runs((4, 1, 3, 2)), (0, 2))

    def test_potentials(self):
        p = (2, 5, 3, 6, 4, 1)  # s=6, b=0
        self.assertEqual(C.potential_chitturi(p), Fraction(108, 11))
        self.assertEqual(C.potential_amano(p), Fraction(96, 10))
        self.assertLess(C.potential_chitturi((1, 2, 3, 4, 5, 6)),
                        C.potential_chitturi(p))


class TestOracle(unittest.TestCase):
    def test_diameters(self):
        # so pancake f(n) da biet: 0,1,3,4,5,7,8,9,10
        self.assertEqual([C.diameter(n) for n in range(1, 10)],
                         [0, 1, 3, 4, 5, 7, 8, 9, 10])

    def test_bfs_covers_all(self):
        import math
        for n in range(1, 8):
            self.assertEqual(len(C.bfs_distances(n)), math.factorial(n))

    def test_gap_heuristic_admissible(self):
        d = C.bfs_distances(7)
        for p, dist in d.items():
            self.assertLessEqual(C.gaps(p), dist)

    def test_distance_between_relabel(self):
        rng = random.Random(2)
        for _ in range(30):
            p = C.random_perm(7, rng)
            q = C.random_perm(7, rng)
            self.assertEqual(C.distance_between(p, q),
                             C.distance_between(q, p))
            self.assertEqual(C.distance_between(p, p), 0)

    def test_triangle_inequality(self):
        rng = random.Random(3)
        for _ in range(30):
            a, b, c = (C.random_perm(7, rng) for _ in range(3))
            self.assertLessEqual(
                C.distance_between(a, c),
                C.distance_between(a, b) + C.distance_between(b, c))

    def test_hs_pattern_n7_is_diameter(self):
        self.assertEqual(C.exact_distance(C.hs_family(1)), C.diameter(7))

    def test_restricted_flips_bottom_fixed(self):
        # lat k<n khong bao gio doi pancake duoi cung
        import math
        d = C.restricted_bfs(6, 5)
        self.assertEqual(len(d), math.factorial(5))
        self.assertTrue(all(p[-1] == 6 for p in d))
        self.assertEqual(max(d.values()), C.diameter(5))

    def test_burnt_diameter_2n(self):
        for n in range(2, 7):
            self.assertEqual(max(C.burnt_bfs(n).values()), 2 * n)


class TestAlgorithms(unittest.TestCase):
    def check_sorts(self, fn, n=12, trials=40, seed=4):
        rng = random.Random(seed)
        for _ in range(trials):
            p = C.random_perm(n, rng)
            flips = fn(p)
            if isinstance(flips, tuple):
                flips = flips[0]
            self.assertTrue(C.is_sorted(C.apply_flips(p, flips)),
                            (p, flips))

    def test_naive_bound(self):
        rng = random.Random(5)
        for n in (5, 10, 30):
            for _ in range(30):
                p = C.random_perm(n, rng)
                flips = C.naive_max(p)
                self.assertTrue(C.is_sorted(C.apply_flips(p, flips)))
                self.assertLessEqual(len(flips), 2 * n - 3)

    def test_naive_sorted_and_reverse(self):
        self.assertEqual(C.naive_max((1, 2, 3, 4, 5)), [])
        self.assertEqual(C.naive_max((5, 4, 3, 2, 1)), [5])

    def test_greedy_gap_sorts(self):
        self.check_sorts(lambda p: C.greedy_gap(p))

    def test_greedy_potential_sorts(self):
        self.check_sorts(lambda p: C.greedy_potential(p, "chitturi"))
        self.check_sorts(lambda p: C.greedy_potential(p, "amano"))

    def test_beam_sorts(self):
        self.check_sorts(lambda p: C.beam_search(p, 32))

    def test_beam_beats_naive_on_average(self):
        rng = random.Random(6)
        naive = beam = 0
        for _ in range(30):
            p = C.random_perm(24, rng)
            naive += len(C.naive_max(p))
            beam += len(C.beam_search(p, 32)[0])
        self.assertLess(beam, naive)

    def test_astar_exact(self):
        rng = random.Random(7)
        for _ in range(20):
            p = C.random_perm(8, rng)
            flips, _nodes = C.astar(p)
            self.assertEqual(len(flips), C.exact_distance(p))
            self.assertTrue(C.is_sorted(C.apply_flips(p, flips)))

    def test_astar_beyond_bfs(self):
        rng = random.Random(8)
        p = C.random_perm(12, rng)
        flips, _nodes = C.astar(p)
        self.assertIsNotNone(flips)
        self.assertTrue(C.is_sorted(C.apply_flips(p, flips)))
        self.assertGreaterEqual(len(flips), C.gaps(p))


class TestMeetMiddle(unittest.TestCase):
    def test_paper_example_sets(self):
        # Vi du bai bao: P=153426, Q=123456, giu 15,42 tu P va 23,56 tu Q
        P, Q = (1, 5, 3, 4, 2, 6), (1, 2, 3, 4, 5, 6)
        F, E = C.triple_keep_sets(P, Q)
        self.assertEqual(E, {frozenset((2, 3)), frozenset((5, 6))})
        self.assertEqual(F, {frozenset((1, 5)), frozenset((4, 2))})
        paths = C.kept_paths(6, F, E)
        self.assertEqual(sorted(sorted(p) for p in paths),
                         [[1, 5, 6], [2, 3, 4]])

    def test_h_count(self):
        rng = random.Random(9)
        for _ in range(30):
            n = 9
            P = C.random_perm(n, rng)
            Q = tuple(range(1, n + 1))
            F, E = C.triple_keep_sets(P, Q)
            paths = C.kept_paths(n, F, E)
            if paths is not None:
                self.assertEqual(len(paths), n - len(F) - len(E))

    def test_cost_bounds(self):
        rng = random.Random(10)
        for _ in range(20):
            n = 8
            P = C.random_perm(n, rng)
            Q = tuple(range(1, n + 1))
            r = C.meet_middle_cost(P, Q)
            if r is None:
                continue
            self.assertGreaterEqual(r["cost"], r["direct"])
            self.assertEqual(r["bound"], n + r["h"])
            # toi uu thu tu khong te hon thu tu co dinh
            r0 = C.meet_middle_cost(P, Q, optimize_order=False)
            self.assertLessEqual(r["cost"], r0["cost"])

    def test_kept_pairs_in_middle(self):
        # moi cap giu phai ke nhau trong M toi uu: kiem tra qua paths
        P, Q = (1, 5, 3, 4, 2, 6), (1, 2, 3, 4, 5, 6)
        r = C.meet_middle_cost(P, Q)
        self.assertEqual(r["h"], 2)
        self.assertEqual(r["bound"], 8)


if __name__ == "__main__":
    unittest.main()
