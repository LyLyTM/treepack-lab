import unittest
from fractions import Fraction

from treepack.core import (
    anneal,
    bound_density,
    census_forests,
    config_stats,
    degree_bound,
    dist_at_v,
    exact_optimum,
    greedy,
    is_forest,
    kinetic_dynamics,
    lattice,
    mean_abs_imbalance,
    modular_mask,
    popcount,
    repair_to_forest,
    slice_dp,
    stripe_mask,
    sublattice_mask,
)


class TestBounds(unittest.TestCase):
    def test_bound_density(self):
        self.assertEqual(bound_density(1), Fraction(1, 1))
        self.assertEqual(bound_density(2), Fraction(2, 3))
        self.assertEqual(bound_density(3), Fraction(3, 5))
        self.assertEqual(bound_density(4), Fraction(4, 7))

    def test_degree_bound_matches(self):
        for d in (2, 3, 4):
            self.assertEqual(degree_bound(2 * d), bound_density(d))
        self.assertEqual(degree_bound(5), Fraction(5, 8))  # hai lop

    def test_lattice_degrees(self):
        _, adj = lattice((4, 4), True)
        self.assertTrue(all(len(a) == 4 for a in adj))
        _, adj = lattice((4, 4, 2), True)
        self.assertTrue(all(len(a) == 5 for a in adj))  # hai lop: bac 5
        _, adj = lattice((4, 4, 4), True)
        self.assertTrue(all(len(a) == 6 for a in adj))


class TestConstructions(unittest.TestCase):
    def test_sublattice_is_forest_half(self):
        sites, adj = lattice((6, 6), True)
        mask = sublattice_mask(sites, 0)
        self.assertTrue(is_forest(mask, adj))
        self.assertEqual(popcount(mask), 18)

    def test_modular_path_pattern_open(self):
        # (x+2y) mod 3 in {0,1}: mat do 2/3, thanh phan la duong di
        sites, adj = lattice((12, 12), False)
        mask = modular_mask(sites, (1, 2), 3, {0, 1})
        st = config_stats(mask, sites, adj)
        self.assertEqual(st["density"], Fraction(2, 3))
        self.assertTrue(st["is_forest"])
        self.assertEqual(st["empty_adj_pairs"], 0)

    def test_modular_pattern_torus_closes_cycles(self):
        sites, adj = lattice((12, 12), True)
        mask = modular_mask(sites, (1, 2), 3, {0, 1})
        st = config_stats(mask, sites, adj)
        self.assertFalse(st["is_forest"])
        self.assertEqual(st["edges"], st["v"])  # moi thanh phan dung 1 chu trinh
        self.assertEqual(st["empty_adj_pairs"], 0)

    def test_stripes_have_cycles(self):
        sites, adj = lattice((9, 9), True)
        mask = stripe_mask(sites, axis=0, period=3, keep=2)
        self.assertEqual(popcount(mask), 54)
        self.assertFalse(is_forest(mask, adj))

    def test_no_linear_mod5_forest_d3(self):
        # quet moi dang tuyen tinh mod 5 chiem 3 du tren hop mo 5^3
        sites, adj = lattice((5, 5, 5), False)
        import itertools

        found = 0
        for w in itertools.product(range(5), repeat=3):
            if w[0] != 1:
                continue
            for s in itertools.combinations(range(5), 3):
                if is_forest(modular_mask(sites, w, 5, set(s)), adj):
                    found += 1
        self.assertEqual(found, 0)


class TestExact(unittest.TestCase):
    def test_exact_4x4_torus(self):
        r = exact_optimum((4, 4), True)
        self.assertEqual(r["best"], 10)
        self.assertEqual(r["count"], 8)
        self.assertEqual(r["imbalance_dist"], {-6: 4, 6: 4})

    def test_exact_2x6_torus_hits_bound(self):
        r = exact_optimum((2, 6), True)
        self.assertEqual(r["best"], 8)
        self.assertEqual(Fraction(r["best"], r["n"]), bound_density(2))

    def test_exact_3x3x2_torus(self):
        r = exact_optimum((3, 3, 2), True)
        self.assertEqual(r["best"], 10)
        self.assertEqual(r["count"], 72)

    def test_exact_example_is_forest(self):
        r = exact_optimum((5, 5), True)
        sites, adj = lattice((5, 5), True)
        self.assertTrue(is_forest(r["example_mask"], adj))
        self.assertEqual(popcount(r["example_mask"]), r["best"])

    def test_census_4x4(self):
        cnt, _ = census_forests((4, 4), True)
        row10 = dist_at_v(cnt, 10)
        self.assertEqual(sum(row10.values()), 8)
        row8 = dist_at_v(cnt, 8)
        self.assertEqual(row8[0], max(row8.values()))  # doi xung thang o v=8
        self.assertEqual(mean_abs_imbalance(row10), Fraction(6))


class TestSliceDP(unittest.TestCase):
    def test_dp_6x6_open(self):
        dist, _ = slice_dp((6,), 6, wrap_cross=False)
        vmax = max(v for v, _ in dist)
        self.assertEqual(vmax, 26)
        self.assertEqual(sum(dist_at_v(dist, 26).values()), 5784)

    def test_dp_6x6_cylinder_hits_bound(self):
        dist, _ = slice_dp((6,), 6, wrap_cross=True)
        vmax = max(v for v, _ in dist)
        self.assertEqual(vmax, 24)
        self.assertEqual(Fraction(vmax, 36), bound_density(2))
        row = dist_at_v(dist, 24)
        self.assertEqual(row[0], max(row.values()))  # dinh o imb=0

    def test_dp_two_layer_box_hits_degree_bound(self):
        dist, _ = slice_dp((4, 2), 4, wrap_cross=False)
        vmax = max(v for v, _ in dist)
        self.assertEqual(vmax, 20)
        self.assertEqual(Fraction(vmax, 32), degree_bound(5))

    def test_dp_matches_census_small(self):
        # hop mo 4x4: DP theo lop vs census B&B tren cung do thi mo
        dist, _ = slice_dp((4,), 4, wrap_cross=False)
        cnt, _ = census_forests((4, 4), False)
        self.assertEqual(dict(dist), dict(cnt))

    def test_dp_pruning_keeps_top(self):
        full, _ = slice_dp((6,), 6, wrap_cross=True)
        pruned, _ = slice_dp((6,), 6, wrap_cross=True, keep_below=4)
        vmax = max(v for v, _ in full)
        for v in range(vmax - 2, vmax + 1):
            self.assertEqual(dist_at_v(full, v), dist_at_v(pruned, v))


class TestHeuristics(unittest.TestCase):
    def test_greedy_forest_and_kinetic(self):
        for mode in ("forest", "kinetic"):
            mask, sites, adj = greedy((8, 8), mode=mode, seed=1)
            self.assertTrue(is_forest(mask, adj))
            self.assertGreaterEqual(popcount(mask), 32)

    def test_greedy_kinetic_below_forest_average(self):
        f = [popcount(greedy((12, 12), "forest", s)[0]) for s in range(10)]
        k = [popcount(greedy((12, 12), "kinetic", s)[0]) for s in range(10)]
        self.assertGreater(sum(f), sum(k))

    def test_anneal_near_bound_and_repair(self):
        mask, sites, adj = anneal((8, 8), steps=80000, seed=0)
        self.assertGreaterEqual(popcount(mask), 40)
        fixed = repair_to_forest(mask, adj)
        self.assertTrue(is_forest(fixed, adj))
        self.assertGreaterEqual(popcount(fixed), popcount(mask) - 3)

    def test_repair_full_mask(self):
        sites, adj = lattice((4, 4), True)
        fixed = repair_to_forest((1 << 16) - 1, adj)
        self.assertTrue(is_forest(fixed, adj))
        self.assertEqual(popcount(fixed), 9)  # repair tham lam, toi uu la 10

    def test_kinetic_from_empty_is_forest_below_bound(self):
        mask, sites, adj, flip = kinetic_dynamics(
            (12, 12), steps=40000, q_remove=0.1, seed=0
        )
        self.assertTrue(is_forest(mask, adj))
        self.assertLess(Fraction(popcount(mask), 144), bound_density(2))
        self.assertGreater(flip, 0)

    def test_kinetic_full_is_frozen(self):
        mask, sites, adj, flip = kinetic_dynamics(
            (6, 6), steps=5000, q_remove=1.0, seed=0, init=1.0
        )
        self.assertEqual(popcount(mask), 36)
        self.assertEqual(flip, 0)


if __name__ == "__main__":
    unittest.main()
