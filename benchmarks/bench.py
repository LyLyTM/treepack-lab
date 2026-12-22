"""Benchmark 8 bang cho treepack-lab. Chay: python3 -m benchmarks.bench"""

import itertools
import statistics
import time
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


def fmt(fr):
    return f"{float(fr):.4f}"


def table1_exact():
    print("== Bang 1: toi uu chinh xac B&B tren torus ==")
    print("dims | N | best | mat do | can | so toi uu | imb toi uu | nut B&B")
    for dims in [(3, 3), (4, 4), (5, 5), (2, 6), (6, 3),
                 (3, 3, 2), (2, 2, 4), (3, 3, 3)]:
        r = exact_optimum(dims, True)
        dim = len(dims)
        print(f"{dims} | {r['n']} | {r['best']} | "
              f"{fmt(Fraction(r['best'], r['n']))} | {fmt(bound_density(dim))} | "
              f"{r['count']} | {r['imbalance_dist']} | {r['nodes']}")


def table2_slice_dp():
    print("\n== Bang 2: slice-DP chinh xac dai/hop dai ==")
    print("cross x layers (wrap) | N | vmax | mat do | so toi uu | "
          "mean|imb| toi uu | ti le imb=0")
    cases = [
        ((6,), 6, False, None),
        ((6,), 6, True, None),
        ((6,), 12, True, 6),
        ((4, 2), 4, False, None),
        ((4, 2), 8, False, 6),
        ((3, 3), 3, False, None),
        ((4,), 12, True, 6),
    ]
    for cross, layers, wrap, keep in cases:
        dist, states = slice_dp(cross, layers, wrap_cross=wrap, keep_below=keep)
        vmax = max(v for v, _ in dist)
        row = dist_at_v(dist, vmax)
        tot = sum(row.values())
        n = layers
        for d in cross:
            n *= d
        print(f"{cross}x{layers} wrap={wrap} | {n} | {vmax} | "
              f"{fmt(Fraction(vmax, n))} | {tot} | "
              f"{fmt(mean_abs_imbalance(row))} | "
              f"{fmt(Fraction(row.get(0, 0), tot))} | states={states}")


def table3_entropy():
    print("\n== Bang 3: entropy theo mat do (phan phoi imbalance) ==")
    print("he | v | tong cau hinh | mean|imb| | ti le imb=0 | imb pho bien nhat")
    cnt, _ = census_forests((4, 4), True)
    for v in (8, 9, 10):
        row = dist_at_v(cnt, v)
        tot = sum(row.values())
        mode = max(row.items(), key=lambda kv: kv[1])
        print(f"4x4 torus D2 | {v} | {tot} | {fmt(mean_abs_imbalance(row))} | "
              f"{fmt(Fraction(row.get(0, 0), tot))} | {mode}")
    dist, _ = slice_dp((6,), 6, wrap_cross=True)
    for v in (22, 23, 24):
        row = dist_at_v(dist, v)
        tot = sum(row.values())
        mode = max(row.items(), key=lambda kv: kv[1])
        print(f"6x6 tru D2 | {v} | {tot} | {fmt(mean_abs_imbalance(row))} | "
              f"{fmt(Fraction(row.get(0, 0), tot))} | {mode}")
    dist, _ = slice_dp((4, 2), 4, wrap_cross=False)
    for v in (18, 19, 20):
        row = dist_at_v(dist, v)
        tot = sum(row.values())
        mode = max(row.items(), key=lambda kv: kv[1])
        print(f"4x2x4 hai lop | {v} | {tot} | {fmt(mean_abs_imbalance(row))} | "
              f"{fmt(Fraction(row.get(0, 0), tot))} | {mode}")


def table4_constructions():
    print("\n== Bang 4: xay dung tuong minh ==")
    print("xay dung | mat do | rung? | canh | thanh phan | cap trong ke nhau | imb")
    cases = []
    sites, adj = lattice((12, 12), True)
    cases.append(("sublattice 12x12 torus", sublattice_mask(sites, 0), sites, adj))
    cases.append(("modular (1,2) mod3 torus 12x12",
                  modular_mask(sites, (1, 2), 3, {0, 1}), sites, adj))
    cases.append(("soc 2/3 torus 12x12", stripe_mask(sites), sites, adj))
    sites_o, adj_o = lattice((12, 12), False)
    cases.append(("modular (1,2) mod3 mo 12x12",
                  modular_mask(sites_o, (1, 2), 3, {0, 1}), sites_o, adj_o))
    sites3, adj3 = lattice((6, 6, 6), True)
    cases.append(("sublattice 6^3 torus", sublattice_mask(sites3, 0), sites3, adj3))
    for name, mask, s, a in cases:
        st = config_stats(mask, s, a)
        print(f"{name} | {fmt(st['density'])} | {st['is_forest']} | {st['edges']} | "
              f"{st['n_components']} | {st['empty_adj_pairs']} | {st['imbalance']}")
    # quet dang tuyen tinh mod 5 cho D3
    sites5, adj5 = lattice((10, 10, 10), False)
    found = 0
    tried = 0
    for w in itertools.product(range(5), repeat=3):
        if w[0] != 1:
            continue
        for s in itertools.combinations(range(5), 3):
            tried += 1
            if is_forest(modular_mask(sites5, w, 5, set(s)), adj5):
                found += 1
    print(f"tuyen tinh mod5 D3 (chiem 3/5 du, hop mo 10^3): {found}/{tried} la rung")


def table5_anneal():
    print("\n== Bang 5: u nhiet torus lon, chan doan cuc tri ==")
    print("dims | can | v tot nhat (5 seed) | e | cyclomatic | cap trong ke | "
          "imb | v sau repair | bac TB")
    for dims, bound in [((8, 8), bound_density(2)), ((12, 12), bound_density(2)),
                        ((6, 6, 6), bound_density(3)), ((8, 8, 2), degree_bound(5))]:
        best = None
        for seed in range(5):
            mask, sites, adj = anneal(dims, steps=150000, seed=seed)
            if best is None or popcount(mask) > popcount(best[0]):
                best = (mask, sites, adj)
        mask, sites, adj = best
        st = config_stats(mask, sites, adj)
        fixed = repair_to_forest(mask, adj)
        print(f"{dims} | {fmt(bound)} | {st['v']}/{len(sites)}="
              f"{fmt(st['density'])} | {st['edges']} | {st['cyclomatic']} | "
              f"{st['empty_adj_pairs']} | {st['imbalance']} | {popcount(fixed)} | "
              f"{fmt(st['avg_degree'])}")
        print(f"   phan bo so hang xom chiem cua o trong: "
              f"{dict(sorted(st['empty_occ_deg'].items()))}")


def table6_greedy():
    print("\n== Bang 6: bao hoa greedy rung vs kinetic (30 seed) ==")
    print("dims | can | greedy-rung TB [min,max] | greedy-kinetic TB [min,max]")
    for dims, bound in [((12, 12), bound_density(2)), ((6, 6, 6), bound_density(3)),
                        ((12, 12, 2), degree_bound(5))]:
        line = f"{dims} | {fmt(bound)} |"
        for mode in ("forest", "kinetic"):
            vals = []
            for seed in range(30):
                mask, sites, adj = greedy(dims, mode=mode, seed=seed)
                vals.append(popcount(mask) / len(sites))
            line += (f" {statistics.mean(vals):.4f} "
                     f"[{min(vals):.4f},{max(vals):.4f}] |")
        print(line)


def table7_kinetic():
    print("\n== Bang 7: dong luc hoc kinetic tu trang thai trong (8 seed) ==")
    print("dims | can | q_remove | mat do TB | ti le o lat duoc TB")
    for dims, bound in [((12, 12), bound_density(2)), ((6, 6, 6), bound_density(3)),
                        ((12, 12, 2), degree_bound(5))]:
        for q in (0.0, 0.01, 0.1, 0.5, 1.0):
            dens, flips = [], []
            for seed in range(8):
                mask, sites, adj, flip = kinetic_dynamics(
                    dims, steps=60000, q_remove=q, seed=seed)
                dens.append(popcount(mask) / len(sites))
                flips.append(float(flip))
            print(f"{dims} | {fmt(bound)} | {q} | {statistics.mean(dens):.4f} | "
                  f"{statistics.mean(flips):.4f}")
    mask, sites, adj, flip = kinetic_dynamics(
        (12, 12), steps=60000, q_remove=1.0, seed=0, init=1.0)
    print(f"tu day 12x12: mat do {popcount(mask) / len(sites):.4f}, "
          f"o lat duoc {fmt(flip)} (dong bang hoan toan)")


def table8_structure():
    print("\n== Bang 8: cau truc thanh phan/bac ==")
    print("cau hinh | v | so thanh phan | kich thuoc lon nhat | la | phan bo bac")
    cases = []
    sites, adj = lattice((12, 12), False)
    cases.append(("modular D2 mo 12x12",
                  modular_mask(sites, (1, 2), 3, {0, 1}), sites, adj))
    sites, adj = lattice((12, 12), True)
    cases.append(("sublattice 12x12", sublattice_mask(sites, 0), sites, adj))
    for dims in [(8, 8), (6, 6, 6), (8, 8, 2)]:
        best = None
        for seed in range(5):
            mask, s, a = anneal(dims, steps=150000, seed=seed)
            fixed = repair_to_forest(mask, a)
            if best is None or popcount(fixed) > popcount(best[0]):
                best = (fixed, s, a)
        cases.append((f"anneal+repair {dims}", best[0], best[1], best[2]))
    for name, mask, s, a in cases:
        st = config_stats(mask, s, a)
        print(f"{name} | {st['v']} | {st['n_components']} | "
              f"{st['component_sizes'][:5]} | {st['leaves']} | "
              f"{dict(sorted(st['degree_hist'].items()))}")


def main():
    t0 = time.time()
    table1_exact()
    table2_slice_dp()
    table3_entropy()
    table4_constructions()
    table5_anneal()
    table6_greedy()
    table7_kinetic()
    table8_structure()
    print(f"\nTong thoi gian: {time.time() - t0:.1f} giay")


if __name__ == "__main__":
    main()
