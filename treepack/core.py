"""Tree-packing tren lattice sieu khoi: tai dung tuong minh quy mo nho.

Mo hinh: mot cau hinh la tap o bi chiem (occupied) sao cho do thi cam sinh
khong chua chu trinh (moi thanh phan lien thong la mot cay). Bai bao goc
(arXiv:2612.33817) chung minh mat do cuc dai D/(2D-1) tren lattice sieu
khoi D chieu, va trat tu tinh the pha vo doi xung hai sublattice o D>=3
cung lattice vuong hai lop, nhung khong thang o D=2 mot lop.

Chi doc abstract nen day la tai dung tuong minh, khong phai tai lap bai bao.
Thu vien chuan thuan.
"""

import itertools
import math
import random
from collections import Counter, defaultdict
from fractions import Fraction


# ---------------------------------------------------------------- lattice

def lattice(dims, periodic=True):
    """Tra (sites, adj): sites la list tuple toa do, adj la list hang xom.

    periodic: True/False cho moi truc, hoac tuple bool theo tung truc.
    Canh trung lap khi truc dai 2 (hang xom +1 va -1 trung nhau) duoc khu.
    """
    dims = tuple(dims)
    if isinstance(periodic, bool):
        periodic = (periodic,) * len(dims)
    sites = list(itertools.product(*[range(d) for d in dims]))
    idx = {s: i for i, s in enumerate(sites)}
    adj = [[] for _ in sites]
    for i, s in enumerate(sites):
        for ax in range(len(dims)):
            for step in (1, -1):
                t = list(s)
                t[ax] += step
                if periodic[ax]:
                    t[ax] %= dims[ax]
                elif not (0 <= t[ax] < dims[ax]):
                    continue
                j = idx[tuple(t)]
                if j != i and j not in adj[i]:
                    adj[i].append(j)
    return sites, adj


def bound_density(dim):
    """Can mat do D/(2D-1) cua abstract."""
    return Fraction(dim, 2 * dim - 1)


def degree_bound(deg):
    """Tong quat hoa dem canh cho do thi chinh quy bac d: d/(2d-2).

    Dem: e <= v (rung), bien trong-ngoai = d*v - 2e >= (d-2)*v, ma moi o
    trong co toi da d hang xom chiem nen bien <= d*(N-v). Suy ra
    (2d-2)*v <= d*N. Voi d = 2D cho lai D/(2D-1); lattice vuong hai lop
    d = 5 cho 5/8. Dang thuc can: o trong doc lap tung doi mot va bac
    trung binh o chiem tien toi 2.
    """
    return Fraction(deg, 2 * deg - 2)


# ---------------------------------------------------------------- cau hinh

def mask_of(sites, pred):
    m = 0
    for i, s in enumerate(sites):
        if pred(s):
            m |= 1 << i
    return m


def popcount(mask):
    return bin(mask).count("1")


def is_forest(mask, adj):
    parent = {}

    def find(x):
        parent.setdefault(x, x)
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for i in range(len(adj)):
        if not (mask >> i) & 1:
            continue
        for j in adj[i]:
            if j > i and (mask >> j) & 1:
                ri, rj = find(i), find(j)
                if ri == rj:
                    return False
                parent[ri] = rj
    return True


def components(mask, adj):
    seen = set()
    comps = []
    for i in range(len(adj)):
        if not (mask >> i) & 1 or i in seen:
            continue
        stack = [i]
        seen.add(i)
        comp = []
        while stack:
            u = stack.pop()
            comp.append(u)
            for w in adj[u]:
                if (mask >> w) & 1 and w not in seen:
                    seen.add(w)
                    stack.append(w)
        comps.append(comp)
    return comps


def config_stats(mask, sites, adj):
    """Thong ke chan doan cuc tri cua mot cau hinh."""
    n = len(sites)
    verts = [i for i in range(n) if (mask >> i) & 1]
    v = len(verts)
    edges = sum(1 for i in verts for j in adj[i] if j > i and (mask >> j) & 1)
    comps = components(mask, adj)
    deg = {i: sum(1 for j in adj[i] if (mask >> j) & 1) for i in verts}
    empty = [i for i in range(n) if not (mask >> i) & 1]
    empty_adj_pairs = sum(
        1 for i in empty for j in adj[i] if j > i and not (mask >> j) & 1
    )
    empty_occ_deg = Counter(
        sum(1 for j in adj[i] if (mask >> j) & 1) for i in empty
    )
    imb = sum(1 if sum(sites[i]) % 2 == 0 else -1 for i in verts)
    return {
        "v": v,
        "density": Fraction(v, n) if n else Fraction(0),
        "edges": edges,
        "n_components": len(comps),
        "component_sizes": sorted((len(c) for c in comps), reverse=True),
        "cyclomatic": edges - v + len(comps),
        "avg_degree": Fraction(2 * edges, v) if v else Fraction(0),
        "leaves": sum(1 for i in verts if deg[i] <= 1),
        "degree_hist": Counter(deg.values()),
        "empty_adj_pairs": empty_adj_pairs,
        "empty_occ_deg": empty_occ_deg,
        "imbalance": imb,
        "is_forest": edges - v + len(comps) == 0,
    }


def repair_to_forest(mask, adj):
    """Bo dan dinh tren chu trinh (tia la truoc) toi khi con rung."""
    mask = int(mask)
    while not is_forest(mask, adj):
        # tia la: dinh bac <=1 khong nam tren chu trinh nao
        core = mask
        changed = True
        while changed:
            changed = False
            for i in range(len(adj)):
                if (core >> i) & 1:
                    d = sum(1 for j in adj[i] if (core >> j) & 1)
                    if d <= 1:
                        core &= ~(1 << i)
                        changed = True
        # core khac rong khi con chu trinh; bo dinh bac cao nhat trong core
        cand = [i for i in range(len(adj)) if (core >> i) & 1]
        victim = max(cand, key=lambda i: sum(1 for j in adj[i] if (core >> j) & 1))
        mask &= ~(1 << victim)
    return mask


# ---------------------------------------------------------------- xay dung

def sublattice_mask(sites, parity=0):
    return mask_of(sites, lambda s: sum(s) % 2 == parity)


def modular_mask(sites, weights, mod, residues):
    residues = set(residues)
    return mask_of(
        sites,
        lambda s: sum(w * x for w, x in zip(weights, s)) % mod in residues,
    )


def stripe_mask(sites, axis=0, period=3, keep=2):
    return mask_of(sites, lambda s: s[axis] % period < keep)


# ---------------------------------------------------------------- chinh xac

class _DSUUndo:
    def __init__(self, n):
        self.parent = list(range(n))
        self.size = [1] * n

    def find(self, x):
        while self.parent[x] != x:
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return None
        if self.size[ra] < self.size[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        self.size[ra] += self.size[rb]
        return (rb, ra, self.size[rb])

    def undo(self, rec):
        rb, ra, sz = rec
        self.parent[rb] = rb
        self.size[ra] -= sz


def exact_optimum(dims, periodic=True):
    """Branch-and-bound: v cuc dai, so cau hinh toi uu, phan phoi imb.

    Tra dict(best, count, nodes, example_mask, imbalance_dist).
    """
    sites, adj = lattice(dims, periodic)
    n = len(sites)
    parity = [sum(s) % 2 for s in sites]
    order = sorted(range(n), key=lambda i: -len(adj[i]))
    dsu = _DSUUndo(n)
    chosen = [0]
    best = [-1]
    count = [0]
    nodes = [0]
    example = [0]
    imb_dist = Counter()

    def rec(k, v, imb):
        nodes[0] += 1
        if v + (n - k) < best[0]:
            return
        if k == n:
            if v > best[0]:
                best[0] = v
                count[0] = 1
                example[0] = chosen[0]
                imb_dist.clear()
                imb_dist[imb] = 1
            elif v == best[0]:
                count[0] += 1
                imb_dist[imb] += 1
            return
        vert = order[k]
        roots = []
        ok = True
        for u in adj[vert]:
            if (chosen[0] >> u) & 1:
                r = dsu.find(u)
                if r in roots:
                    ok = False
                    break
                roots.append(r)
        if ok:
            undo = []
            chosen[0] |= 1 << vert
            for r in roots:
                rec_u = dsu.union(vert, r)
                if rec_u:
                    undo.append(rec_u)
            rec(k + 1, v + 1, imb + (1 if parity[vert] == 0 else -1))
            for rec_u in reversed(undo):
                dsu.undo(rec_u)
            chosen[0] &= ~(1 << vert)
        rec(k + 1, v, imb)

    rec(0, 0, 0)
    return {
        "best": best[0],
        "count": count[0],
        "nodes": nodes[0],
        "example_mask": example[0],
        "imbalance_dist": dict(sorted(imb_dist.items())),
        "n": n,
    }


def census_forests(dims, periodic=True):
    """Dem moi rung theo (v, imbalance). Chi cho N nho (<= ~27)."""
    sites, adj = lattice(dims, periodic)
    n = len(sites)
    parity = [sum(s) % 2 for s in sites]
    dsu = _DSUUndo(n)
    chosen = [0]
    cnt = Counter()
    nodes = [0]

    def rec(k, v, imb):
        nodes[0] += 1
        if k == n:
            cnt[(v, imb)] += 1
            return
        rec(k + 1, v, imb)
        roots = []
        ok = True
        for u in adj[k]:
            if (chosen[0] >> u) & 1:
                r = dsu.find(u)
                if r in roots:
                    ok = False
                    break
                roots.append(r)
        if ok:
            undo = []
            chosen[0] |= 1 << k
            for r in roots:
                rec_u = dsu.union(k, r)
                if rec_u:
                    undo.append(rec_u)
            rec(k + 1, v + 1, imb + (1 if parity[k] == 0 else -1))
            for rec_u in reversed(undo):
                dsu.undo(rec_u)
            chosen[0] &= ~(1 << k)

    rec(0, 0, 0)
    return cnt, nodes[0]


# ---------------------------------------------------------------- slice DP

def _slice_edges(cross, wrap_cross):
    sites = list(itertools.product(*[range(d) for d in cross]))
    idx = {s: i for i, s in enumerate(sites)}
    edges = set()
    for i, s in enumerate(sites):
        for ax in range(len(cross)):
            t = list(s)
            t[ax] += 1
            if wrap_cross:
                t[ax] %= cross[ax]
            elif t[ax] >= cross[ax]:
                continue
            j = idx[tuple(t)]
            if i != j:
                edges.add((min(i, j), max(i, j)))
    return sites, sorted(edges)


def _canonical(labels):
    mp = {}
    out = []
    for x in labels:
        if x < 0:
            out.append(-1)
        else:
            if x not in mp:
                mp[x] = len(mp)
            out.append(mp[x])
    return tuple(out)


def slice_dp(cross, layers, wrap_cross=False, keep_below=None):
    """DP profile: dem rung cua hop cross x layers theo (v, imbalance).

    Trang thai = (mask lop hien tai, phan hoach lien thong cua cac o chiem
    o lop hien tai qua phan da xu ly). Chuyen lop: them canh doc + canh
    trong lop moi, cam bat ky canh nao noi hai o da cung thanh phan.

    keep_below: neu dat, tia cac muc v thap hon (vmax cua lop hien tai -
    keep_below) de chay dai hon; chi dung khi chi can duoi tren cua phan
    phoi (da doi chieu khong tia o quy mo nho trong test).
    Tra (Counter (v,imb)->so cau hinh, so trang thai).
    """
    cross = tuple(cross)
    sites, edges = _slice_edges(cross, wrap_cross)
    m = len(sites)
    par = [sum(s) % 2 for s in sites]
    base_imb = [
        sum(1 if par[i] == 0 else -1 for i in range(m) if (mask >> i) & 1)
        for mask in range(1 << m)
    ]
    pop = [bin(mask).count("1") for mask in range(1 << m)]

    # trang thai ban dau
    states = {}
    for mask in range(1 << m):
        parent = list(range(m))

        def find0(x, parent=parent):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        ok = True
        for a, b in edges:
            if (mask >> a) & 1 and (mask >> b) & 1:
                ra, rb = find0(a), find0(b)
                if ra == rb:
                    ok = False
                    break
                parent[ra] = rb
        if not ok:
            continue
        labels = _canonical(
            tuple(find0(i) if (mask >> i) & 1 else -1 for i in range(m))
        )
        states.setdefault((mask, labels), defaultdict(int))[
            (pop[mask], base_imb[mask])
        ] += 1

    # tien tinh chuyen trang thai: (mask,labels) -> [(nmask,nlabels)]
    trans_cache = {}

    def transitions(state):
        if state in trans_cache:
            return trans_cache[state]
        mask, labels = state
        out = []
        for nmask in range(1 << m):
            parent = list(range(2 * m))

            def find(x, parent=parent):
                while parent[x] != x:
                    parent[x] = parent[parent[x]]
                    x = parent[x]
                return x

            first = {}
            for i in range(m):
                if labels[i] >= 0:
                    if labels[i] in first:
                        parent[find(i)] = find(first[labels[i]])
                    else:
                        first[labels[i]] = i
            ok = True
            for i in range(m):
                if (mask >> i) & 1 and (nmask >> i) & 1:
                    ra, rb = find(i), find(m + i)
                    if ra == rb:
                        ok = False
                        break
                    parent[ra] = rb
            if not ok:
                continue
            for a, b in edges:
                if (nmask >> a) & 1 and (nmask >> b) & 1:
                    ra, rb = find(m + a), find(m + b)
                    if ra == rb:
                        ok = False
                        break
                    parent[ra] = rb
            if not ok:
                continue
            nlabels = _canonical(
                tuple(find(m + i) if (nmask >> i) & 1 else -1 for i in range(m))
            )
            out.append((nmask, nlabels))
        trans_cache[state] = out
        return out

    for layer in range(1, layers):
        new = {}
        sign = 1 if layer % 2 == 0 else -1
        for state, dist in states.items():
            for nmask, nlabels in transitions(state):
                d = new.setdefault((nmask, nlabels), defaultdict(int))
                vadd = pop[nmask]
                iadd = sign * base_imb[nmask]
                for (v, imb), c in dist.items():
                    d[(v + vadd, imb + iadd)] += c
        states = new
        if keep_below is not None:
            vmax = max(v for dist in states.values() for (v, _) in dist)
            floor = vmax - keep_below
            for state in list(states):
                states[state] = defaultdict(
                    int,
                    {k: c for k, c in states[state].items() if k[0] >= floor},
                )
    total = Counter()
    for dist in states.values():
        for k, c in dist.items():
            total[k] += c
    return total, len(states)


def dist_at_v(dist, v):
    return {imb: c for (vv, imb), c in dist.items() if vv == v}


def mean_abs_imbalance(row):
    tot = sum(row.values())
    if not tot:
        return Fraction(0)
    return Fraction(sum(abs(imb) * c for imb, c in row.items()), tot)


# ---------------------------------------------------------------- heuristic

def greedy(dims, mode="forest", seed=0, periodic=True):
    """Them o theo thu tu ngau nhien.

    mode='forest': them neu khong tao chu trinh (hang xom chiem thuoc cac
    thanh phan khac nhau). mode='kinetic': chi them neu <=1 hang xom chiem
    (rang buoc dong hoc cua abstract, chat hon).
    Tra (mask, sites, adj).
    """
    sites, adj = lattice(dims, periodic)
    n = len(sites)
    rng = random.Random(seed)
    order = list(range(n))
    rng.shuffle(order)
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    mask = 0
    for v in order:
        occ = [u for u in adj[v] if (mask >> u) & 1]
        if mode == "kinetic" and len(occ) > 1:
            continue
        roots = [find(u) for u in occ]
        if len(set(roots)) != len(roots):
            continue
        mask |= 1 << v
        for r in roots:
            parent[find(v)] = r
    return mask, sites, adj


def anneal(dims, steps=150000, seed=0, lam=2.0, periodic=True):
    """U nhiet toi da hoa v - lam*max(0, e-v+1) (phat chu trinh xap xi).

    Tra (mask, sites, adj). Ket qua co the con dung mot chu trinh;
    dung repair_to_forest de lay rung that.
    """
    sites, adj = lattice(dims, periodic)
    n = len(sites)
    rng = random.Random(seed)
    occ = [rng.random() < 0.6 for _ in range(n)]
    v = sum(occ)
    e = sum(
        1 for i in range(n) if occ[i] for j in adj[i] if j > i and occ[j]
    )

    def score(vv, ee):
        return vv - lam * max(0, ee - vv + 1)

    cur = score(v, e)
    for step in range(steps):
        temp = 0.5 * (1 - step / steps) + 0.01
        i = rng.randrange(n)
        deg = sum(1 for j in adj[i] if occ[j])
        if occ[i]:
            v2, e2 = v - 1, e - deg
        else:
            v2, e2 = v + 1, e + deg
        s2 = score(v2, e2)
        if s2 >= cur or rng.random() < math.exp((s2 - cur) / temp):
            occ[i] = not occ[i]
            v, e, cur = v2, e2, s2
    mask = 0
    for i in range(n):
        if occ[i]:
            mask |= 1 << i
    return mask, sites, adj


def kinetic_dynamics(dims, steps=60000, q_remove=0.1, seed=0, init=0.0,
                     periodic=True):
    """Dong luc hoc rang buoc dong hoc: chi lat o co <=1 hang xom chiem.

    O trong du dieu kien thi chiem luon; o chiem du dieu kien thi bo voi
    xac suat q_remove. Tu trang thai trong, cau hinh luon la rung.
    Tra (mask, sites, adj, ti le o lat duoc).
    """
    sites, adj = lattice(dims, periodic)
    n = len(sites)
    rng = random.Random(seed)
    occ = [rng.random() < init for _ in range(n)]
    for _ in range(steps):
        i = rng.randrange(n)
        deg = sum(1 for j in adj[i] if occ[j])
        if deg <= 1:
            if occ[i]:
                if rng.random() < q_remove:
                    occ[i] = False
            else:
                occ[i] = True
    mask = 0
    for i in range(n):
        if occ[i]:
            mask |= 1 << i
    flippable = Fraction(
        sum(1 for i in range(n) if sum(1 for j in adj[i] if occ[j]) <= 1), n
    )
    return mask, sites, adj, flippable
