"""Brute force check of three inequalities on small random multigraphs.

(1) Two clusters:  for distinct a1, z1, a2, z2 in S,
    P^S(a1 <-> z1, a2 <-> z2 in different clusters of eta)
        <= <a1 z1> <a2 z2> <sigma_{S - {a1,z1,a2,z2}}> / <sigma_S>.
(2) Simon-Lieb with both points inside:  for Lambda an induced subgraph of G and x, y inside,
    <x y>_G <= <x y>_Lambda + sum_{z in boundary of Lambda} <x z>_Lambda <z y>_G.

(3) Pivotal edge: for an edge e = {u,v} and a, b distinct from u, v,
    l^{ab}(e in eta) - l^0(e in eta) >= phi(e open and pivotal for a <-> b)
                                       / ((1+x) phi(a <-> b)),
    phi the random cluster measure with q = 2 and p = 2x/(1+x).

All quantities are computed by listing every edge subset.

usage: python check_inequalities.py OUT.txt
"""
import itertools
import random
import sys


def subsets(edges, n):
    """boundary mask, number of edges and component labels of every edge subset"""
    out = []
    for m in range(1 << len(edges)):
        parent = list(range(n))

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        bd, k = 0, 0
        for j, (u, v) in enumerate(edges):
            if m >> j & 1:
                k += 1
                bd ^= (1 << u) ^ (1 << v)
                ru, rv = find(u), find(v)
                if ru != rv:
                    parent[ru] = rv
        out.append((bd, k, tuple(find(i) for i in range(n))))
    return out


def partition_function(subs, x):
    z = {}
    for bd, k, _ in subs:
        z[bd] = z.get(bd, 0.0) + x ** k
    return z


def corr(z, verts):
    a = 0
    for v in verts:
        a ^= 1 << v
    return z.get(a, 0.0) / z[0]


def random_graph(rng, n, ne):
    edges = [(rng.randrange(i), i) for i in range(1, n)]
    while len(edges) < ne:
        u, v = rng.sample(range(n), 2)
        edges.append((u, v))
    return edges


def pivotal(rng):
    cases, worst = 0, None
    for trial in range(40):
        n = rng.randrange(4, 9)
        ne = rng.randrange(n, 14)
        edges = random_graph(rng, n, ne)
        subs = subsets(edges, n)
        for x in (0.1, 0.3, 0.6, 0.95):
            z = partition_function(subs, x)
            p = 2 * x / (1 + x)
            weight = [p ** k * (1 - p) ** (len(edges) - k) * 2 ** len(set(c))
                      for _, k, c in subs]
            for _ in range(8):
                j = rng.randrange(len(edges))
                u, v = edges[j]
                rest = [w for w in range(n) if w not in (u, v)]
                if len(rest) < 2:
                    continue
                a, b = rng.sample(rest, 2)
                ab = (1 << a) ^ (1 << b)

                def with_e(mask):
                    return sum(x ** k for m, (bd, k, _) in enumerate(subs)
                               if bd == mask and m >> j & 1) / z[mask]

                delta = with_e(ab) - with_e(0)
                joined = piv = 0.0
                for m, (_, _, c) in enumerate(subs):
                    if c[a] == c[b]:
                        joined += weight[m]
                        if m >> j & 1:
                            d = subs[m ^ (1 << j)][2]
                            if d[a] != d[b]:
                                piv += weight[m]
                if piv == 0.0:
                    continue
                ratio = delta / (piv / joined / (1 + x))
                cases += 1
                worst = ratio if worst is None else min(worst, ratio)
    return cases, worst


def main():
    rng = random.Random(20261225)
    n_two, n_sl, worst_two, worst_sl = 0, 0, 0.0, 0.0
    for trial in range(24):
        n = rng.randrange(6, 10)
        ne = rng.randrange(n + 3, 15)
        edges = random_graph(rng, n, ne)
        subs = subsets(edges, n)
        for x in (0.1, 0.3, 0.6, 0.95):
            z = partition_function(subs, x)
            for _ in range(12):
                size = rng.choice([4, 6] if n >= 6 else [4])
                S = rng.sample(range(n), size)
                a1, z1, a2, z2 = S[:4]
                mask = sum(1 << v for v in S)
                if z.get(mask, 0.0) == 0.0:
                    continue
                num = sum(x ** k for bd, k, c in subs
                          if bd == mask and c[a1] == c[z1] and c[a2] == c[z2] and c[a1] != c[a2])
                lhs = num / z[mask]
                rhs = corr(z, [a1, z1]) * corr(z, [a2, z2]) * corr(z, S[4:]) / corr(z, S)
                n_two += 1
                worst_two = max(worst_two, lhs / rhs)
            # Simon-Lieb
            for _ in range(6):
                inside = set(rng.sample(range(n), rng.randrange(3, n)))
                lam = [e for e in edges if e[0] in inside and e[1] in inside]
                bdry = sorted({u for e in edges for u, v in (e, e[::-1]) if u in inside and v not in inside})
                interior = sorted(inside - set(bdry))
                if len(interior) < 2:
                    continue
                zl = partition_function(subsets(lam, n), x)
                p, q = rng.sample(interior, 2)
                lhs = corr(z, [p, q])
                rhs = corr(zl, [p, q]) + sum(corr(zl, [p, w]) * corr(z, [w, q]) for w in bdry)
                n_sl += 1
                worst_sl = max(worst_sl, lhs / rhs)
    line = ("two clusters: %d cases, largest left/right = %.12f\n"
            "Simon-Lieb:   %d cases, largest left/right = %.12f\n" % (n_two, worst_two, n_sl, worst_sl))
    line += "pivotal edge: %d cases, smallest left/right = %.12f\n" % pivotal(random.Random(20261226))
    print(line, end="")
    with open(sys.argv[1], "w") as f:
        f.write(line)


if __name__ == "__main__":
    main()
