"""Exact checks of the two inequalities behind the line-of-sources theorem, on small tori.

Graph: (Z/L) x (Z/W), L even. Sources A = the whole line y = 0, or three lines.
  (1) parity of the open edges between times 0 and 1 is 0 or 1 with probability 1/2 each;
  (2) mu[u <-> v in eta] <= <s_u s_v> <s_{A ^ {u,v}}> / <s_A>          (switching lemma)
  (3) <s_{A ^ {u,v}}> / <s_A> <= 2^{2W/L} <s_A>^{-2/L} <= 2^{2W/L} x^{-k}   (Hoelder, Griffiths)
Spin correlations are computed by brute force over spins, loop probabilities by
running through every edge set with the given boundary.
"""
import itertools
import math


def torus(L, W):
    idx = lambda t, y: (t % L) * W + (y % W)
    edges = []
    for t in range(L):
        for y in range(W):
            edges.append((idx(t, y), idx(t + 1, y), t, True))
            edges.append((idx(t, y), idx(t, y + 1), t, False))
    return idx, edges


def spin_sums(n, edges, x):
    """Z(B) = sum over spins of s_B prod (1 + x s_a s_b), for every B as a bit mask (Walsh transform)."""
    weight = []
    for s in range(1 << n):
        w = 1.0
        for a, b, _, _ in edges:
            w *= 1 + x if ((s >> a) ^ (s >> b)) & 1 == 0 else 1 - x
        weight.append(w)
    h = 1
    while h < len(weight):
        for i in range(0, len(weight), 2 * h):
            for j in range(i, i + h):
                a, b = weight[j], weight[j + h]
                weight[j], weight[j + h] = a + b, a - b
        h *= 2
    return weight


def solutions(n, edges, src):
    """Every edge set with odd-degree vertex set src: one solution plus the cycle space."""
    basis = {}          # pivot vertex bit -> (boundary mask, edge mask)
    cycles = []
    for e, (a, b, _, _) in enumerate(edges):
        v, m = (1 << a) ^ (1 << b), 1 << e
        while v:
            p = v.bit_length() - 1
            if p not in basis:
                basis[p] = (v, m)
                break
            v ^= basis[p][0]
            m ^= basis[p][1]
        else:
            cycles.append(m)
    v, m = src, 0
    while v:
        p = v.bit_length() - 1
        v ^= basis[p][0]
        m ^= basis[p][1]
    out = [m]
    for c in cycles:
        out += [o ^ c for o in out]
    return out


def clusters(n, edges, eta):
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    e = 0
    while eta:
        if eta & 1:
            a, b = edges[e][0], edges[e][1]
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[ra] = rb
        eta >>= 1
        e += 1
    return [find(a) for a in range(n)]


def run(L, W, x, lines):
    n = L * W
    idx, edges = torus(L, W)
    A = 0
    for t in range(L):
        for y in lines:
            A ^= 1 << idx(t, y)
    Z = spin_sums(n, edges, x)
    sA = Z[A] / Z[0]
    k = len(lines)
    bound = 2 ** (2 * W / L) * x ** (-k)
    middle = 2 ** (2 * W / L) * sA ** (-2 / L)
    worst_ratio = 0.0
    for u in range(n):
        for v in range(u + 1, n):
            worst_ratio = max(worst_ratio, Z[A ^ (1 << u) ^ (1 << v)] / Z[A])
    assert worst_ratio <= middle * (1 + 1e-12) <= bound * (1 + 1e-9), (worst_ratio, middle, bound)

    cut = sum(1 << e for e, (_, _, t, along) in enumerate(edges) if along and t == 0)
    total = odd = 0.0
    join = [[0.0] * n for _ in range(n)]
    for eta in solutions(n, edges, A):
        w = x ** bin(eta).count("1")
        total += w
        odd += w * (bin(eta & cut).count("1") & 1)
        lab = clusters(n, edges, eta)
        for u in range(n):
            for v in range(u + 1, n):
                if lab[u] == lab[v]:
                    join[u][v] += w
    worst_join = 0.0
    for u in range(n):
        for v in range(u + 1, n):
            rhs = Z[(1 << u) ^ (1 << v)] / Z[0] * Z[A ^ (1 << u) ^ (1 << v)] / Z[A]
            lhs = join[u][v] / total
            assert lhs <= rhs * (1 + 1e-12), (u, v, lhs, rhs)
            worst_join = max(worst_join, lhs / rhs)
    assert abs(odd / total - 0.5) < 1e-9, odd / total
    print(f"L={L} W={W} x={x} lines={lines}: P(odd)={odd / total:.12f}  "
          f"max ratio {worst_ratio:.4f} <= {middle:.4f} <= {bound:.4f}  max lhs/rhs in (2) {worst_join:.4f}")


if __name__ == "__main__":
    for L, W in [(4, 3), (6, 3), (4, 4)]:
        for x in (0.15, 0.35, 0.7):
            run(L, W, x, [0])
    run(4, 4, 0.35, [0, 1, 2])
