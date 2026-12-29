"""Exact checks for an even number of lines of sources, on small tori.

Graph: (Z/L) x (Z/W), L even. Sources A = whole lines, an even number of them.
pi = parity of the open edges between two consecutive times (the same for every pair).
  (1) pi does not depend on the time;
  (2) P(pi = i) >= x^{kL/2} / (2 <s_A>)                         (dimer set plus even sets)
  (3) <s_A> <= r^{kL/2},  r = sum over v != 0 of <s_0 s_v>       (Gaussian inequality)
  (4) Z_i(A ^ {u,v}) / Z_i(A) <= the transfer matrix bound with a = time distance
  (5) P(u <-> v, pi = i) Z(A) Z(0) <= Z_i(A^uv) Z_0(uv) + Z_{1-i}(A^uv) Z_1(uv) + Z_i(A) Z_1(0)
Z_i(B) is the sum of x^{|eta|} over eta with boundary B and pi = i at the slice used.
All sums run over every edge set with the given boundary.
"""
import importlib.util
import math
import os

_spec = importlib.util.spec_from_file_location(
    "lines", os.path.join(os.path.dirname(os.path.abspath(__file__)), "check_line_sources.py"))
lines_mod = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(lines_mod)
torus, solutions, clusters = lines_mod.torus, lines_mod.solutions, lines_mod.clusters


def run(L, W, x, F):
    n = L * W
    idx, edges = torus(L, W)
    k = len(F)
    A = 0
    for t in range(L):
        for y in F:
            A ^= 1 << idx(t, y)
    cut = [sum(1 << e for e, (_, _, t, along) in enumerate(edges) if along and t == s) for s in range(L)]
    weight = [x ** i for i in range(len(edges) + 1)]
    cache = {}

    def Z(B, s):
        """(Z_0, Z_1) for boundary B with pi read at the slice s."""
        if (B, s) not in cache:
            acc = [0.0, 0.0]
            for eta in solutions(n, edges, B):
                acc[bin(eta & cut[s]).count("1") & 1] += weight[bin(eta).count("1")]
            cache[(B, s)] = acc
        return cache[(B, s)]

    # (1), and the joint law of pi and connections
    ZA = [0.0, 0.0]
    join = [dict(), dict()]
    for eta in solutions(n, edges, A):
        p = bin(eta & cut[0]).count("1") & 1
        assert all(bin(eta & c).count("1") & 1 == p for c in cut)
        w = weight[bin(eta).count("1")]
        ZA[p] += w
        lab = clusters(n, edges, eta)
        for u in range(n):
            for v in range(u + 1, n):
                if lab[u] == lab[v]:
                    join[p][(u, v)] = join[p].get((u, v), 0.0) + w
    Ze = sum(Z(0, 0))
    sA = sum(ZA) / Ze
    r = sum(sum(Z((1 << 0) ^ (1 << v), 0)) / Ze for v in range(1, n))
    low = x ** (k * L / 2) / (2 * sA)
    p1 = ZA[1] / sum(ZA)
    assert min(p1, 1 - p1) >= low * (1 - 1e-12), (p1, low)
    assert sA <= r ** (k * L / 2) * (1 + 1e-12), (sA, r)

    worst4 = worst5 = 0.0
    dim = 2 ** W
    # transfer matrix of one time slice, for the norms in (4)
    beta = math.atanh(x)
    states = [[1 if (m >> y) & 1 == 0 else -1 for y in range(W)] for m in range(dim)]

    def H(s):
        return sum(s[y] * s[(y + 1) % W] for y in range(W))

    T = [[math.exp(beta * (H(a) / 2 + sum(p * q for p, q in zip(a, b)) + H(b) / 2)) for b in states]
         for a in states]
    v = [1.0] * dim
    for _ in range(400):
        w = [sum(T[i][j] * v[j] for j in range(dim)) for i in range(dim)]
        lam_T = math.sqrt(sum(c * c for c in w) / sum(c * c for c in v))
        norm = math.sqrt(sum(c * c for c in w))
        v = [c / norm for c in w]

    def trace_power(mat, m):
        out = [[float(i == j) for j in range(dim)] for i in range(dim)]
        for _ in range(m):
            out = [[sum(out[i][q] * mat[q][j] for q in range(dim)) for j in range(dim)] for i in range(dim)]
        return sum(out[i][i] for i in range(dim))

    for u in range(n):
        for v2 in range(u + 1, n):
            tu, tv = u // W, v2 // W
            d = abs(tu - tv)
            a = min(d, L - d)
            start, end = (tu, tv) if (tv - tu) % L == a else (tv, tu)
            # the slice used: just before the earlier point
            s = (start - 1) % L
            B = A ^ (1 << u) ^ (1 << v2)
            for i in (0, 1):
                ratio = Z(B, s)[i] / Z(A, s)[i]
                if a >= 1:
                    # ||T||^2 lam^{a-1} dim^{(a+1)/L} (Tr M_i^L)^{-(a+1)/L}, with lam <= <s_A>^{1/L} (tr T^L)^{1/L}
                    trT = trace_power(T, L)
                    TrMi = Z(A, s)[i] / Ze * trT
                    lam = (sA * trT) ** (1 / L)
                    bound = lam_T ** 2 * lam ** (a - 1) * dim ** ((a + 1) / L) * TrMi ** (-(a + 1) / L)
                else:
                    trT = trace_power(T, L)
                    TrMi = Z(A, s)[i] / Ze * trT
                    bound = lam_T * dim ** (1 / L) * TrMi ** (-1 / L)
                assert ratio <= bound * (1 + 1e-9), (u, v2, i, ratio, bound)
                worst4 = max(worst4, ratio / bound)
                uv = (1 << u) ^ (1 << v2)
                rhs = Z(B, s)[i] * Z(uv, s)[0] + Z(B, s)[1 - i] * Z(uv, s)[1] + Z(A, s)[i] * Z(0, s)[1]
                lhs = join[i].get((u, v2), 0.0) * Ze
                assert lhs <= rhs * (1 + 1e-12), (u, v2, i, lhs, rhs)
                worst5 = max(worst5, lhs / rhs)
    print(f"L={L} W={W} x={x} lines={F}: P(pi=1)={p1:.6f} >= {low:.2e}; <s_A>={sA:.4e} <= {r ** (k * L / 2):.4e}; "
          f"max lhs/rhs (4) {worst4:.4f} (5) {worst5:.4f}")


if __name__ == "__main__":
    for x in (0.05, 0.15, 0.35):
        run(4, 3, x, [0, 1])
    for x in (0.05, 0.35):
        run(4, 4, x, [0, 2])
        run(6, 3, x, [0, 1])
