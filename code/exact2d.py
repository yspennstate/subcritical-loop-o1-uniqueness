"""Exact values for the loop O(1) model with two sources in the box [-N,N]^2 (free boundary).

P^A(e in eta) - P^0(e in eta) = x/(1-x^2) * ( <s_A s_u s_v>/<s_A> - <s_u s_v> ),   e = uv,  x = tanh(beta),
with <.> the Ising expectation in the box.  The correlations are computed by a transfer matrix, column by
column, with rescaling.  e is the vertical edge from (0,y) to (0,y+1).

usage: python exact2d.py OUT.json
"""
import ctypes
import json
import math
import sys

import numpy as np

if sys.platform == "win32":
    k = ctypes.windll.kernel32
    k.GetCurrentProcess.restype = ctypes.c_void_p
    k.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
    k.SetPriorityClass(k.GetCurrentProcess(), 0x4000)


def spins(L):
    idx = np.arange(1 << L, dtype=np.uint32)
    return [(1 - 2 * ((idx >> i) & 1).astype(np.int8)).astype(np.int8) for i in range(L)]


class Box:
    def __init__(self, N, beta):
        self.N, self.L, self.beta = N, 2 * N + 1, beta
        self.s = spins(self.L)
        inner = np.zeros(1 << self.L, dtype=np.float64)
        for i in range(self.L - 1):
            inner += self.s[i] * self.s[i + 1]
        self.vert = np.exp(beta * inner)

    def hop(self, v):
        """multiply by the matrix prod_rows exp(beta s s') between two columns"""
        p, m = math.exp(self.beta), math.exp(-self.beta)
        for i in range(self.L):
            w = v.reshape(1 << (self.L - 1 - i), 2, 1 << i)
            a = w[:, 0, :].copy()
            b = w[:, 1, :]
            w[:, 0, :] = p * a + m * b
            w[:, 1, :] = m * a + p * b
        return v

    def half(self, inserts, columns, last_weights):
        """transfer the vector through the given columns; returns (vector, log of the factored out norm)"""
        by_col = {}
        for c, r in inserts:
            by_col.setdefault(c, []).append(r)
        v = np.ones(1 << self.L, dtype=np.float64)
        logz = 0.0
        for n, c in enumerate(columns):
            if n:
                v = self.hop(v)
            if last_weights or n < len(columns) - 1:
                v *= self.vert
                for r in by_col.get(c, []):
                    v *= self.s[r + self.N]
            norm = np.max(np.abs(v))
            v /= norm
            logz += math.log(norm)
        return v, logz

    def middle(self, sources):
        """the weight of the configurations of column 0 with the given spins inserted, up to a positive factor"""
        left, a = self.half(sources, list(range(-self.N, 1)), True)
        right, b = self.half(sources, list(range(self.N, -1, -1)), False)
        return left * right, a + b


def effects(box, m0, mA, rows):
    """P^A - P^0 for the vertical edges from (0,y) to (0,y+1), y in rows"""
    x = math.tanh(box.beta)
    w0, wA = m0[0], mA[0]
    z0, zA = w0.sum(), wA.sum()
    out = []
    for y in rows:
        f = box.s[y + box.N] * box.s[y + box.N + 1]
        out.append(float(x / (1 - x * x) * (np.dot(wA, f) / zA - np.dot(w0, f) / z0)))
    return out


def main():
    out = {"opposite": {}, "same_side": {}, "profile": {}}
    for beta in (0.2, 0.3, 0.35):
        opp = out["opposite"].setdefault("%.2f" % beta, [])
        same = out["same_side"].setdefault("%.2f" % beta, [])
        for N in range(1, 11):
            box = Box(N, beta)
            m0 = box.middle([])
            mA = box.middle([(-N, 0), (N, 0)])
            mB = box.middle([(-N, 0), (-N, 1)])
            opp.append([N, effects(box, m0, mA, [0])[0]])
            same.append([N, effects(box, m0, mB, [0])[0]])
            if beta == 0.3 and N in (4, 7, 10):
                ys = list(range(-N, N))
                out["profile"][str(N)] = [[y + 0.5, e] for y, e in zip(ys, effects(box, m0, mA, ys))]
            print("beta %.2f N %2d opposite %.6e same side %.6e" % (beta, N, opp[-1][1], same[-1][1]), flush=True)
            with open(sys.argv[1], "w") as f:
                json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
