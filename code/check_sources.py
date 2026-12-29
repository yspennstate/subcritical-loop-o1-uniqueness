"""Exact marginals for a line of sources in square boxes, by a column-by-column transfer computation.

The sources are the vertices of the middle row.  The two boundary conditions are the
two dimer configurations; the number printed is the probability of the central line
edge under each of them, and the difference.

Writes check_sources.txt next to this file.
"""
import math
import pathlib

import numpy as np

OUT = []


def say(s):
    print(s)
    OUT.append(s)


def partition(w, h, x, odd, forced=None):
    """Sum of x^|eta| over subgraphs of the grid whose odd set is `odd`; `forced` must be used."""
    size = 1 << h
    z = np.zeros((2, size))  # index 0: bit carried up from the vertex below; 1: right-edge bits
    z[0, 0] = 1.0
    states = np.arange(size)
    logz = 0.0
    for i in range(w):
        for j in range(h):
            bit = 1 << j
            left = (states >> j) & 1
            new = np.zeros((2, size))
            want = 1 if (i, j) in odd else 0
            for below in (0, 1):
                for r in (0, 1):
                    if r and i == w - 1:
                        continue
                    for u in (0, 1):
                        if u and j == h - 1:
                            continue
                        if forced == ((i, j), (i + 1, j)) and not r:
                            continue
                        ok = ((left + below + r + u) & 1) == want
                        src = states[ok]
                        dst = (src & ~bit) | (r << j)
                        np.add.at(new[u], dst, z[below, src] * x ** (r + u))
            z = new
        total = z.sum()
        z /= total
        logz += math.log(total)
    return logz + math.log(z[0, 0])


def marginal(size, x, phase):
    w = h = size
    row = h // 2
    odd = {(i, row) for i in range(w)}
    if phase == 1:
        odd -= {(0, row), (w - 1, row)}
    c = w // 2 - 1
    if c % 2:
        c -= 1
    e = ((c, row), (c + 1, row))
    return math.exp(partition(w, h, x, odd, forced=e) - partition(w, h, x, odd))


say("")
say("size x P(phase0) P(phase1) difference")
for x in (0.05, 0.15, 0.25, 0.35, 0.50, 0.65, 0.80):
    for size in (4, 6, 8, 10, 12, 14):
        p0 = marginal(size, x, 0)
        p1 = marginal(size, x, 1)
        say("%2d %.2f %.6f %.6f %.6f" % (size, x, p0, p1, p0 - p1))
pathlib.Path(__file__).with_suffix(".txt").write_text("\n".join(OUT) + "\n", encoding="utf-8")
