"""Check of the bound and the parity rule in the proof for the graph with long vertical paths.

The piece used has columns -2..2 and rows -1..2; the vertical edge from (k, h) to (k, h+1), h >= 0, is a
path of 3|k|+1 edges. A path is in an even set entirely or not at all, so it is treated as one edge of that
length. All subgraphs with a given set of odd vertices are listed, and for each path with k != 0 the
probability that it is used is compared with x**|k|, for five source sets and three values of x.
"""
K, LOW, HIGH = 2, -1, 2
verts = [(a, b) for a in range(-K, K + 1) for b in range(LOW, HIGH + 1)]
edges = []                                  # (u, v, length, (column, height) of a long path or None)
for a, b in verts:
    if a < K:
        edges.append(((a, b), (a + 1, b), 1, None))
    if b < HIGH:
        edges.append(((a, b), (a, b + 1), 3 * abs(a) + 1 if b >= 0 else 1, (a, b) if b >= 0 else None))

parent = {verts[0]: None}                   # spanning tree
stack, tree = [verts[0]], set()
while stack:
    u = stack.pop()
    for i, (p, q, *_) in enumerate(edges):
        if u in (p, q):
            w = q if u == p else p
            if w not in parent:
                parent[w] = (u, i)
                tree.add(i)
                stack.append(w)


def path_to_root(v):
    mask = 0
    while parent[v]:
        v, i = parent[v]
        mask ^= 1 << i
    return mask


cycles = [(1 << i) | (path_to_root(p) ^ path_to_root(q))
          for i, (p, q, *_) in enumerate(edges) if i not in tree]
span = [0]
for c in cycles:
    span += [s ^ c for s in span]
paths = {key: i for i, (_, _, _, key) in enumerate(edges) if key is not None}
print(f"{len(edges)} edges, {len(span)} configurations for each source set")

sources = {
    "no sources": [],
    "top and bottom, middle": [(0, HIGH), (0, LOW)],
    "top and bottom, corner": [(K, HIGH), (K, LOW)],
    "four sources": [(-K, HIGH), (K, HIGH), (K, LOW), (0, LOW)],
    "right side": [(K, 1), (K, 0)],
}
failures = 0
for name, A in sources.items():
    base = 0
    for v in A:
        base ^= path_to_root(v)
    for x in (0.2, 0.7, 0.97):
        total, used, wrong_parity = 0.0, {key: 0.0 for key in paths}, 0
        for s in span:
            conf = s ^ base
            length = sum(edges[i][2] for i in range(len(edges)) if conf >> i & 1)
            w = x ** length
            total += w
            parity = {0: 0, 1: 0}
            for (k, h), i in paths.items():
                if conf >> i & 1:
                    used[(k, h)] += w
                    parity[h] ^= 1
            for h in (0, 1):
                wrong_parity += parity[h] != sum(1 for v in A if v[1] > h) % 2
        over = [key for key in paths if key[0] and used[key] / total > x ** abs(key[0]) + 1e-12]
        failures += len(over) + wrong_parity
        worst = max(used[key] / total / x ** abs(key[0]) for key in paths if key[0])
        print(f"{name:24s} x={x}: parity violations {wrong_parity}, paths over the bound {len(over)}, "
              f"largest probability/bound {worst:.3f}")
print("all checks passed" if not failures else f"{failures} failures")
