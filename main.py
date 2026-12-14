#!/usr/bin/env python3
"""Exact minimum vertex cover solver.

Reads one batch file from /input/<id>.in and writes one answer per graph
to /output/<id>.out.  If /input holds no batch file, falls back to
stdin/stdout.  Pure standard library, deterministic.

Method: tau(G) = |V| - alpha(G), so the program computes the size of a
maximum independent set.  Vertices are bits of Python integers, so every
neighbourhood operation is a single bigint AND/OR.  Per connected
component:

  * bipartite components are solved exactly by Koenig's theorem
    (alpha = |V| - size of a maximum matching, Kuhn's algorithm);
  * other components use branch-and-bound: a min-degree greedy
    independent set gives a lower bound, a greedy clique cover gives an
    upper bound (an independent set meets each clique at most once),
    degree-<=1 vertices are taken immediately, and branching picks a
    maximum-degree vertex among the lowest set bit and its neighbours
    (include it, or exclude it).
"""

import os
import sys

BIT = [1 << i for i in range(64)]


def greedy_independent(adj, cand):
    """Size of a min-degree greedy maximal independent set in cand."""
    bit = BIT
    count = 0
    while cand:
        best_v = -1
        best_d = 999
        c = cand
        while c:
            lsb = c & -c
            v = lsb.bit_length() - 1
            c ^= lsb
            d = (adj[v] & cand).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d == 0:
                    break
        count += 1
        cand &= ~(adj[best_v] | bit[best_v])
    return count


def clique_cover(adj, cand, limit):
    """Greedy clique-cover size of cand; stops early once above limit.

    Each clique is grown by repeatedly taking the lowest remaining
    candidate and intersecting the candidate pool with its neighbourhood.
    """
    remaining = cand
    count = 0
    while remaining:
        count += 1
        if count > limit:
            return count
        avail = remaining
        while avail:
            lsb = avail & -avail
            v = lsb.bit_length() - 1
            remaining &= ~lsb
            avail &= adj[v]
            avail &= remaining
    return count


def bipartite_alpha(adj, cand, left_mask):
    """alpha of a bipartite component via maximum matching (Koenig)."""
    left = []
    c = left_mask
    while c:
        lsb = c & -c
        left.append(lsb.bit_length() - 1)
        c ^= lsb
    neighbours = [None] * 64
    for u in left:
        lst = []
        nbrs = adj[u] & cand
        while nbrs:
            lsb = nbrs & -nbrs
            lst.append(lsb.bit_length() - 1)
            nbrs ^= lsb
        neighbours[u] = lst
    left.sort(key=lambda u: len(neighbours[u]))
    match_right = [-1] * 64
    seen = [0] * 64
    stamp = [0]

    def augment(u):
        for w in neighbours[u]:
            if seen[w] == stamp[0]:
                continue
            seen[w] = stamp[0]
            if match_right[w] < 0 or augment(match_right[w]):
                match_right[w] = u
                return True
        return False

    matching = 0
    for u in left:
        stamp[0] += 1
        if augment(u):
            matching += 1
    return cand.bit_count() - matching


def component_alpha(adj, cand, colour0):
    """Exact alpha of one connected component (cand = its vertex mask).

    colour0 is one side of the BFS 2-colouring from component extraction;
    it is a valid bipartition iff no edge has both ends on the same side.
    """
    if cand & (cand - 1) == 0:
        return 1  # single vertex
    # Bipartite check with early exit on the first monochromatic edge.
    side = colour0 & cand
    bipartite = True
    for part in (side, cand & ~side):
        c = part
        while c:
            lsb = c & -c
            v = lsb.bit_length() - 1
            c ^= lsb
            if adj[v] & part:
                bipartite = False
                break
        if not bipartite:
            break
    if bipartite:
        return bipartite_alpha(adj, cand, side)

    bits = BIT
    best = [greedy_independent(adj, cand)]
    if clique_cover(adj, cand, best[0]) <= best[0]:
        return best[0]

    def search(cand, cur):
        while True:
            if not cand:
                if cur > best[0]:
                    best[0] = cur
                return
            slack = cur + cand.bit_count() - best[0]
            if slack <= 0:
                return
            # The clique-cover bound only pays for itself when the
            # remaining slack is small enough that it can prune.
            if slack <= 10 and cur + clique_cover(adj, cand, best[0] - cur) <= best[0]:
                return
            # Branch vertex: maximum degree among the lowest set bit and
            # its neighbours; a degree-<=1 vertex there is taken at once
            # (some maximum independent set contains it).
            lsb = cand & -cand
            pool = (adj[lsb.bit_length() - 1] & cand) | lsb
            branch_v = -1
            branch_d = -1
            leaf = -1
            c = pool
            while c:
                bit = c & -c
                v = bit.bit_length() - 1
                c ^= bit
                d = (adj[v] & cand).bit_count()
                if d <= 1:
                    leaf = v
                    break
                if d > branch_d:
                    branch_d = d
                    branch_v = v
            if leaf >= 0:
                cur += 1
                cand &= ~(adj[leaf] | bits[leaf])
                continue
            break
        branch_bit = bits[branch_v]
        search(cand & ~(adj[branch_v] | branch_bit), cur + 1)
        search(cand & ~branch_bit, cur)

    search(cand, 0)
    return best[0]


def graph_alpha(adj, universe):
    """Exact alpha of the graph given by adjacency masks over universe."""
    total = 0
    rest = universe
    while rest:
        first = rest & -rest
        comp = first
        frontier = first
        colour0 = first
        parity = 0
        while frontier:
            nbrs = 0
            f = frontier
            while f:
                lsb = f & -f
                nbrs |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = nbrs & rest & ~comp
            comp |= frontier
            parity ^= 1
            if parity == 0:
                colour0 |= frontier
        rest &= ~comp
        total += component_alpha(adj, comp, colour0)
    return total


def solve_batch(data):
    """Solve one batch (bytes) and return the output text."""
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    t = nums[0]
    idx = 1
    bit = BIT
    out = []
    for _ in range(t):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        us = nums[idx:idx + 2 * m:2]
        vs = nums[idx + 1:idx + 2 * m:2]
        idx += 2 * m
        adj = [0] * 41
        for u, v in zip(us, vs):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        # Vertex labels may be 0-based or 1-based.  A label equal to n
        # forces 1-based; otherwise the 0-based universe gives the same
        # cover size (the labelling is then just a renaming plus the
        # same number of isolated vertices).
        if m and (n in us or n in vs):
            universe = ((1 << (n + 1)) - 1) ^ 1
        else:
            universe = (1 << n) - 1
        out.append(str(n - graph_alpha(adj, universe)))
    return "\n".join(out) + "\n"


def main():
    try:
        names = sorted(name for name in os.listdir("/input")
                       if name.endswith(".in"))
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join("/input", name), "rb") as fh:
            result = solve_batch(fh.read())
        os.makedirs("/output", exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join("/output", out_name), "w") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.write(solve_batch(data))


if __name__ == "__main__":
    main()
