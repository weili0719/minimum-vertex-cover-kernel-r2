"""Exact minimum vertex cover for a batch of small undirected graphs.

Reads the single batch file in /input and writes one answer per graph to
/output.  The cover size is n - alpha, where alpha is the size of a maximum
independent set.  Each connected component is handled by the cheapest exact
route that applies:

* bipartite components: Koenig's theorem, alpha = |V| - maximum matching;
* leaf and universal-vertex reductions, applied until neither applies;
* otherwise a Tomita-style branch-and-bound for a maximum clique of the
  complement graph, bounded by a greedy clique cover (colouring of the
  complement), over integer bitmasks.

Standard library only, no network.
"""

import os

BIT = [1 << i for i in range(64)]


def _matching_size(adj, left, comp):
    """Maximum bipartite matching; left is one colour class of comp."""
    match_r = {}
    matched_l = set()
    verts = []
    m = left
    while m:
        b = m & -m
        verts.append(b.bit_length() - 1)
        m ^= b
    for v in verts:  # greedy matching first
        nb = adj[v] & comp
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            if u not in match_r:
                match_r[u] = v
                matched_l.add(v)
                break

    def augment(v, seen):
        nb = adj[v] & comp
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            if u in seen:
                continue
            seen.add(u)
            if u not in match_r or augment(match_r[u], seen):
                match_r[u] = v
                return True
        return False

    for v in verts:
        if v not in matched_l and augment(v, set()):
            matched_l.add(v)
    return len(match_r)


def _alpha_search(adj, comp, regular):
    """Maximum independent set size of one component, by colouring B&B."""
    if regular:
        # Greedy clique-cover order: extract maximal cliques, always taking
        # a vertex with the most neighbours among the candidates.
        P = comp
        order = []
        while P:
            p = P
            bv = -1
            bd = -1
            while p:
                b = p & -p
                v = b.bit_length() - 1
                p ^= b
                d = (adj[v] & P).bit_count()
                if d > bd:
                    bd = d
                    bv = v
            q = P
            while q:
                if bv >= 0:
                    v = bv
                    bv = -1
                else:
                    p = q
                    v = -1
                    bd = -1
                    while p:
                        b = p & -p
                        u = b.bit_length() - 1
                        p ^= b
                        d = (adj[u] & q).bit_count()
                        if d > bd:
                            bd = d
                            v = u
                order.append(v)
                P &= ~BIT[v]
                q &= adj[v]
    else:
        # Complement degeneracy order, reversed.
        rem = comp
        seq = []
        while rem:
            p = rem
            bv = -1
            bd = -1
            while p:
                b = p & -p
                v = b.bit_length() - 1
                p ^= b
                d = (adj[v] & rem).bit_count()
                if d > bd:
                    bd = d
                    bv = v
            seq.append(bv)
            rem &= ~BIT[bv]
        order = seq[::-1]

    k = len(order)
    pos = [0] * 64
    for i, v in enumerate(order):
        pos[v] = i
    nadj = [0] * k
    for v in order:
        m = 0
        a = adj[v] & comp
        while a:
            b = a & -a
            a ^= b
            m |= BIT[pos[b.bit_length() - 1]]
        nadj[pos[v]] = m
    adj = nadj

    # Greedy minimum-degree independent set: the initial lower bound.
    P = (1 << k) - 1
    best = 0
    while P:
        p = P
        bv = -1
        bd = 99
        while p:
            b = p & -p
            v = b.bit_length() - 1
            p ^= b
            d = (adj[v] & P).bit_count()
            if d < bd:
                bd = d
                bv = v
        best += 1
        P &= ~(adj[bv] | BIT[bv])

    def expand(r, P, adj=adj):
        nonlocal best
        limit = best - r
        verts = []
        colors = []
        vappend = verts.append
        cappend = colors.append
        p = P
        color = 0
        while p:
            # One colour class of the complement = one clique here.
            color += 1
            q = p
            if color > limit:
                while q:
                    b = q & -q
                    v = b.bit_length() - 1
                    vappend(v)
                    cappend(color)
                    p &= ~b
                    q &= adj[v]
            else:
                while q:
                    b = q & -q
                    p &= ~b
                    q &= adj[b.bit_length() - 1]
        for i in range(len(verts) - 1, -1, -1):
            if r + colors[i] <= best:
                return
            v = verts[i]
            b = 1 << v
            new_p = P & ~adj[v] & ~b
            if new_p:
                expand(r + 1, new_p)
            elif r + 1 > best:
                best = r + 1
            P &= ~b

    expand(0, (1 << k) - 1)
    return best


def solve_graph(n, adj):
    """Exact minimum vertex cover size of one graph (adjacency bitmasks)."""
    alpha = 0
    remaining = (1 << n) - 1
    iso = 0
    for v in range(n):
        if adj[v] == 0:
            iso |= BIT[v]
    alpha += iso.bit_count()
    remaining &= ~iso

    while remaining:
        # Extract one component by BFS layers, checking bipartiteness.
        start = (remaining & -remaining).bit_length() - 1
        comp = BIT[start]
        color_a = comp
        color_b = 0
        frontier = comp
        bipartite = True
        while frontier:
            same = color_a if frontier & color_a else color_b
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                v = b.bit_length() - 1
                f ^= b
                if adj[v] & same:
                    bipartite = False
                nxt |= adj[v]
            nxt &= remaining & ~comp
            if frontier & color_a:
                color_b |= nxt
            else:
                color_a |= nxt
            comp |= nxt
            frontier = nxt
        remaining &= ~comp
        k = comp.bit_count()
        if k == 1:
            alpha += 1
            continue
        if bipartite:
            alpha += k - _matching_size(adj, color_a, comp)
            continue

        # Leaf / universal-vertex reductions.  A leaf can always be taken
        # into the independent set (removing it and its neighbour); a
        # universal vertex never needs to be (removing it alone).  Either
        # reduction can split the component, so push the rest back.
        leaf = -1
        universal = -1
        min_deg = 99
        max_deg = 0
        p = comp
        while p:
            b = p & -p
            v = b.bit_length() - 1
            p ^= b
            d = (adj[v] & comp).bit_count()
            if d < min_deg:
                min_deg = d
            if d > max_deg:
                max_deg = d
            if d == 1 and leaf < 0:
                leaf = v
            if d == k - 1:
                universal = v
        if leaf >= 0:
            alpha += 1
            remaining |= comp & ~(adj[leaf] | BIT[leaf])
            continue
        if universal >= 0:
            remaining |= comp & ~BIT[universal]
            continue

        alpha += _alpha_search(adj, comp, max_deg - min_deg <= 1)
    return n - alpha


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    idx = 1
    for _ in range(nums[0]):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        end = idx + 2 * m
        for j in range(idx, end, 2):
            u = nums[j]
            v = nums[j + 1]
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        idx = end
        answers.append(str(solve_graph(n, adj)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    try:
        fh = open("/output/" + out_name, "w")
    except FileNotFoundError:
        os.makedirs("/output", exist_ok=True)
        fh = open("/output/" + out_name, "w")
    with fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
