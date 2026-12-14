"""Exact minimum vertex cover for batches of small graphs (N <= 40).

Reads the single batch file from the input directory (MAKEFUN_INPUT_DIR,
falling back to /input) and writes one answer per graph to the matching
file in the output directory (MAKEFUN_OUTPUT_DIR, falling back to /output).

Method, per connected component (adjacency as integer bitmasks, so repeated
or reversed edge lines collapse for free):
  * bipartite component -> Koenig: cover size = maximum matching size
    (a tree is settled by the reductions below instead);
  * otherwise cover = |V| - alpha, with alpha (maximum independent set)
    found by branch-and-bound: isolated/leaf vertices are taken into the
    independent set, degree-2 vertices are folded (or taken, in a
    triangle), a greedy incumbent plus a clique-cover bound prune the
    search, and otherwise we branch on a maximum-degree vertex.
"""

from os import environ, listdir


def matching_size(adj, left, right):
    """Maximum bipartite matching size (greedy seed + augmenting paths)."""
    match_r = [-1] * 40  # right vertex -> left vertex (labels are < 40)
    # Greedy pass: match each left vertex to a free neighbour if possible.
    unmatched = []
    size = 0
    m = left
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        nb = adj[v] & right
        while nb:
            c = nb & -nb
            u = c.bit_length() - 1
            if match_r[u] < 0:
                match_r[u] = v
                size += 1
                break
            nb ^= c
        else:
            unmatched.append(v)

    def augment(v, seen):
        nb = adj[v] & right
        while nb:
            c = nb & -nb
            u = c.bit_length() - 1
            nb ^= c
            if seen[u]:
                continue
            seen[u] = 1
            w = match_r[u]
            if w < 0 or augment(w, seen):
                match_r[u] = v
                return True
        return False

    for v in unmatched:
        if augment(v, bytearray(40)):
            size += 1
    return size


def greedy_alpha(adj, mask):
    """Lower bound on alpha: take vertices in increasing-degree order
    whenever none of their neighbours is taken yet."""
    order = []
    m = mask
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        order.append(((adj[v] & mask).bit_count(), v))
    order.sort()
    cnt = 0
    blocked = 0
    for _, v in order:
        bit = 1 << v
        if not blocked & bit:
            cnt += 1
            blocked |= bit | adj[v]
    return cnt


def cover_bound(adj, mask, limit):
    """Upper bound on alpha: greedy partition into cliques.

    An independent set meets each clique at most once, so the number of
    cliques bounds alpha.  Aborts early once the count passes limit (the
    bound then cannot prune anyway).
    """
    cnt = 0
    m = mask
    while m:
        cnt += 1
        if cnt > limit:
            return cnt
        b = m & -m
        m ^= b
        cand = adj[b.bit_length() - 1] & m
        while cand:
            b = cand & -cand
            m ^= b
            cand &= adj[b.bit_length() - 1]
    return cnt


def alpha(adj, mask, plain=False):
    """Size of a maximum independent set in the subgraph induced by mask.

    Branch-and-bound: reductions (isolated/leaf, degree-2 folding), a
    greedy incumbent, and pruning by the clique-cover bound.  For small
    or very dense components the bound costs more than it saves, so the
    caller can ask for plain branch-and-reduce instead.
    """
    best = 0 if plain else greedy_alpha(adj, mask)

    def search(adj, mask, cur):
        nonlocal best
        copied = False
        while True:
            if not mask:
                if cur > best:
                    best = cur
                return
            # One scan: find a reducible vertex, else the max-degree vertex.
            best_v = -1
            best_d = -1
            reduced = False
            m = mask
            while m:
                b = m & -m
                v = b.bit_length() - 1
                m ^= b
                nb = adj[v] & mask
                d = nb.bit_count()
                if d <= 1:
                    # Isolated vertex, or leaf: some maximum independent
                    # set contains v; take it, drop v and its neighbour.
                    cur += 1
                    mask &= ~(b | nb)
                    reduced = True
                    break
                if d == 2:
                    a = (nb & -nb).bit_length() - 1
                    c = (nb ^ (1 << a)).bit_length() - 1
                    if (adj[a] >> c) & 1:
                        # Degree-2 vertex in a triangle: some maximum
                        # independent set contains v; drop all three.
                        cur += 1
                        mask &= ~(b | nb)
                        reduced = True
                        break
                    # Folding: merge v and its two non-adjacent neighbours
                    # into one vertex (reusing v's label) joined to all
                    # their other neighbours; alpha grows by exactly one.
                    # Adjacency is copied before mutating so sibling
                    # branches keep the unfolded graph.
                    if not copied:
                        adj = adj.copy()
                        copied = True
                    merged = (adj[a] | adj[c]) & mask & ~(b | nb)
                    drop = (1 << a) | (1 << c)
                    s = merged
                    while s:
                        x = s & -s
                        s ^= x
                        adj[x.bit_length() - 1] = (adj[x.bit_length() - 1]
                                                   | b) & ~drop
                    adj[v] = merged
                    adj[a] = adj[c] = 0
                    cur += 1
                    mask &= ~drop
                    reduced = True
                    break
                if d > best_d:
                    best_d = d
                    best_v = v
            if not reduced:
                break
        if not plain and cur + cover_bound(adj, mask, best - cur) <= best:
            return
        bit = 1 << best_v
        search(adj, mask & ~(bit | adj[best_v]), cur + 1)
        search(adj, mask ^ bit, cur)

    search(adj, mask, 0)
    return best


def component_cover(adj, comp):
    """Minimum vertex cover size of one connected component."""
    k = comp.bit_count()
    if k == 1:
        return 0
    # Two-colour by BFS levels (bitmask frontier); a neighbour inside the
    # current colour class means the component is not bipartite.
    seed = comp & -comp
    colour = [seed, 0]
    seen = seed
    frontier = seed
    parity = 0
    bipartite = True
    deg_sum = 0
    while frontier:
        nxt = 0
        f = frontier
        while f:
            b = f & -f
            v = b.bit_length() - 1
            nxt |= adj[v]
            deg_sum += (adj[v] & comp).bit_count()
            f ^= b
        nxt &= comp
        if nxt & colour[parity]:
            bipartite = False
            break
        frontier = nxt & ~seen
        seen |= frontier
        parity ^= 1
        colour[parity] |= frontier
    if bipartite:
        if deg_sum == 2 * (k - 1):
            # A tree: leaf/folding reductions settle it directly.
            return k - alpha(adj, comp, plain=True)
        # Koenig's theorem: cover size = maximum matching size.
        left, right = colour
        if left.bit_count() > right.bit_count():
            left, right = right, left
        return matching_size(adj, left, right)
    # Colouring broke early, so deg_sum is partial; finish the count.
    m = comp & ~seen
    while m:
        b = m & -m
        deg_sum += (adj[b.bit_length() - 1] & comp).bit_count()
        m ^= b
    plain = k <= 20 or deg_sum * 5 > 2 * k * (k - 1)
    return k - alpha(adj, comp, plain)


def solve_graph(n, adj):
    remaining = (1 << n) - 1
    total = 0
    while remaining:
        seed = remaining & -remaining
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & remaining & ~comp
            comp |= frontier
        remaining &= ~comp
        total += component_cover(adj, comp)
    return total


def main():
    in_dir = environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = min(n for n in listdir(in_dir) if n.endswith(".in"))
    with open(in_dir + "/" + name, "rb") as fh:
        nums = list(map(int, fh.read().split()))
    answers = []
    pos = 1
    for _ in range(nums[0]):
        n = nums[pos]
        m = nums[pos + 1]
        pos += 2
        adj = [0] * n
        seg = nums[pos:pos + 2 * m]
        pos += 2 * m
        for u, v in zip(seg[::2], seg[1::2]):
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(solve_graph(n, adj)))
    with open(out_dir + "/" + name[:-3] + ".out", "w") as fh:
        fh.write("\n".join(answers) + "\n")


main()
