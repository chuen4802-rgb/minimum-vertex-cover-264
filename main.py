"""Exact minimum vertex cover sizes for a batch of small undirected graphs.

Reads the batch from the single .in file in $MAKEFUN_INPUT_DIR (falling back
to /input) and writes one answer per line to the matching .out file in
$MAKEFUN_OUTPUT_DIR (falling back to /output).  With no input file present it
reads standard input and writes standard output instead, so the public
sample can be checked directly.

Method: a minimum vertex cover is the complement of a maximum independent
set, so each graph is split into connected components and every component's
independence number is found exactly.  Vertices of degree at most one are
taken at once (some maximum independent set contains each leaf), and a
remainder of maximum degree at most two is a union of paths and cycles,
counted directly.  Otherwise a greedy independent set gives a lower bound
and a greedy clique cover an upper bound; when they meet the component is
done.  Small or sparse remainders go to a bitmask branch and bound that
branches on a maximum-degree vertex, pruned by the clique-cover bound.
Larger remainders are solved as a maximum clique in the complement graph
with a Tomita-style colouring bound (an independent set here is a clique
there, and a clique cover here is a colouring there).
"""

import os

BIT = tuple(1 << i for i in range(40))


def clique_cover_bound(adj, rem):
    """Upper bound on the independence number: greedy partition into cliques.

    An independent set meets each clique in at most one vertex, so the
    number of cliques in any clique cover bounds its size.
    """
    classes = 0
    left = rem
    while left:
        classes += 1
        avail = left
        while avail:
            lsb = avail & -avail
            left ^= lsb
            avail &= adj[lsb.bit_length() - 1]
    return classes


def greedy_independent(adj, rem):
    """Size of a greedy independent set: repeatedly take a vertex of
    minimum remaining degree."""
    size = 0
    while rem:
        best_v = -1
        best_d = 100
        m = rem
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & rem).bit_count()
            if d < best_d:
                best_d = d
                best_v = v
                if d == 0:
                    break
        size += 1
        rem &= ~(BIT[best_v] | adj[best_v])
    return size


def paths_and_cycles(adj, rem):
    """Independence number of a graph of maximum degree at most two."""
    total = 0
    while rem:
        lsb = rem & -rem
        comp = 0
        frontier = lsb
        while frontier:
            comp |= frontier
            nxt = 0
            m = frontier
            while m:
                b = m & -m
                m ^= b
                nxt |= adj[b.bit_length() - 1]
            frontier = nxt & rem & ~comp
        rem &= ~comp
        n = comp.bit_count()
        # A cycle has every degree equal to two; a path has an endpoint.
        m = comp
        is_cycle = True
        while m:
            b = m & -m
            m ^= b
            if (adj[b.bit_length() - 1] & comp).bit_count() != 2:
                is_cycle = False
                break
        total += n // 2 if is_cycle else (n + 1) // 2
    return total


def branch_and_bound(adj, comp, best):
    """Exact independence number by branching on a maximum-degree vertex:
    take it (dropping it and its neighbours) or leave it out.  Leaves are
    taken without branching and the clique-cover bound prunes."""
    def search(rem, cur):
        nonlocal best
        while True:
            if not rem:
                if cur > best:
                    best = cur
                return
            if cur + rem.bit_count() <= best:
                return
            low_v = -1
            max_v = -1
            max_d = -1
            m = rem
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                d = (adj[v] & rem).bit_count()
                if d <= 1:
                    low_v = v
                    break
                if d > max_d:
                    max_d = d
                    max_v = v
            if low_v >= 0:
                cur += 1
                rem &= ~(BIT[low_v] | adj[low_v])
                continue
            if max_d <= 2:
                cur += paths_and_cycles(adj, rem)
                if cur > best:
                    best = cur
                return
            if cur + clique_cover_bound(adj, rem) <= best:
                return
            search(rem & ~(BIT[max_v] | adj[max_v]), cur + 1)
            rem ^= BIT[max_v]
            # Loop on the leave-it-out side instead of recursing.

    search(comp, 0)
    return best


def complement_clique(adj, comp, best):
    """Exact independence number as a maximum clique in the complement,
    by Tomita's MCS branch and bound with greedy colouring bounds.
    Vertices are relabelled by increasing degree here, which is decreasing
    degree in the complement, so colouring meets the hardest vertices
    first."""
    verts = []
    m = comp
    while m:
        b = m & -m
        m ^= b
        verts.append(b.bit_length() - 1)
    verts.sort(key=lambda v: (adj[v] & comp).bit_count())
    k = len(verts)
    pos = [0] * 40
    for i, v in enumerate(verts):
        pos[v] = i
    full = (1 << k) - 1
    cadj = [0] * k
    for i, v in enumerate(verts):
        nb = adj[v] & comp
        mask = 0
        while nb:
            b = nb & -nb
            nb ^= b
            mask |= BIT[pos[b.bit_length() - 1]]
        cadj[i] = full & ~mask & ~BIT[i]

    def expand(rsize, cand):
        nonlocal best
        # Colour the candidates greedily; a clique can take at most one
        # vertex of each colour, so colours bound what each vertex can add.
        order = []
        colors = []
        uncolored = cand
        color = 0
        while uncolored:
            color += 1
            avail = uncolored
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                colors.append(color)
                uncolored ^= b
                avail &= ~(cadj[v] | b)
        for i in range(len(order) - 1, -1, -1):
            if rsize + colors[i] <= best:
                return
            v = order[i]
            new_cand = cand & cadj[v]
            if new_cand:
                expand(rsize + 1, new_cand)
            elif rsize + 1 > best:
                best = rsize + 1
            cand ^= BIT[v]

    expand(0, full)
    return best


def independence_number(adj, comp):
    """Exact independence number of one connected component (bitmask)."""
    # Take leaves (and isolated vertices) until none are left; what
    # remains may have split apart, so hand it back to the splitter.
    taken = 0
    rem = comp
    while True:
        low_v = -1
        max_d = -1
        degree_sum = 0
        m = rem
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & rem).bit_count()
            degree_sum += d
            if d <= 1:
                low_v = v
                break
            if d > max_d:
                max_d = d
        if low_v < 0:
            break
        taken += 1
        rem &= ~(BIT[low_v] | adj[low_v])
        if not rem:
            return taken
    if taken:
        return taken + alpha_of_mask(adj, rem)
    if max_d <= 2:
        return paths_and_cycles(adj, rem)
    best = greedy_independent(adj, rem)
    if best >= clique_cover_bound(adj, rem):
        return best
    k = rem.bit_count()
    if k <= 22 or degree_sum < 2.2 * k:
        return branch_and_bound(adj, rem, best)
    return complement_clique(adj, rem, best)


def alpha_of_mask(adj, mask):
    """Independence number of a vertex set, component by component."""
    total = 0
    active = mask
    while active:
        lsb = active & -active
        comp = 0
        frontier = lsb
        while frontier:
            comp |= frontier
            nxt = 0
            m = frontier
            while m:
                b = m & -m
                m ^= b
                nxt |= adj[b.bit_length() - 1]
            frontier = nxt & active & ~comp
        active &= ~comp
        total += independence_number(adj, comp)
    return total


def cover_size(n, adj):
    """Minimum vertex cover size of one graph given by adjacency bitmasks."""
    active = 0
    for v in range(n):
        if adj[v]:
            active |= BIT[v]
    if not active:
        return 0
    return active.bit_count() - alpha_of_mask(adj, active)


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    p = 1
    answers = []
    bit = BIT
    for _ in range(t):
        n = nums[p]
        m = nums[p + 1]
        p += 2
        adj = [0] * n
        forced = 0
        for _ in range(m):
            u = nums[p]
            v = nums[p + 1]
            p += 2
            if u == v:
                forced |= bit[u]
            else:
                adj[u] |= bit[v]
                adj[v] |= bit[u]
        if forced:
            # A self-loop forces its vertex into every cover; remove it
            # and every edge it already covers.
            cover = forced.bit_count()
            for v in range(n):
                adj[v] = 0 if forced & bit[v] else adj[v] & ~forced
            answers.append(str(cover + cover_size(n, adj)))
        else:
            answers.append(str(cover_size(n, adj)))
    return ("\n".join(answers) + "\n").encode()


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    try:
        names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = solve(data)
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        try:
            with open(out_path, "wb") as fh:
                fh.write(result)
        except OSError:
            os.makedirs(out_dir, exist_ok=True)
            with open(out_path, "wb") as fh:
                fh.write(result)
    else:
        data = os.read(0, 1 << 22)
        while data and len(data) % (1 << 22) == 0:
            chunk = os.read(0, 1 << 22)
            if not chunk:
                break
            data += chunk
        os.write(1, solve(data))


if __name__ == "__main__":
    main()
