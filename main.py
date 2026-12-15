"""Minimum vertex cover, exact, for batches of up to 64 graphs
with up to 40 vertices. Least CPU wins; Python 3.13 stdlib only.

Method (per connected component, bitmask adjacency throughout):
- bipartite component: Koenig's theorem, answer = size of a
  maximum matching (Kuhn augmenting paths);
- denser component (average degree >= 4): maximum independent
  set = maximum clique of the complement, solved by a BBMC-style
  branch and bound whose greedy colouring bound is computed with
  bigint operations; incumbent from a greedy independent set
  improved by (1,2)-swap local search;
- sparser component: independent-set branching on a maximum
  degree vertex with degree <= 1 reductions, degree-2 folding,
  component splitting inside the recursion, and memoisation.

Input: the only file in /input, named <id>.in; output written to
/output/<id>.out, one integer per line. If /input is absent
(local sample check), read stdin and write stdout instead.
"""
import os
import sys
from itertools import islice

BIT = [1 << i for i in range(128)]
# token -> int for every value that can appear (T, N, M, vertices);
# dict lookup in a C map loop beats int() parsing per token
TOK = {str(i).encode(): i for i in range(1561)}


def solve_graph(n, adj):
    """Exact minimum vertex cover size of one graph."""
    if n == 0:
        return 0
    total = 0
    remaining = (1 << n) - 1
    while remaining:
        # one level BFS: component mask, bipartition sides, and
        # bipartiteness (an edge inside one level = odd cycle)
        frontier = remaining & -remaining
        comp = frontier
        side = [frontier, 0]
        lvl = 0
        bipartite = True
        while frontier:
            nxt = 0
            q = frontier
            while q:
                b = q & -q
                nxt |= adj[b.bit_length() - 1]
                q ^= b
            if nxt & frontier:
                bipartite = False
            nxt &= remaining & ~comp
            lvl ^= 1
            side[lvl] |= nxt
            comp |= nxt
            frontier = nxt
        remaining &= ~comp
        total += solve_component(n, comp, side, bipartite, adj)
    return total


def solve_component(n, comp, side, bipartite, adj):
    k = comp.bit_count()
    if k <= 1:
        return 0
    if bipartite:
        return matching_size(n, side, adj)
    verts = []
    q = comp
    while q:
        b = q & -q
        verts.append(b.bit_length() - 1)
        q ^= b
    degs = [(adj[v] & comp).bit_count() for v in verts]
    deg_sum = sum(degs)
    if deg_sum == k * (k - 1):
        return k - 1
    if deg_sum >= 4 * k:
        return k - bbmc_alpha(n, comp, verts, degs, adj)
    return k - mis_alpha(comp, adj)


def matching_size(n, side, adj):
    """Maximum bipartite matching (Kuhn), from the smaller side."""
    if side[0].bit_count() <= side[1].bit_count():
        left, right = side[0], side[1]
    else:
        left, right = side[1], side[0]
    match_r = [-1] * n          # right vertex -> left vertex
    seen = [0] * n              # visited stamps for right vertices
    stamp = 0

    def augment(u):
        nb = adj[u] & right
        while nb:
            b = nb & -nb
            w = b.bit_length() - 1
            nb ^= b
            if seen[w] == stamp:
                continue
            seen[w] = stamp
            if match_r[w] < 0 or augment(match_r[w]):
                match_r[w] = u
                return True
        return False

    size = 0
    unmatched = []
    q = left
    while q:
        b = q & -q
        u = b.bit_length() - 1
        q ^= b
        nb = adj[u] & right
        while nb:
            bb = nb & -nb
            w = bb.bit_length() - 1
            nb ^= bb
            if match_r[w] < 0:
                match_r[w] = u
                size += 1
                break
        else:
            unmatched.append(u)
    for u in unmatched:
        stamp += 1
        if augment(u):
            size += 1
    return size


def incumbent(comp, verts, degs, adj, improve):
    """Greedy independent set by ascending degree, optionally
    improved by (1,2)-swaps: replace one set vertex by two
    outside vertices whose only set neighbour it is."""
    blocked = 0
    s_mask = 0
    cnt = 0
    for _, v in sorted(zip(degs, verts)):
        if not (blocked >> v) & 1:
            cnt += 1
            s_mask |= BIT[v]
            blocked |= adj[v] | BIT[v]
    if not improve:
        return cnt
    for _ in range(len(verts)):
        groups = {}
        free = -1
        q = comp & ~s_mask
        while q:
            b = q & -q
            w = b.bit_length() - 1
            q ^= b
            inter = adj[w] & s_mask
            if not inter:
                free = w
                break
            if not (inter & (inter - 1)):
                u = inter.bit_length() - 1
                if u in groups:
                    groups[u].append(w)
                else:
                    groups[u] = [w]
        if free >= 0:
            s_mask |= BIT[free]
            cnt += 1
            continue
        swapped = False
        for u, ws in groups.items():
            if len(ws) < 2:
                continue
            for i in range(len(ws)):
                wi = ws[i]
                for j in range(i + 1, len(ws)):
                    if not (adj[wi] >> ws[j]) & 1:
                        s_mask = (s_mask & ~BIT[u]) | BIT[wi] | BIT[ws[j]]
                        cnt += 1
                        swapped = True
                        break
                if swapped:
                    break
            if swapped:
                break
        if not swapped:
            break
    return cnt


def bbmc_alpha(n, comp, verts, degs, adj):
    """alpha = omega(complement) by BBMC branch and bound.
    Colouring the complement (a clique cover of the graph) gives
    the bound; colour classes are built with bigint operations."""
    comp_adj = [0] * n
    for v in verts:
        comp_adj[v] = comp & ~adj[v] & ~BIT[v]
    k = len(verts)
    best = incumbent(comp, verts, degs, adj,
                     improve=(k >= 28 and sum(degs) <= 12 * k))

    def expand(rsize, p, ca=comp_adj):
        nonlocal best
        classes = []
        append = classes.append
        rest = p
        while rest:
            cls = 0
            q = rest
            while q:
                v = q.bit_length() - 1
                b = BIT[v]
                cls |= b
                rest ^= b
                q &= ~(b | ca[v])
            append(cls)
        bound = len(classes)
        while classes:
            cls = classes.pop()
            if rsize + bound <= best:
                return
            q = cls
            while q:
                b = q & -q
                v = b.bit_length() - 1
                q ^= b
                new_p = p & ca[v]
                if new_p:
                    expand(rsize + 1, new_p)
                elif rsize + 1 > best:
                    best = rsize + 1
                p &= ~b
            bound -= 1

    expand(0, comp)
    return best


def mis_alpha(comp, adj0):
    """Exact alpha of a sparse component: branch on a maximum
    degree vertex (take it or drop it), with degree <= 1
    reductions, degree-2 folding, component splitting and
    memoisation per adjacency version."""
    caches = {}

    def alpha(p, adj):
        entry = caches.get(id(adj))
        if entry is None:
            entry = (adj, {})
            caches[id(adj)] = entry
        cache = entry[1]
        r = cache.get(p)
        if r is not None:
            return r
        p0 = p
        taken = 0
        while p:
            q = p
            best_v, best_d, low_v, fold_v = -1, -1, -1, -1
            while q:
                b = q & -q
                v = b.bit_length() - 1
                d = (adj[v] & p).bit_count()
                if d <= 1:
                    low_v = v
                    break
                if d == 2 and fold_v < 0:
                    fold_v = v
                if d > best_d:
                    best_d, best_v = d, v
                q ^= b
            if low_v >= 0:
                # a leaf/isolated vertex is in some maximum set
                taken += 1
                p &= ~(adj[low_v] | BIT[low_v])
                continue
            if fold_v >= 0:
                nb = adj[fold_v] & p
                b1 = nb & -nb
                a = b1.bit_length() - 1
                b2 = nb ^ b1
                bb = b2.bit_length() - 1
                if not (adj[a] >> bb) & 1:
                    # fold neighbours a, bb into fold_v; alpha + 1
                    adj2 = list(adj)
                    new_nb = (adj[a] | adj[bb]) & p & ~(BIT[fold_v] | b1 | b2)
                    adj2[fold_v] = new_nb
                    q = new_nb
                    while q:
                        b = q & -q
                        u = b.bit_length() - 1
                        adj2[u] = (adj[u] & ~(b1 | b2)) | BIT[fold_v]
                        q ^= b
                    r = taken + 1 + alpha(p & ~(b1 | b2), adj2)
                    cache[p0] = r
                    return r
            break
        if not p:
            cache[p0] = taken
            return taken
        # split if the remaining graph disconnected
        frontier = p & -p
        comp_mask = frontier
        while frontier:
            nxt = 0
            q = frontier
            while q:
                b = q & -q
                nxt |= adj[b.bit_length() - 1]
                q ^= b
            nxt &= p & ~comp_mask
            comp_mask |= nxt
            frontier = nxt
        if comp_mask != p:
            r = taken + alpha(comp_mask, adj) + alpha(p & ~comp_mask, adj)
            cache[p0] = r
            return r
        v = best_v
        x = 1 + alpha(p & ~(adj[v] | BIT[v]), adj)
        y = alpha(p & ~BIT[v], adj)
        r = taken + (x if x >= y else y)
        cache[p0] = r
        return r

    return alpha(comp, adj0)


def run(data):
    """Parse a batch and return the answer text."""
    it = iter(map(TOK.__getitem__, data.split()))
    answers = []
    bit = BIT
    for _ in range(next(it)):
        n = next(it)
        m = next(it)
        adj = [0] * n
        seg = islice(it, 2 * m)
        for u, v in zip(seg, seg):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        answers.append(str(solve_graph(n, adj)))
    return '\n'.join(answers) + '\n'


def main():
    try:
        names = os.listdir('/input')
    except OSError:
        names = []
    if names:
        name = names[0]
        with open('/input/' + name, 'rb') as f:
            data = f.read()
        out_name = name[:-3] + '.out' if name.endswith('.in') else name + '.out'
        with open('/output/' + out_name, 'w') as f:
            f.write(run(data))
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == '__main__':
    main()
