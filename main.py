import sys
import os
sys.setrecursionlimit(10000)

# Exact minimum vertex cover, N<=40, T<=64.
# Strategy per connected component:
#  - bipartite -> Koenig (maximum matching)
#  - dense     -> maximum clique on the complement (Tomita colouring B&B),
#                 cover = N - alpha
#  - sparse    -> branch-and-reduce: degree-0/1 reductions, maximal-matching
#                 lower bound, branch on a max-degree vertex
#                 (take it / take all its neighbours), memoised on masks.

def bipartite_cover(adj, verts):
    # verts: list of vertex ids in component. Returns cover size or None.
    color = {}
    for s in verts:
        if s in color:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            cv = color[v] ^ 1
            nb = adj[v]
            while nb:
                b = nb & -nb
                u = b.bit_length() - 1
                nb ^= b
                if u in color:
                    if color[u] != cv:
                        return None
                else:
                    color[u] = cv
                    stack.append(u)
    # Hopcroft-Karp on left side (color 0)
    match_l = {}
    match_r = {}
    from collections import deque
    def bfs():
        dist = {}
        q = deque()
        for v in verts:
            if color[v] == 0:
                if v not in match_l:
                    dist[v] = 0
                    q.append(v)
                else:
                    dist[v] = -1
        found = False
        while q:
            v = q.popleft()
            nb = adj[v]
            while nb:
                b = nb & -nb
                u = b.bit_length() - 1
                nb ^= b
                w = match_r.get(u)
                if w is None:
                    found = True
                elif dist.get(w, -1) < 0:
                    dist[w] = dist[v] + 1
                    q.append(w)
        return found, dist
    def dfs(v, dist):
        nb = adj[v]
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            w = match_r.get(u)
            if w is None or (dist.get(w, -1) == dist[v] + 1 and dfs(w, dist)):
                match_l[v] = u
                match_r[u] = v
                return True
        dist[v] = -1
        return False
    matching = 0
    while True:
        found, dist = bfs()
        if not found:
            break
        for v in verts:
            if color[v] == 0 and v not in match_l and dfs(v, dist):
                matching += 1
    return matching


def max_clique_size(cadj, verts):
    # Tomita MCQ on graph given by cadj restricted to verts (list).
    # Reindex to 0..n-1 for speed.
    idx = {v: i for i, v in enumerate(verts)}
    n = len(verts)
    adj = [0] * n
    for i, v in enumerate(verts):
        m = 0
        nb = cadj[v]
        while nb:
            b = nb & -nb
            u = b.bit_length() - 1
            nb ^= b
            j = idx.get(u)
            if j is not None and j != i:
                m |= 1 << j
        adj[i] = m
    best = [0]

    def color_sort(P):
        # greedy colouring; returns (order list, colour bounds list)
        order = []
        bounds = []
        color_class = []
        p = P
        colour = 0
        while p:
            colour += 1
            avail = p
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                order.append(v)
                bounds.append(colour)
                p &= ~b
                avail &= ~b
                avail &= ~adj[v]
        return order, bounds

    def expand(P, depth):
        order, bounds = color_sort(P)
        for i in range(len(order) - 1, -1, -1):
            if depth + bounds[i] <= best[0]:
                return
            v = order[i]
            new_p = P & adj[v]
            if new_p:
                expand(new_p, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1
            P &= ~(1 << v)
            if not P:
                return

    if n:
        expand((1 << n) - 1, 0)
    return best[0]


def vc_branch(adj, mask, memo):
    # exact min cover of induced subgraph on mask; adj global bitmasks
    hit = memo.get(mask)
    if hit is not None:
        return hit
    orig = mask
    add = 0
    # reductions
    while True:
        # strip isolated, apply degree-1
        changed = False
        m = mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            if not (mask & b):
                continue
            nb = adj[v] & mask
            if nb == 0:
                mask &= ~b
                changed = True
            elif nb & (nb - 1) == 0:
                # leaf v: take its neighbour
                add += 1
                mask &= ~b
                mask &= ~nb
                changed = True
        if not changed:
            break
    if mask == 0:
        memo[orig] = add
        return add
    # split components
    comps = []
    rest = mask
    while rest:
        b = rest & -rest
        comp = 0
        stack = b
        seen = b
        while stack:
            bb = stack & -stack
            v = bb.bit_length() - 1
            stack ^= bb
            comp |= bb
            new = adj[v] & mask & ~seen
            seen |= new
            stack |= new
        comps.append(comp)
        rest &= ~comp
    if len(comps) > 1:
        total = add
        for c in comps:
            total += vc_branch(adj, c, memo)
        memo[orig] = total
        return total
    # lower bound: greedy maximal matching
    lb = 0
    used = 0
    m = mask
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        if used & b:
            continue
        nb = adj[v] & mask & ~used
        if nb:
            lb += 1
            used |= b | (nb & -nb)
    # upper bound: greedy max-degree cover
    ub_mask = mask
    ub = 0
    while True:
        best_v = -1
        best_d = 0
        mm = ub_mask
        while mm:
            b = mm & -mm
            v = b.bit_length() - 1
            mm ^= b
            d = (adj[v] & ub_mask).bit_count()
            if d > best_d:
                best_d = d
                best_v = v
        if best_d == 0:
            break
        ub += 1
        ub_mask &= ~(1 << best_v)
    if lb == ub:
        memo[orig] = add + lb
        return add + lb
    # branch on max-degree vertex
    best_v = -1
    best_d = -1
    mm = mask
    while mm:
        b = mm & -mm
        v = b.bit_length() - 1
        mm ^= b
        d = (adj[v] & mask).bit_count()
        if d > best_d:
            best_d = d
            best_v = v
    v = best_v
    nb = adj[v] & mask
    # take v
    take = 1 + vc_branch(adj, mask & ~(1 << v), memo)
    if take <= lb + 0:  # cannot beat lower bound meaningfully
        res = add + take
        memo[orig] = res
        return res
    # exclude v -> take all neighbours
    excl = best_d + vc_branch(adj, mask & ~(1 << v) & ~nb, memo)
    res = add + (take if take < excl else excl)
    memo[orig] = res
    return res


def solve_one(n, edges):
    if n == 0 or not edges:
        return 0
    adj = [0] * n
    for u, v in edges:
        if u == v:
            continue
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    # components over non-isolated vertices
    mask_all = 0
    for v in range(n):
        if adj[v]:
            mask_all |= 1 << v
    total = 0
    rest = mask_all
    memo = {}
    while rest:
        b = rest & -rest
        comp = 0
        stack = b
        seen = b
        while stack:
            bb = stack & -stack
            v = bb.bit_length() - 1
            stack ^= bb
            comp |= bb
            new = adj[v] & mask_all & ~seen
            seen |= new
            stack |= new
        rest &= ~comp
        verts = []
        c = comp
        while c:
            bb = c & -c
            verts.append(bb.bit_length() - 1)
            c ^= bb
        k = len(verts)
        if k == 1:
            continue
        bc = bipartite_cover(adj, verts)
        if bc is not None:
            total += bc
            continue
        deg_sum = 0
        for v in verts:
            deg_sum += (adj[v] & comp).bit_count()
        density = deg_sum / (k * (k - 1)) if k > 1 else 0
        if density > 0.11:
            # Complement-clique (colouring B&B) beats branch-and-reduce
            # already at moderate density on n=40 (measured: ~7x at
            # p=0.2-0.4); sparse graphs keep the reduction path, whose
            # degree-1/component reductions collapse them first.
            cadj = [0] * n
            for v in verts:
                cadj[v] = comp & ~adj[v] & ~(1 << v)
            # order by complement degree desc: strong incumbent early
            verts.sort(key=lambda v: -cadj[v].bit_count())
            alpha = max_clique_size(cadj, verts)
            total += k - alpha
        else:
            total += vc_branch(adj, comp, memo)
    return total


def solve_bytes(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    pos = 1
    out = []
    L = len(nums)
    for _ in range(t):
        if pos + 1 >= L:
            break
        n = nums[pos]; m = nums[pos + 1]; pos += 2
        edges = []
        for _ in range(m):
            if pos + 1 >= L:
                break
            edges.append((nums[pos], nums[pos + 1]))
            pos += 2
        out.append(str(solve_one(n, edges)))
    return ("\n".join(out) + "\n").encode() if out else b""


def main():
    if os.path.isdir("/input"):
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
        if names:
            os.makedirs("/output", exist_ok=True)
            for name in sorted(names):
                with open(os.path.join("/input", name), "rb") as fh:
                    data = fh.read()
                res = solve_bytes(data)
                with open(os.path.join("/output", name[:-3] + ".out"), "wb") as fh:
                    fh.write(res)
            return
    data = sys.stdin.buffer.read()
    sys.stdout.buffer.write(solve_bytes(data))


if __name__ == "__main__":
    main()
