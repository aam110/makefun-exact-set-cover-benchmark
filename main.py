import array
import os

SCALE = 1024


def solve_one(U, masks):
    full = (1 << U) - 1
    uniq = {m for m in masks if m}
    union = 0
    for m in uniq:
        union |= m
    if union != full:
        return -1
    sets = sorted(uniq, key=lambda s: (s.bit_count(), s), reverse=True)
    if sets[0] == full:
        return 1
    # Drop dominated subsets: a subset of another subset is never needed.
    kept = []
    for s in sets:
        for t in kept:
            if not s & ~t:
                break
        else:
            kept.append(s)
    sets = kept
    # Renumber elements by ascending degree so the lowest set bit of the
    # uncovered mask is always a rarest uncovered element.
    deg = [0] * U
    for s in sets:
        x = s
        while x:
            b = x & -x
            deg[b.bit_length() - 1] += 1
            x ^= b
    order = sorted(range(U), key=deg.__getitem__)
    pos = [0] * U
    for i, e in enumerate(order):
        pos[e] = i
    remapped = []
    for s in sets:
        ns = 0
        x = s
        while x:
            b = x & -x
            ns |= 1 << pos[b.bit_length() - 1]
            x ^= b
        remapped.append(ns)
    sets = remapped
    M = len(sets)
    cand = [[] for _ in range(U)]
    cand_idx = [[] for _ in range(U)]
    set_elems = []
    for i, s in enumerate(sets):
        es = []
        x = s
        while x:
            b = x & -x
            e = b.bit_length() - 1
            x ^= b
            es.append(e)
            cand[e].append(s)
            cand_idx[e].append(i)
        set_elems.append(es)
    # Dual-feasible element weights by water-filling: raise every active
    # element's weight at a rate proportional to its degree until some
    # subset is tight (weights sum to 1), freeze that subset's elements,
    # and continue. Every subset's weights then sum to at most 1, so the
    # weight of the uncovered elements lower-bounds the subsets needed.
    rates = [len(cand[e]) for e in range(U)]
    w = [0.0] * U
    active = [True] * U
    nact = U
    slack = [1.0] * M
    rsum = [sum(rates[e] for e in es) for es in set_elems]
    while nact:
        delta = 1e18
        tight = []
        for i in range(M):
            if rsum[i] > 1e-9:
                d = slack[i] / rsum[i]
                if d < delta - 1e-12:
                    delta = d
                    tight = [i]
                elif d < delta + 1e-12:
                    tight.append(i)
        for i in range(M):
            if rsum[i] > 1e-9:
                slack[i] -= delta * rsum[i]
        for e in range(U):
            if active[e]:
                w[e] += delta * rates[e]
        for i in tight:
            for e in set_elems[i]:
                if active[e]:
                    active[e] = False
                    nact -= 1
                    for j in cand_idx[e]:
                        rsum[j] -= rates[e]
    # Quantize weights down to integers; feasibility is preserved.
    wq = [int(x * SCALE) for x in w]
    wroot_q = sum(wq)
    lb = (wroot_q + SCALE - 1) // SCALE
    # Greedy upper bound.
    rem = full
    cover = []
    while rem:
        best = 0
        bg = -1
        for s in sets:
            g = (s & rem).bit_count()
            if g > bg:
                bg = g
                best = s
        rem &= ~best
        cover.append(best)
    ub = len(cover)
    if lb >= ub:
        return ub
    # Improve the cover by local search: drop redundant subsets and
    # replace pairs of subsets by a single subset where possible.
    improved = True
    while improved:
        improved = False
        cov = [0] * U
        for s in cover:
            x = s
            while x:
                bb = x & -x
                cov[bb.bit_length() - 1] += 1
                x ^= bb
        for i, s in enumerate(cover):
            x = s
            private = False
            while x:
                bb = x & -x
                if cov[bb.bit_length() - 1] == 1:
                    private = True
                    break
                x ^= bb
            if not private:
                cover.pop(i)
                improved = True
                break
        if improved:
            continue
        for i in range(len(cover)):
            a = cover[i]
            for j in range(i + 1, len(cover)):
                b = cover[j]
                residual = 0
                x = a | b
                while x:
                    bb = x & -x
                    e = bb.bit_length() - 1
                    x ^= bb
                    if cov[e] == ((a >> e) & 1) + ((b >> e) & 1):
                        residual |= bb
                if not residual:
                    continue
                e0 = (residual & -residual).bit_length() - 1
                for s in cand[e0]:
                    if not residual & ~s:
                        cover = [cover[t] for t in range(len(cover))
                                 if t != i and t != j] + [s]
                        improved = True
                        break
                if improved:
                    break
            if improved:
                break
    ub = len(cover)
    if lb >= ub:
        return ub
    # Packing blocks: block[e] is the union of all subsets containing e.
    block = [0] * U
    for e in range(U):
        u = 0
        for s in cand[e]:
            u |= s
        block[e] = u
    # Subset weight loads packed as 16-bit blocks in one integer, plus the
    # per-element packed incidence vectors, so a child's loads are one
    # big-integer subtraction per newly covered element.
    packed0 = 0
    for i, es in enumerate(set_elems):
        packed0 |= sum(wq[e] for e in es) << (16 * i)
    incw = [0] * U
    for e in range(U):
        v = 0
        for i in cand_idx[e]:
            v |= wq[e] << (16 * i)
        incw[e] = v
    fail = {}
    adj_cache = {}

    def dfs(rem, k, wsum_q, packed, depth):
        if wsum_q > k * SCALE:
            return False
        if depth > 0:
            # Adjusted weight bound: covered elements freed slack in the
            # subsets containing them, so uncovered weights can be raised
            # greedily (rarest first) until their subsets are tight again.
            # The raised total is a valid lower bound for this subproblem.
            bound = adj_cache.get(rem)
            if bound is None:
                b = packed.to_bytes(2 * M, "little")
                a = array.array("H")
                a.frombytes(b)
                load = list(a)
                total = wsum_q
                limit = k * SCALE
                x = rem
                while x:
                    bb = x & -x
                    e = bb.bit_length() - 1
                    x ^= bb
                    room = SCALE - max(map(load.__getitem__, cand_idx[e]))
                    if room > 0:
                        total += room
                        if total > limit:
                            break
                        for i in cand_idx[e]:
                            load[i] += room
                bound = total
                adj_cache[rem] = bound
            if bound > k * SCALE:
                return False
        # Packing bound: uncovered elements no two of which share a
        # subset each need their own subset.
        r = rem
        p = 0
        while r:
            p += 1
            if p > k:
                return False
            r &= ~block[(r & -r).bit_length() - 1]
        if fail.get(rem, -1) >= k:
            return False
        e = (rem & -rem).bit_length() - 1
        tried = []
        for s in cand[e]:
            g = s & rem
            for tg in tried:
                if not g & ~tg:
                    break
            else:
                tried.append(g)
                nrem = rem & ~s
                if not nrem:
                    return True
                if k > 1:
                    ws = wsum_q
                    pk = packed
                    x = g
                    while x:
                        bb = x & -x
                        ee = bb.bit_length() - 1
                        x ^= bb
                        ws -= wq[ee]
                        pk -= incw[ee]
                    if dfs(nrem, k - 1, ws, pk, depth + 1):
                        return True
        if fail.get(rem, -1) < k:
            fail[rem] = k
        return False

    # IDA*: try to cover with lb subsets, then lb + 1, and so on.
    for k in range(lb, ub):
        if dfs(full, k, wroot_q, packed0, 0):
            return k
    return ub


def main():
    inp = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for n in os.listdir(inp):
        if n.endswith(".in"):
            name = n
            break
    with open(os.path.join(inp, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    t = nums[0]
    p = 1
    ans = []
    for _ in range(t):
        u = nums[p]
        m = nums[p + 1]
        p += 2
        masks = []
        for _ in range(m):
            k = nums[p]
            p += 1
            mask = 0
            for j in range(p, p + k):
                mask |= 1 << nums[j]
            p += k
            masks.append(mask)
        ans.append(str(solve_one(u, masks)))
    with open(os.path.join(out, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(ans) + "\n")


main()
