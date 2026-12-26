import os
import sys

sys.setrecursionlimit(10000)


def solve_one(u, masks):
    full = (1 << u) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    # Deduplicate, drop empties, drop dominated subsets (A subset of B:
    # any cover using A can swap in B).  Sorted by size descending, so a
    # subset can only be dominated by a strictly larger kept subset.
    uniq = list({m for m in masks if m})
    uniq.sort(key=int.bit_count, reverse=True)
    kept = []
    kept_sz = []
    for m in uniq:
        sz = m.bit_count()
        dominated = False
        for k, ksz in zip(kept, kept_sz):
            if ksz == sz:
                break
            if m & k == m:
                dominated = True
                break
        if not dominated:
            kept.append(m)
            kept_sz.append(sz)
    masks = kept
    if masks[0] == full:
        return 1
    # Remap elements rarest-first: the lowest set bit of the uncovered
    # mask is then an element contained in the fewest subsets, which is
    # the branching element.
    deg = [0] * u
    for m in masks:
        while m:
            b = m & -m
            deg[b.bit_length() - 1] += 1
            m ^= b
    order_deg = sorted(range(u), key=deg.__getitem__)
    pos = [0] * u
    for new, old in enumerate(order_deg):
        pos[old] = new
    remapped = []
    for m in masks:
        nm = 0
        while m:
            b = m & -m
            nm |= 1 << pos[b.bit_length() - 1]
            m ^= b
        remapped.append(nm)
    masks = remapped  # still sorted by size, descending
    elem_sets = [[] for _ in range(u)]
    neigh = [0] * u
    for m in masks:
        mm = m
        while mm:
            b = mm & -mm
            e = b.bit_length() - 1
            elem_sets[e].append(m)
            neigh[e] |= m
            mm ^= b
    elem_sets = [tuple(x) for x in elem_sets]
    maxsz = [es[0].bit_count() for es in elem_sets]
    cap = [0]
    s = 0
    for m in masks:
        s += m.bit_count()
        cap.append(s)
    # Lower bound: size bound and greedy packing bounds.  A packing is a
    # set of elements no two sharing a subset; each needs its own subset.
    lb = 1
    while cap[lb] < u:
        lb += 1
    neigh_sz = [x.bit_count() for x in neigh]
    neigh_order = sorted(range(u), key=neigh_sz.__getitem__)
    for key_order in (range(u), neigh_order):
        forbidden = 0
        cnt = 0
        for e in key_order:
            if not (forbidden >> e) & 1:
                cnt += 1
                forbidden |= neigh[e]
        if cnt > lb:
            lb = cnt
    # Tables to run the packing greedy in neighbourhood-size order inside
    # the search: permute bit positions so that order becomes lowest-bit
    # order.  Built lazily, only if a tight search node needs it.
    rank = [0] * u
    for r, e in enumerate(neigh_order):
        rank[e] = r
    perm_tables = None
    neigh_perm = None

    def build_perm():
        nonlocal perm_tables, neigh_perm
        tables = []
        for c in range(5):
            bits = [(1 << rank[c * 8 + i]) if c * 8 + i < u else 0
                    for i in range(8)]
            tab = [0] * 256
            for v in range(1, 256):
                b = v & -v
                tab[v] = tab[v ^ b] | bits[b.bit_length() - 1]
            tables.append(tab)
        perm_tables = tables

        def perm(x):
            return (tables[0][x & 255] | tables[1][(x >> 8) & 255]
                    | tables[2][(x >> 16) & 255] | tables[3][(x >> 24) & 255]
                    | tables[4][(x >> 32) & 255])

        neigh_perm = [0] * u
        for e in range(u):
            neigh_perm[rank[e]] = perm(neigh[e])
        return perm

    perm = None
    memo = {}

    def mg_ok(picks, cnt, unc, d, pop):
        # Packing bound refined by gains: the cnt distinct subsets that
        # cover the packing elements cover at most the sum of their best
        # gains, and the other d-cnt subsets at most cap[d-cnt] elements.
        total = cap[d - cnt]
        for e in picks:
            need = pop - total
            if need <= 0:
                return True
            best = 0
            lim = maxsz[e]
            if lim > need:
                lim = need
            for m in elem_sets[e]:
                g = (m & unc).bit_count()
                if g > best:
                    best = g
                    if best >= lim:
                        break
            total += best
        return total >= pop

    def can(unc, d, pop):
        nonlocal perm
        if not unc:
            return True
        if d == 1:
            e = (unc & -unc).bit_length() - 1
            return any(m & unc == unc for m in elem_sets[e])
        if pop > cap[d]:
            return False
        seen = memo.get(unc)
        if seen is not None and seen >= d:
            return False
        # Greedy packing in rarest-first order; only picked elements are
        # iterated.
        forbidden = 0
        cnt = 0
        avail = unc
        picks = []
        while avail:
            b = avail & -avail
            e = b.bit_length() - 1
            cnt += 1
            picks.append(e)
            if cnt > d:
                memo[unc] = d
                return False
            forbidden |= neigh[e]
            avail = unc & ~forbidden
        if cnt >= d - 2 and not mg_ok(picks, cnt, unc, d, pop):
            memo[unc] = d
            return False
        if cnt >= d - 1:
            # Second packing, in neighbourhood-size order.
            if perm is None:
                perm = build_perm()
            unc_p = perm(unc)
            forbidden = 0
            cnt2 = 0
            avail = unc_p
            picks2 = []
            while avail:
                b = avail & -avail
                r = b.bit_length() - 1
                cnt2 += 1
                picks2.append(neigh_order[r])
                if cnt2 > d:
                    memo[unc] = d
                    return False
                forbidden |= neigh_perm[r]
                avail = unc_p & ~forbidden
            if cnt2 >= d - 2 and not mg_ok(picks2, cnt2, unc, d, pop):
                memo[unc] = d
                return False
        e = (unc & -unc).bit_length() - 1
        gains = sorted({m & unc for m in elem_sets[e]},
                       key=int.bit_count, reverse=True)
        if gains[0].bit_count() == pop:
            return True
        # Keep only maximal gains: a gain contained in another gain is
        # never the better choice for covering the rest.
        maximal = []
        for g in gains:
            for h in maximal:
                if g & h == g:
                    break
            else:
                maximal.append(g)
        gains = maximal
        nd = d - 1
        cap_nd = cap[nd]
        for g in gains:
            cpop = pop - g.bit_count()
            if cpop > cap_nd:
                continue
            if can(unc ^ g, nd, cpop):
                return True
        if seen is None or d > seen:
            memo[unc] = d
        return False

    k = lb
    while True:
        if can(full, k, u):
            return k
        k += 1


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    it = iter(map(int, data.split()))
    t = next(it)
    out = []
    for _ in range(t):
        u = next(it)
        m = next(it)
        masks = []
        for _ in range(m):
            k = next(it)
            mask = 0
            for _ in range(k):
                mask |= 1 << next(it)
            masks.append(mask)
        out.append(str(solve_one(u, masks)))
    stem = name[:-3] if name.endswith(".in") else name
    with open(os.path.join(out_dir, stem + ".out"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
