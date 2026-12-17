"""Futoshiki Blitz solver.

Reads one batch file from the input directory (MAKEFUN_INPUT_DIR, else
/input), solves every puzzle, and writes the solved grids to the output
directory (MAKEFUN_OUTPUT_DIR, else /output) under the same base name.

Method: bitmask domains, inequality chain bounds, queue propagation
(singleton peer removal + inequality arc trimming), hidden singles per
row/column, then MRV search. Deterministic; standard library only.
"""

import os

# Per-size cached tables: n -> (full_mask, peers, units, cell_units)
_TABLES = {}

# Mask lookup tables for every 9-bit mask (values 1..8 live in bits 1..8):
# KEEP_ABOVE[m] keeps values strictly above m's smallest value;
# KEEP_BELOW[m] keeps values strictly below m's largest value.
KEEP_ABOVE = [0] * 512
KEEP_BELOW = [0] * 512
for _m in range(1, 512):
    KEEP_ABOVE[_m] = ~((1 << ((_m & -_m).bit_length())) - 1)
    KEEP_BELOW[_m] = (1 << (_m.bit_length() - 1)) - 1
del _m


def tables(n):
    t = _TABLES.get(n)
    if t is None:
        full = (1 << (n + 1)) - 2  # bits 1..n
        peers = []
        cell_units = []
        for r in range(n):
            for c in range(n):
                ps = [r * n + cc for cc in range(n) if cc != c]
                ps += [rr * n + c for rr in range(n) if rr != r]
                peers.append(tuple(ps))
                cell_units.append((r, n + c))
        units = []
        for r in range(n):
            units.append(tuple(r * n + c for c in range(n)))
        for c in range(n):
            units.append(tuple(r * n + c for r in range(n)))
        # Branch values middle-out: central values satisfy inequality
        # neighbours on both sides most often, so the first guess is
        # likelier to be the solution's value.
        mid = (n + 1) / 2
        value_bits = tuple(1 << v for v in
                           sorted(range(1, n + 1), key=lambda v: abs(v - mid)))
        t = (full, tuple(peers), tuple(units), tuple(cell_units), value_bits)
        _TABLES[n] = t
    return t


def solve(n, givens, edges):
    """givens: list of n*n ints (0 = empty). edges: list of (small, big)
    cell indices meaning value[small] < value[big]. Returns list of n*n
    solved values, or None if unsatisfiable."""
    full, peers, units, cell_units, value_bits = tables(n)
    cells = n * n

    # Inequality adjacency.
    smaller_than = [[] for _ in range(cells)]  # i < each of these
    bigger_than = [[] for _ in range(cells)]   # i > each of these
    degree = [0] * cells
    for a, b in edges:
        smaller_than[a].append(b)
        bigger_than[b].append(a)
        degree[a] += 1
        degree[b] += 1

    # Chain bounds: floor = 1 + longest chain below, ceiling = n - longest
    # chain above. Chains are at most n-1 long, so n relaxation rounds do.
    lo = [1] * cells
    hi = [n] * cells
    for _ in range(n):
        changed = False
        for a, b in edges:
            if lo[b] < lo[a] + 1:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] > hi[b] - 1:
                hi[a] = hi[b] - 1
                changed = True
        if not changed:
            break

    masks = [0] * cells
    for i in range(cells):
        if lo[i] > hi[i] or lo[i] > n or hi[i] < 1:
            return None  # contradictory inequality chains
        g = givens[i]
        if g:
            if g < lo[i] or g > hi[i]:
                return None
            masks[i] = 1 << g
        else:
            masks[i] = full & (((1 << (hi[i] + 1)) - 1) ^ ((1 << lo[i]) - 1))

    def propagate(m, seeds, all_units=False):
        """Queue propagation + hidden singles to a fixed point, seeded
        with only the cells that just changed (the parent state was
        already at a fixed point). Hidden singles scan only units a
        shrink touched. Mutates m; returns False on contradiction."""
        stack = list(seeds)
        inq = bytearray(cells)
        for i in stack:
            inq[i] = 1
        dirty = bytearray(b"\x01") * (2 * n) if all_units else bytearray(2 * n)
        for i in stack:
            ru, cu = cell_units[i]
            dirty[ru] = 1
            dirty[cu] = 1
        while True:
            while stack:
                i = stack.pop()
                inq[i] = 0
                mi = m[i]
                if mi == 0:
                    return False
                if mi & (mi - 1) == 0:
                    # Singleton: remove its value from every peer.
                    not_bit = ~mi
                    for p in peers[i]:
                        mp = m[p]
                        if mp & mi:
                            mp &= not_bit
                            if mp == 0:
                                return False
                            m[p] = mp
                            ru, cu = cell_units[p]
                            dirty[ru] = 1
                            dirty[cu] = 1
                            if not inq[p]:
                                inq[p] = 1
                                stack.append(p)
                # Inequality arc trimming against both directions.
                # i is the smaller side: neighbours keep values > min(i).
                if smaller_than[i]:
                    keep_above = KEEP_ABOVE[mi]
                    for j in smaller_than[i]:
                        mj = m[j]
                        nm = mj & keep_above
                        if nm != mj:
                            if nm == 0:
                                return False
                            m[j] = nm
                            ru, cu = cell_units[j]
                            dirty[ru] = 1
                            dirty[cu] = 1
                            if not inq[j]:
                                inq[j] = 1
                                stack.append(j)
                # i is the bigger side: neighbours keep values < max(i).
                if bigger_than[i]:
                    keep_below = KEEP_BELOW[mi]
                    for j in bigger_than[i]:
                        mj = m[j]
                        nm = mj & keep_below
                        if nm != mj:
                            if nm == 0:
                                return False
                            m[j] = nm
                            ru, cu = cell_units[j]
                            dirty[ru] = 1
                            dirty[cu] = 1
                            if not inq[j]:
                                inq[j] = 1
                                stack.append(j)
            # Hidden singles in dirty units only: a value that fits in
            # one cell of a unit is forced there; a value that fits
            # nowhere is a contradiction.
            todo = [u for u in range(2 * n) if dirty[u]]
            if not todo:
                return True
            for u in todo:
                dirty[u] = 0
            forced = False
            for u in todo:
                unit = units[u]
                once = 0
                twice = 0
                for i in unit:
                    mi = m[i]
                    twice |= once & mi
                    once |= mi
                if once != full:
                    return False
                hidden = once & ~twice
                while hidden:
                    bit = hidden & -hidden
                    hidden ^= bit
                    for i in unit:
                        if m[i] & bit:
                            if m[i] != bit:
                                m[i] = bit
                                ru, cu = cell_units[i]
                                dirty[ru] = 1
                                dirty[cu] = 1
                                if not inq[i]:
                                    inq[i] = 1
                                    stack.append(i)
                                forced = True
                            break
                # Naked pairs: two cells of a unit holding the same two
                # candidates claim those values, so no other cell of the
                # unit may take them. This prunes the inequality-heavy
                # minimal puzzles where hidden singles alone stall.
                seen = {}
                for i in unit:
                    mi = m[i]
                    if mi.bit_count() == 2:
                        first = seen.get(mi)
                        if first is None:
                            seen[mi] = i
                        else:
                            for j in unit:
                                if j != i and j != first and m[j] & mi:
                                    nm = m[j] & ~mi
                                    if nm == 0:
                                        return False
                                    m[j] = nm
                                    ru, cu = cell_units[j]
                                    dirty[ru] = 1
                                    dirty[cu] = 1
                                    if not inq[j]:
                                        inq[j] = 1
                                        stack.append(j)
                                    forced = True
            # No force means nothing shrank during the scan, so every
            # dirty unit was already scanned: fixed point reached.
            if not forced:
                return True

    def search(m, seeds, all_units=False):
        if not propagate(m, seeds, all_units):
            return None
        # MRV: fewest candidates above one, inequality degree breaks ties.
        best = -1
        best_key = None
        for i in range(cells):
            c = m[i].bit_count()
            if c > 1:
                key = (c, -degree[i])
                if best_key is None or key < best_key:
                    best_key = key
                    best = i
                    if c == 2 and degree[i] >= 4:
                        break
        if best < 0:
            return m
        rest = m[best]
        for bit in value_bits:
            if rest & bit:
                child = m.copy()
                child[best] = bit
                got = search(child, (best,))
                if got is not None:
                    return got
        return None

    # Root seeds: singletons (givens / chain-forced) and every cell an
    # inequality touches; other cells cannot shrink anything yet.
    seeds = [i for i in range(cells)
             if degree[i] or masks[i] & (masks[i] - 1) == 0]
    solved = search(masks, seeds, all_units=True)
    if solved is None:
        return None
    return [(m & -m).bit_length() - 1 for m in solved]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    pos = 0
    total = nums[pos]
    pos += 1
    lines = []
    for _ in range(total):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        cells = n * n
        givens = nums[pos:pos + cells]
        pos += cells
        edges = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos], nums[pos + 1], nums[pos + 2], nums[pos + 3]
            pos += 4
            edges.append((r1 * n + c1, r2 * n + c2))
        grid = solve(n, givens, edges)
        if grid is None:
            # Rules guarantee a unique solution; fail soft with the givens
            # (zeros filled with 1) instead of crashing the whole batch.
            grid = [g if g else 1 for g in givens]
        for r in range(n):
            lines.append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as f:
        f.write("\n".join(lines))
        f.write("\n")


if __name__ == "__main__":
    main()
