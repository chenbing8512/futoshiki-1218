"""Futoshiki Blitz solver.

Reads one batch from /input/<id>.in (the only file there) and writes the
solved grids to /output/<id>.out.  When run by hand with no /input file it
reads standard input and writes standard output instead.

Input:  T, then per puzzle "N K", N rows of givens (0 = empty), then K
lines "r1 c1 r2 c2" meaning cell (r1,c1) < cell (r2,c2), 0-based.
Output: per puzzle, N lines of N space-separated numbers.

Method: bitmask domains (bit v set <=> value v still possible) with
constraint propagation to a fixpoint before every branch:
  * singleton elimination across each row/column (all-different),
  * inequality bounds carried through empty cells: a cell that must be
    greater than another loses every value <= that cell's minimum, and a
    cell that must be smaller loses every value >= the other's maximum,
    so chains of inequalities tighten domains even with no givens,
  * hidden singles in any row/column touched since the last scan.
Branching picks the smallest domain (MRV, degree tie-break).
"""

import os
import sys

# Per-size cached structure: peers, units, row/col of each cell, masks.
_STRUCT = {}


def structure(n):
    st = _STRUCT.get(n)
    if st is None:
        m = n * n
        peers = []
        for i in range(m):
            r, c = divmod(i, n)
            ps = [r * n + cc for cc in range(n) if cc != c]
            ps += [rr * n + c for rr in range(n) if rr != r]
            peers.append(tuple(ps))
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        rows = [i // n for i in range(m)]
        cols = [i % n for i in range(m)]
        full = (1 << (n + 1)) - 2          # bits 1..n
        # keep_gt[v]: values > v ; keep_lt[v]: values < v
        keep_gt = [full & ~((1 << (v + 1)) - 1) for v in range(n + 2)]
        keep_lt = [full & ((1 << v) - 1) for v in range(n + 2)]
        st = (peers, units, rows, cols, full, keep_gt, keep_lt)
        _STRUCT[n] = st
    return st


def solve(n, givens, ineqs):
    """givens: list of n*n ints; ineqs: list of (smaller, greater) cells.
    Returns list of n*n ints (the unique solution)."""
    peers, units, rows, cols, full, keep_gt, keep_lt = structure(n)
    m = n * n
    greater = [[] for _ in range(m)]   # greater[i]: cells that must exceed i
    smaller = [[] for _ in range(m)]   # smaller[i]: cells that must be below i
    for a, b in ineqs:
        greater[a].append(b)
        smaller[b].append(a)
    greater = [tuple(x) for x in greater]
    smaller = [tuple(x) for x in smaller]
    degree = [len(peers[i]) + len(greater[i]) + len(smaller[i])
              for i in range(m)]
    # A cell sitting above many others tends to take a large value first.
    descending = [len(smaller[i]) > len(greater[i]) for i in range(m)]

    def propagate(dom, stack):
        """Shrink dom to a fixpoint; stack holds cells to (re)examine.
        Returns False on contradiction."""
        inqueue = bytearray(m)
        for i in stack:
            inqueue[i] = 1
        prev = [0] * m
        dirty = bytearray(2 * n)
        dirty_list = []
        while True:
            while stack:
                i = stack.pop()
                inqueue[i] = 0
                d = dom[i]
                if d == prev[i]:
                    continue
                prev[i] = d
                if not d:
                    return False
                u = rows[i]
                if not dirty[u]:
                    dirty[u] = 1
                    dirty_list.append(u)
                u = n + cols[i]
                if not dirty[u]:
                    dirty[u] = 1
                    dirty_list.append(u)
                if d & (d - 1) == 0:
                    # Singleton: no peer may take this value.
                    for p in peers[i]:
                        pd = dom[p]
                        if pd & d:
                            nd = pd & ~d
                            if not nd:
                                return False
                            dom[p] = nd
                            if not inqueue[p]:
                                inqueue[p] = 1
                                stack.append(p)
                lo = (d & -d).bit_length() - 1   # smallest possible value
                hi = d.bit_length() - 1          # largest possible value
                # Cells above i must exceed i's minimum.
                keep = keep_gt[lo]
                for j in greater[i]:
                    jd = dom[j]
                    nd = jd & keep
                    if nd != jd:
                        if not nd:
                            return False
                        dom[j] = nd
                        if not inqueue[j]:
                            inqueue[j] = 1
                            stack.append(j)
                # Cells below i must stay under i's maximum.
                keep = keep_lt[hi]
                for j in smaller[i]:
                    jd = dom[j]
                    nd = jd & keep
                    if nd != jd:
                        if not nd:
                            return False
                        dom[j] = nd
                        if not inqueue[j]:
                            inqueue[j] = 1
                            stack.append(j)
            if not dirty_list:
                return True
            # Hidden singles in every unit touched since the last scan.
            todo = dirty_list
            dirty_list = []
            for u in todo:
                dirty[u] = 0
                once = 0
                twice = 0
                singles = 0
                for i in units[u]:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                    if d & (d - 1) == 0:
                        singles |= d
                if once != full:
                    return False    # some value has no home in this unit
                hidden = once & ~twice & ~singles
                if hidden:
                    for i in units[u]:
                        inter = dom[i] & hidden
                        if inter:
                            if inter & (inter - 1):
                                return False  # two values fit only here
                            if dom[i] != inter:
                                dom[i] = inter
                                if not inqueue[i]:
                                    inqueue[i] = 1
                                    stack.append(i)
            if not stack:
                return True

    def search(dom, stack):
        # stack: cells changed since the parent reached its fixpoint
        # (every cell at the root, just the branched cell below it), so
        # propagation only redoes work the new assignment can affect.
        if not propagate(dom, stack):
            return None
        # MRV: smallest domain > 1, highest degree on ties.
        best = -1
        best_size = n + 1
        best_deg = -1
        for i in range(m):
            size = dom[i].bit_count()
            if 1 < size < best_size or (size == best_size and size > 1
                                        and degree[i] > best_deg):
                best = i
                best_size = size
                best_deg = degree[i]
        if best < 0:
            return dom
        d = dom[best]
        bits = []
        while d:
            bit = d & -d
            bits.append(bit)
            d ^= bit
        if descending[best]:
            bits.reverse()
        for bit in bits:
            child = dom[:]
            child[best] = bit
            solved = search(child, [best])
            if solved is not None:
                return solved
        return None

    dom = [(1 << g) if g else full for g in givens]
    solved = search(dom, list(range(m)))
    return [d.bit_length() - 1 for d in solved]


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        m = n * n
        givens = nums[pos:pos + m]
        pos += m
        ineqs = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineqs.append((r1 * n + c1, r2 * n + c2))
        grid = solve(n, givens, ineqs)
        for r in range(n):
            out_lines.append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    return ("\n".join(out_lines) + "\n").encode()


def main():
    in_dir = "/input"
    name = None
    try:
        for entry in os.listdir(in_dir):
            if entry.endswith(".in"):
                name = entry
                break
    except OSError:
        name = None
    if name is not None:
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
        result = run(data)
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
