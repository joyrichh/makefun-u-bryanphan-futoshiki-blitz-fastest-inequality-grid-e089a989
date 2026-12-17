"""Futoshiki Blitz solver.

Reads a batch of Futoshiki puzzles (T puzzles, N=4..8, inequality clues)
from the single file in /input/<id>.in and writes the solved grids to
/output/<id>.out. With no /input file (local sample check) it reads stdin
and writes stdout instead.

Method: bitmask domains per cell, static inequality-chain bounds,
queue-driven propagation (singleton removal from row/column peers and
inequality bound trimming through empty cells), hidden singles in every
row and column, then MRV branching. Deterministic, stdlib only.
"""

import os
import sys

_tables = {}


def _tables_for(n):
    t = _tables.get(n)
    if t is None:
        nn = n * n
        peers = []
        for i in range(nn):
            r, c = divmod(i, n)
            peers.append(tuple(
                [r * n + cc for cc in range(n) if cc != c]
                + [rr * n + c for rr in range(n) if rr != r]
            ))
        units = [tuple(r * n + c for c in range(n)) for r in range(n)]
        units += [tuple(r * n + c for r in range(n)) for c in range(n)]
        full = (1 << n) - 1
        # below[b]: bits strictly under bit b; above[b]: bits strictly over b
        below = [(1 << b) - 1 for b in range(n)]
        above = [full ^ ((1 << (b + 1)) - 1) for b in range(n)]
        t = (peers, units, full, below, above)
        _tables[n] = t
    return t


def solve(n, givens, ineq):
    """givens: list of n*n ints (0=empty); ineq: list of (smaller, bigger)
    cell indices. Returns list of n*n solved values."""
    peers, units, full, below, above = _tables_for(n)
    nn = n * n
    less = [[] for _ in range(nn)]     # less[i]: cells that must exceed i
    greater = [[] for _ in range(nn)]  # greater[i]: cells that must be under i
    for a, b in ineq:
        less[a].append(b)
        greater[b].append(a)
    degree = [len(less[i]) + len(greater[i]) for i in range(nn)]

    # Static chain bounds: lo[i] = longest inequality chain ending below i,
    # hi[i] = longest chain starting above i. A cell under a chain of length
    # L holds at least L+1; under a chain of length H above, at most n-H.
    lo = [0] * nn
    hi = [0] * nn
    for _ in range(nn):
        changed = False
        for a, b in ineq:
            if lo[b] < lo[a] + 1:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] < hi[b] + 1:
                hi[a] = hi[b] + 1
                changed = True
        if not changed:
            break

    dom = [0] * nn
    for i in range(nn):
        g = givens[i]
        if g:
            dom[i] = 1 << (g - 1)
        else:
            # bits lo[i] .. n-hi[i]-1
            dom[i] = ((1 << (n - hi[i])) - 1) ^ ((1 << lo[i]) - 1)

    def propagate(dom, queue):
        inq = bytearray(nn)
        for i in queue:
            inq[i] = 1
        while True:
            while queue:
                i = queue.pop()
                inq[i] = 0
                d = dom[i]
                if d == 0:
                    return False
                if d & (d - 1) == 0:
                    nd = ~d
                    for p in peers[i]:
                        pd = dom[p]
                        if pd & d:
                            npd = pd & nd
                            if npd == 0:
                                return False
                            dom[p] = npd
                            if not inq[p]:
                                inq[p] = 1
                                queue.append(p)
                # i < j: i stays below j's largest value, j above i's smallest
                dmin = (d & -d).bit_length() - 1
                dmax = d.bit_length() - 1
                for j in less[i]:
                    dj = dom[j]
                    nj = dj & above[dmin]
                    if nj != dj:
                        if nj == 0:
                            return False
                        dom[j] = nj
                        if not inq[j]:
                            inq[j] = 1
                            queue.append(j)
                    ni = d & below[dj.bit_length() - 1]
                    if ni != d:
                        if ni == 0:
                            return False
                        d = ni
                        dom[i] = d
                        dmin = (d & -d).bit_length() - 1
                        dmax = d.bit_length() - 1
                        if not inq[i]:
                            inq[i] = 1
                            queue.append(i)
                # j < i: symmetric
                for j in greater[i]:
                    dj = dom[j]
                    nj = dj & below[dmax]
                    if nj != dj:
                        if nj == 0:
                            return False
                        dom[j] = nj
                        if not inq[j]:
                            inq[j] = 1
                            queue.append(j)
                    ni = d & above[(dj & -dj).bit_length() - 1]
                    if ni != d:
                        if ni == 0:
                            return False
                        d = ni
                        dom[i] = d
                        dmin = (d & -d).bit_length() - 1
                        dmax = d.bit_length() - 1
                        if not inq[i]:
                            inq[i] = 1
                            queue.append(i)
            # Hidden singles: a value placeable in exactly one cell of a
            # row/column belongs there, even if that cell has other options.
            found = False
            for unit in units:
                once = 0
                twice = 0
                assigned = 0
                for i in unit:
                    d = dom[i]
                    twice |= once & d
                    once |= d
                    if d & (d - 1) == 0:
                        assigned |= d
                hidden = once & ~twice & ~assigned
                while hidden:
                    bit = hidden & -hidden
                    hidden ^= bit
                    for i in unit:
                        if dom[i] & bit:
                            dom[i] = bit
                            if not inq[i]:
                                inq[i] = 1
                                queue.append(i)
                            found = True
                            break
            if not found:
                return True

    def search(dom, queue):
        if not propagate(dom, queue):
            return None
        best = -1
        bestc = n + 1
        bestdeg = -1
        for i in range(nn):
            c = dom[i].bit_count()
            if 1 < c < bestc or (c == bestc and degree[i] > bestdeg):
                best = i
                bestc = c
                bestdeg = degree[i]
                if c == 2 and degree[i] >= 4:
                    break
        if best < 0:
            return dom
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            nd = dom[:]
            nd[best] = bit
            r = search(nd, [best])
            if r is not None:
                return r
        return None

    solved = search(dom, list(range(nn)))
    return [d.bit_length() for d in solved]


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 0
    t = nums[pos]
    pos += 1
    out = []
    for _ in range(t):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        nn = n * n
        givens = nums[pos:pos + nn]
        pos += nn
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        grid = solve(n, givens, ineq)
        for r in range(n):
            out.append(" ".join(map(str, grid[r * n:(r + 1) * n])))
    return "\n".join(out) + "\n"


def main():
    names = []
    try:
        names = [f for f in os.listdir("/input") if f.endswith(".in")]
    except OSError:
        pass
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as f:
            data = f.read()
        text = run(data)
        out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
        os.makedirs(out_dir, exist_ok=True)
        out_path = os.path.join(out_dir, name[:-3] + ".out")
        with open(out_path, "w") as f:
            f.write(text)
        os.chmod(out_path, 0o644)
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
