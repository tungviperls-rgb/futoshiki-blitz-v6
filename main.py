"""Futoshiki Blitz solver (v6).

Design notes
------------
Candidate bitmasks per cell with three cooperating propagators:

* singleton peer elimination (row/column),
* inequality bound propagation, split by direction: a cell whose minimum
  rose only floors its greater neighbours, a cell whose maximum fell only
  caps its lesser neighbours -- each directed edge is therefore checked
  from one side only, never both,
* hidden singles over dirty units only, tracked as a bitmask of units
  (the exactly-once bit trick: ``once & ~twice``), unrolled for N=8.

Static longest-chain bounds from the inequality DAG seed the masks.
Search is MRV (first minimum, early exit on a 2-candidate cell) with
middle-out value ordering.  Per-N structures are cached across the batch.
"""

import os
import sys

POP = [bin(i).count("1") for i in range(256)]
MINV = [0] * 256
MAXV = [0] * 256
for _m in range(1, 256):
    MINV[_m] = (_m & -_m).bit_length()
    MAXV[_m] = _m.bit_length()

_STRUCTURES = {}


def structures(n):
    s = _STRUCTURES.get(n)
    if s is not None:
        return s
    peers = []
    unitbits = []
    for r in range(n):
        for c in range(n):
            peers.append(tuple(
                [r * n + cc for cc in range(n) if cc != c]
                + [rr * n + c for rr in range(n) if rr != r]
            ))
            unitbits.append((1 << r) | (1 << (n + c)))
    units = [tuple(r * n + c for c in range(n)) for r in range(n)]
    units += [tuple(r * n + c for r in range(n)) for c in range(n)]
    order = sorted(range(1, n + 1), key=lambda v: abs(2 * v - n - 1))
    vals = [tuple(v for v in order if m >> (v - 1) & 1) for m in range(256)]
    full = (1 << n) - 1
    rangemask = [[0] * 10 for _ in range(10)]
    for lo in range(1, 10):
        for hi in range(1, 10):
            if hi >= lo:
                rangemask[lo][hi] = (((1 << hi) - 1) ^ ((1 << (lo - 1)) - 1)) & full
    below = [0] + [(1 << (v - 1)) - 1 for v in range(1, n + 2)]
    above = [full] + [full ^ ((1 << v) - 1) for v in range(1, n + 2)]
    s = (peers, units, unitbits, vals, rangemask, below, above)
    _STRUCTURES[n] = s
    return s


def solve_one(n, givens, greater, lesser, indeg):
    """Return the flat solution list for one puzzle."""
    peers, units, unitbits, vals, rangemask, below, above = structures(n)
    m = n * n

    # Longest-chain bounds from the inequality DAG (topological order).
    lo = [1] * m
    stack = [i for i in range(m) if indeg[i] == 0]
    topo = []
    while stack:
        a = stack.pop()
        topo.append(a)
        la = lo[a] + 1
        for b in greater[a]:
            if lo[b] < la:
                lo[b] = la
            indeg[b] -= 1
            if indeg[b] == 0:
                stack.append(b)
    hi = [n] * m
    for a in reversed(topo):
        ha = hi[a] - 1
        for b in lesser[a]:
            if hi[b] > ha:
                hi[b] = ha
    masks = [rangemask[l][h] for l, h in zip(lo, hi)]
    for i, v in enumerate(givens):
        if v:
            masks[i] = 1 << (v - 1)

    def propagate(masks, queue, root=False):
        # need flags: 1 = singleton peer elimination,
        #             2 = minimum rose (floor greater neighbours),
        #             4 = maximum fell (cap lesser neighbours).
        minv = MINV
        maxv = MAXV
        need = bytearray(m)
        stack = []
        sapp = stack.append
        dirty = (1 << (2 * n)) - 1 if root else 0
        for i in queue:
            if not need[i]:
                sapp(i)
            need[i] = 7
            if not root:
                dirty |= unitbits[i]
        while stack or dirty:
            while stack:
                x = stack.pop()
                flags = need[x]
                need[x] = 0
                mx = masks[x]
                if mx == 0:
                    return False
                if flags & 1 and mx & (mx - 1) == 0:
                    v = maxv[mx]
                    bit = mx
                    for p in peers[x]:
                        mp = masks[p]
                        if mp & bit:
                            nm = mp & ~bit
                            if nm == 0:
                                return False
                            masks[p] = nm
                            dirty |= unitbits[p]
                            f = 0
                            if nm & (nm - 1) == 0:
                                f = 1
                            if v == minv[mp]:
                                f |= 2
                            if v == maxv[mp]:
                                f |= 4
                            if f:
                                if not need[p]:
                                    sapp(p)
                                need[p] |= f
                if flags & 2:
                    minx = minv[masks[x]]
                    for y in greater[x]:
                        my = masks[y]
                        nm = my & above[minx]
                        if nm != my:
                            if nm == 0:
                                return False
                            masks[y] = nm
                            dirty |= unitbits[y]
                            if not need[y]:
                                sapp(y)
                            need[y] |= 7 if nm & (nm - 1) == 0 else 2
                if flags & 4:
                    maxx = maxv[masks[x]]
                    for y in lesser[x]:
                        my = masks[y]
                        nm = my & below[maxx]
                        if nm != my:
                            if nm == 0:
                                return False
                            masks[y] = nm
                            dirty |= unitbits[y]
                            if not need[y]:
                                sapp(y)
                            need[y] |= 7 if nm & (nm - 1) == 0 else 4
            if dirty:
                todo = dirty
                dirty = 0
                while todo:
                    lsb = todo & -todo
                    ui = lsb.bit_length() - 1
                    todo ^= lsb
                    if n == 8:
                        a, b, c, d, e, f, g, h = units[ui]
                        once = masks[a]
                        twice = 0
                        mi = masks[b]; twice |= once & mi; once ^= mi
                        mi = masks[c]; twice |= once & mi; once ^= mi
                        mi = masks[d]; twice |= once & mi; once ^= mi
                        mi = masks[e]; twice |= once & mi; once ^= mi
                        mi = masks[f]; twice |= once & mi; once ^= mi
                        mi = masks[g]; twice |= once & mi; once ^= mi
                        mi = masks[h]; twice |= once & mi; once ^= mi
                    else:
                        once = 0
                        twice = 0
                        for i in units[ui]:
                            mi = masks[i]
                            twice |= once & mi
                            once ^= mi
                    hs = once & ~twice
                    if hs:
                        for i in units[ui]:
                            mi = masks[i]
                            if mi & (mi - 1):
                                nm = mi & hs
                                if nm and nm & (nm - 1) == 0:
                                    masks[i] = nm
                                    dirty |= unitbits[i]
                                    if not need[i]:
                                        sapp(i)
                                    need[i] |= 7
        return True

    def dfs(masks):
        pop = POP
        best = -1
        bestpop = 99
        for i, mx in enumerate(masks):
            p = pop[mx]
            if 1 < p < bestpop:
                best = i
                bestpop = p
                if p == 2:
                    break
        if best < 0:
            maxv = MAXV
            return [maxv[mx] for mx in masks]
        for v in vals[masks[best]]:
            nm = masks[:]
            nm[best] = 1 << (v - 1)
            if propagate(nm, (best,)):
                r = dfs(nm)
                if r is not None:
                    return r
        return None

    if not propagate(masks, range(m), root=True):
        return [0] * m
    result = dfs(masks)
    return result if result is not None else [0] * m


def solve_batch(data):
    ints = list(map(int, data.split()))
    if not ints:
        return ""
    pos = 1
    lines = []
    for _ in range(ints[0]):
        n = ints[pos]
        k = ints[pos + 1]
        pos += 2
        m = n * n
        givens = ints[pos:pos + m]
        pos += m
        greater = [[] for _ in range(m)]
        lesser = [[] for _ in range(m)]
        indeg = [0] * m
        for _ in range(k):
            a = ints[pos] * n + ints[pos + 1]
            b = ints[pos + 2] * n + ints[pos + 3]
            pos += 4
            greater[a].append(b)
            lesser[b].append(a)
            indeg[b] += 1
        sol = solve_one(n, givens, greater, lesser, indeg)
        for r in range(n):
            lines.append(" ".join(map(str, sol[r * n:(r + 1) * n])))
    return "\n".join(lines) + "\n" if lines else ""


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    if os.path.isdir(in_dir):
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                result = solve_batch(fh.read())
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_batch(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
