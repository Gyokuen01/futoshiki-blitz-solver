"""Futoshiki Blitz solver.

Reads a batch of Futoshiki puzzles from the single file in the input
directory (MAKEFUN_INPUT_DIR, else /input) and writes the solved grids
to the matching file in the output directory (MAKEFUN_OUTPUT_DIR, else
/output).  When no input directory is present it falls back to reading
standard input and writing standard output, which is how the public
sample command is run by hand.

Method: every cell keeps a bitmask of its possible values.  A work
stack holds the cells whose mask just shrank; propagation removes a
settled value from its row and column peers and pushes each
inequality's bound through its other cell (the larger cell must beat
the smaller cell's minimum, the smaller cell must stay under the
larger cell's maximum), so bounds travel through empty cells instead
of only being checked against filled ones.  Before the search starts,
the longest inequality chain ending and starting at each cell trims
its mask from both ends.  When propagation stalls, a hidden-single
sweep looks for a value that fits in only one cell of a row or column,
found with two bitmask accumulators per line.  Branching picks the
open cell with the fewest candidates (ties go to the cell touching
the most inequalities) and tries its values smallest first, copying
the mask list for each guess.  Minimum and maximum of every mask up
to eight bits are precomputed once, since propagation asks for them
on every shrink.
"""

import os
import sys

MASK_MIN = [0] * 256
MASK_MAX = [0] * 256
for _mask in range(1, 256):
    MASK_MIN[_mask] = (_mask & -_mask).bit_length()
    MASK_MAX[_mask] = _mask.bit_length()
CLEAR_UP_TO = [(1 << v) - 1 for v in range(10)]
KEEP_BELOW = [(1 << (v - 1)) - 1 if v else 0 for v in range(10)]


def solve_one(n, grid, ineq):
    """Return the solved grid as a flat list of ints, row by row."""
    cells = n * n
    full = (1 << n) - 1
    masks = [full] * cells
    for i, v in enumerate(grid):
        if v:
            masks[i] = 1 << (v - 1)

    peers = []
    for r in range(n):
        for c in range(n):
            row = [r * n + cc for cc in range(n) if cc != c]
            col = [rr * n + c for rr in range(n) if rr != r]
            peers.append(tuple(row + col))
    greater = [[] for _ in range(cells)]
    smaller = [[] for _ in range(cells)]
    for a, b in ineq:
        greater[a].append(b)
        smaller[b].append(a)
    degree = [len(greater[i]) + len(smaller[i]) for i in range(cells)]
    lines = []
    for r in range(n):
        lines.append(tuple(range(r * n, r * n + n)))
    for c in range(n):
        lines.append(tuple(rr * n + c for rr in range(n)))

    # Longest inequality chain through each cell bounds its value:
    # a cell with a chain of L smaller cells below it is at least L+1,
    # and with a chain of U larger cells above it at most N-U.
    lo = [1] * cells
    hi = [n] * cells
    for _ in range(n):
        changed = False
        for a, b in ineq:
            if lo[b] < lo[a] + 1:
                lo[b] = lo[a] + 1
                changed = True
            if hi[a] > hi[b] - 1:
                hi[a] = hi[b] - 1
                changed = True
        if not changed:
            break
    for i in range(cells):
        keep = ((1 << hi[i]) - 1) & ~((1 << (lo[i] - 1)) - 1)
        masks[i] &= keep

    def propagate(m, stack):
        in_stack = bytearray(cells)
        for i in stack:
            in_stack[i] = 1
        while stack:
            i = stack.pop()
            in_stack[i] = 0
            mi = m[i]
            if mi == 0:
                return False
            if mi & (mi - 1) == 0:
                for p in peers[i]:
                    mp = m[p]
                    if mp & mi:
                        if mp == mi:
                            return False
                        mp &= ~mi
                        if mp == 0:
                            return False
                        m[p] = mp
                        if not in_stack[p]:
                            in_stack[p] = 1
                            stack.append(p)
            mn = MASK_MIN[mi]
            if mn > 1:
                clear_low = CLEAR_UP_TO[mn]
                for b in greater[i]:
                    mb = m[b]
                    nb = mb & ~clear_low
                    if nb != mb:
                        if nb == 0:
                            return False
                        m[b] = nb
                        if not in_stack[b]:
                            in_stack[b] = 1
                            stack.append(b)
            mx = MASK_MAX[mi]
            if mx < n:
                keep_low = KEEP_BELOW[mx]
                for a in smaller[i]:
                    ma = m[a]
                    na = ma & keep_low
                    if na != ma:
                        if na == 0:
                            return False
                        m[a] = na
                        if not in_stack[a]:
                            in_stack[a] = 1
                            stack.append(a)
        return True

    def hidden_singles(m):
        """Assign values that fit in one cell of a row/column.

        Returns a list of newly settled cells, [] if none, or None on
        contradiction.
        """
        settled = []
        for line in lines:
            seen = 0
            dup = 0
            for i in line:
                mi = m[i]
                dup |= seen & mi
                seen |= mi
            if seen != full:
                return None
            singles = seen & ~dup
            while singles:
                bit = singles & -singles
                singles &= singles - 1
                found = False
                for i in line:
                    if m[i] & bit:
                        found = True
                        if m[i] != bit:
                            m[i] = bit
                            settled.append(i)
                        break
                if not found:
                    return None
        return settled

    def search(m):
        while True:
            settled = hidden_singles(m)
            if settled is None:
                return None
            if not settled:
                break
            if not propagate(m, settled):
                return None
        best = -1
        best_count = n + 1
        best_degree = -1
        for i in range(cells):
            mi = m[i]
            if mi & (mi - 1):
                count = mi.bit_count()
                if count < best_count or (
                    count == best_count and degree[i] > best_degree
                ):
                    best = i
                    best_count = count
                    best_degree = degree[i]
        if best < 0:
            return m
        rest = m[best]
        while rest:
            bit = rest & -rest
            rest &= rest - 1
            trial = m[:]
            trial[best] = bit
            if propagate(trial, [best]):
                solved = search(trial)
                if solved is not None:
                    return solved
        return None

    if not propagate(masks, list(range(cells))):
        return grid
    solved = search(masks)
    if solved is None:
        return grid
    return [MASK_MAX[m] for m in solved]


def run(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    pos = 1
    out_lines = []
    for _ in range(nums[0]):
        n = nums[pos]
        k = nums[pos + 1]
        pos += 2
        grid = nums[pos:pos + n * n]
        pos += n * n
        ineq = []
        for _ in range(k):
            r1, c1, r2, c2 = nums[pos:pos + 4]
            pos += 4
            ineq.append((r1 * n + c1, r2 * n + c2))
        solved = solve_one(n, grid, ineq)
        for r in range(n):
            out_lines.append(" ".join(map(str, solved[r * n:(r + 1) * n])))
    return "\n".join(out_lines) + "\n"


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    names = []
    if os.path.isdir(in_dir):
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                data = fh.read()
            text = run(data)
            out_name = name[:-3] + ".out"
            with open(os.path.join(out_dir, out_name), "w") as fh:
                fh.write(text)
    else:
        sys.stdout.write(run(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
