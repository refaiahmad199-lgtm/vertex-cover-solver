#!/usr/bin/env python3
"""Exact minimum vertex cover, N <= 40, built for least CPU.

Method: bitmask branch-and-bound (branch on a maximum-degree vertex:
take it, or leave it and take all its neighbours) wrapped in exact
kernelisation -- isolated vertices vanish, a leaf forces its neighbour
into the cover -- plus connected-component decomposition, memoisation
on the active vertex mask, a maximal-matching lower bound, a
clique-cover lower bound for dense graphs, and greedy upper bounds.
Paths/cycles (max degree <= 2 after reduction) are closed-form.
"""
import glob
import os
import sys

sys.setrecursionlimit(10000)


class Solver:
    __slots__ = ("adj", "memo", "loops")

    def __init__(self, n, edges):
        adj = [0] * n
        loops = 0
        for u, v in edges:
            if u == v:
                loops |= 1 << u          # a self-loop forces its vertex
            else:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        self.adj = adj
        self.memo = {}
        self.loops = loops

    # ---- bounds ----------------------------------------------------
    def matching_lb(self, mask):
        """Size of a greedy maximal matching: a valid lower bound."""
        adj = self.adj
        free = mask
        cnt = 0
        while free:
            lsb = free & -free
            v = lsb.bit_length() - 1
            nbrs = adj[v] & free & ~lsb
            if nbrs:
                u = nbrs & -nbrs
                free &= ~lsb & ~u
                cnt += 1
            else:
                free &= ~lsb
        return cnt

    def clique_cover_lb(self, mask):
        """N - (greedy clique cover) lower-bounds the cover; strong
        when the graph is dense and matching bounds are weak."""
        adj = self.adj
        rest = mask
        classes = 0
        while rest:
            classes += 1
            lsb = rest & -rest
            v = lsb.bit_length() - 1
            rest &= ~lsb
            cand = adj[v] & rest          # must stay adjacent to class
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                rest &= ~lsb
                cand &= adj[v]
        return mask.bit_count() - classes

    def greedy_ub(self, mask):
        adj = self.adj
        # Greedy max-degree cover.
        m, cnt = mask, 0
        while m:
            best_v, best_d = -1, 0
            mm = m
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                d = (adj[v] & m).bit_count()
                if d > best_d:
                    best_v, best_d = v, d
                mm &= ~lsb
            if best_d == 0:
                break
            cnt += 1
            m &= ~(1 << best_v)
        # Greedy independent set (min degree first) -> complement cover.
        m, indep = mask, 0
        while m:
            best_v, best_d = -1, 10 ** 9
            mm = m
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                d = (adj[v] & m).bit_count()
                if d < best_d:
                    best_v, best_d = v, d
                mm &= ~lsb
            indep += 1
            m &= ~((1 << best_v) | adj[best_v])
        return min(cnt, mask.bit_count() - indep)

    # ---- kernelisation ---------------------------------------------
    def reduce(self, mask):
        """Exact kernelisation.  Isolated vertices vanish; a leaf
        forces its neighbour in; a degree-2 vertex whose neighbours
        are adjacent (a triangle) forces both neighbours in -- any
        optimum using the degree-2 vertex plus one neighbour can swap
        it for the other neighbour without uncovering an edge.
        Returns (mask, forced_count)."""
        adj = self.adj
        forced = 0
        while mask:
            changed = False
            mm = mask
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                mm &= ~lsb
                if not mask & lsb:
                    continue
                nbrs = adj[v] & mask
                d = nbrs.bit_count()
                if d == 0:
                    mask &= ~lsb
                    changed = True
                elif d == 1:
                    # Neighbour covers the leaf edge in some optimum.
                    mask &= ~nbrs & ~lsb
                    forced += 1
                    changed = True
                elif d == 2:
                    a_bit = nbrs & -nbrs
                    a = a_bit.bit_length() - 1
                    if adj[a] & nbrs & ~a_bit:
                        mask &= ~nbrs & ~lsb
                        forced += 2
                        changed = True
            if not changed:
                break
        return mask, forced

    def components(self, mask):
        adj = self.adj
        comps = []
        rest = mask
        while rest:
            seed = rest & -rest
            comp = seed
            frontier = seed
            while frontier:
                nxt = 0
                f = frontier
                while f:
                    lsb = f & -f
                    nxt |= adj[lsb.bit_length() - 1]
                    f &= ~lsb
                frontier = nxt & rest & ~comp
                comp |= frontier
            comps.append(comp)
            rest &= ~comp
        return comps

    # ---- exact search ----------------------------------------------
    def solve(self, mask, ub):
        """Exact min cover of `mask` if it is < ub; otherwise some
        value >= ub (pruned, not memoised as exact)."""
        hit = self.memo.get(mask)
        if hit is not None:
            return hit
        mask, forced = self.reduce(mask)
        if not mask:
            return forced
        if forced >= ub:
            return forced
        comps = self.components(mask)
        if len(comps) > 1:
            total = forced
            for comp in comps:
                total += self.solve(comp, ub - total)
                if total >= ub:
                    return total
            self.memo[mask] = total
            return total

        n = mask.bit_count()
        lb = self.matching_lb(mask)
        if lb * 2 < n:  # dense-ish: clique cover may say more
            lb = max(lb, self.clique_cover_lb(mask))
        if forced + lb >= ub:
            return forced + lb
        local_ub = min(ub - forced, self.greedy_ub(mask))
        if lb >= local_ub:
            self.memo[mask] = forced + lb
            return forced + lb

        # Branch vertex: maximum degree, ties broken by the neighbours'
        # total degree (both branches then shrink the graph most).
        # This scan also detects paths/cycles via best_d.
        adj = self.adj
        best_v, best_d, best_nbrs, best_score = -1, -1, 0, -1
        mm = mask
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            nbrs = adj[v] & mask
            d = nbrs.bit_count()
            if d >= best_d:
                score = 0
                nn = nbrs
                while nn:
                    bit = nn & -nn
                    score += (adj[bit.bit_length() - 1] & mask).bit_count()
                    nn &= ~bit
                if d > best_d or score > best_score:
                    best_v, best_d, best_nbrs, best_score = v, d, nbrs, score
            mm &= ~lsb
        if best_d <= 2:
            # A single cycle (leaves were reduced away): ceil(n/2).
            ans = forced + (n + 1) // 2
            self.memo[mask] = ans
            return ans

        bit = 1 << best_v
        # Branch 1: take v.  Branch 2: leave v, take all neighbours.
        # Try the cheaper-looking side first so `ub` tightens early.
        if best_d <= 3:
            first = 1 + self.solve(mask & ~bit, local_ub - 1)
            if first <= lb:
                self.memo[mask] = forced + first
                return forced + first
            local_ub = min(local_ub, first)
            second = best_d + self.solve(mask & ~bit & ~best_nbrs,
                                         local_ub - best_d)
            ans = min(first, second)
        else:
            second = best_d + self.solve(mask & ~bit & ~best_nbrs,
                                         local_ub - best_d)
            if second <= lb:
                self.memo[mask] = forced + second
                return forced + second
            local_ub = min(local_ub, second)
            first = 1 + self.solve(mask & ~bit, local_ub - 1)
            ans = min(first, second)
        if ans < ub - forced:
            self.memo[mask] = forced + ans
        return forced + ans

    def answer(self, n):
        if n == 0:
            return 0
        rest = ((1 << n) - 1) & ~self.loops
        return self.loops.bit_count() + self.solve(rest, n + 1)


def solve_text(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    it = iter(nums)
    t = next(it)
    out = []
    pos = 1
    for _ in range(t):
        if pos >= len(nums):
            break
        n, m = nums[pos], nums[pos + 1]
        pos += 2
        raw = nums[pos:pos + 2 * m]
        pos += 2 * m
        # Accept either 0-based or 1-based labels, decided per graph:
        # a label equal to n can only be 1-based, a 0 only 0-based.
        # (If neither appears the two readings are isomorphic.)
        base = 1 if n in raw else 0
        edges = [(raw[i] - base, raw[i + 1] - base)
                 for i in range(0, len(raw) - 1, 2)]
        out.append(str(Solver(n, edges).answer(n)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    inputs = sorted(glob.glob("/input/*.in"))
    if inputs:
        os.makedirs("/output", exist_ok=True)
        for path in inputs:
            with open(path, "rb") as fh:
                result = solve_text(fh.read())
            name = os.path.splitext(os.path.basename(path))[0]
            with open(os.path.join("/output", name + ".out"), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
