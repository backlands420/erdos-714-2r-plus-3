"""Checks for RESEARCH.md (n = 2r+3). Standard library only.
1. the inequalities used for r >= 46 (tested for r < 3000);
2. the constructions, directly, for r = 3..30;
3. the finite game for r = 6..45: can three deletions always make some union of components have r vertices?
A component is (size, t) with t = edges - vertices (-1 tree, 0 one cycle, ...; 99 = connected, t unknown)."""
import sys
from functools import lru_cache
from itertools import combinations
from math import isqrt

def K(r):
    q = 4*(r+3); s = isqrt(q)
    return 3 + s + (s*s < q)

# ---------- 1
for r in range(46, 3000):
    k = K(r); assert 2*k <= r+3 and 3*k <= r+8 and k <= r-1 and 2*k-5 <= r
for r in range(3, 3000):
    assert K(r) == min(L+t for t in range(2, 2*isqrt(r)+9) for L in range(3, 2*isqrt(r)+9) if (t-1)*(L-2) >= r+3)

# ---------- 2
def construction(r):
    s = K(r)-3; a, b = s//2, s-s//2
    t, L = a+1, b+2; N = r+1+L
    assert t >= 3 and 2*t <= N <= t*(L-2) and N <= 2*r+3
    y = (L-4)//3; x = L-4-2*y
    P = [[(i, (i+1) % (2*t)), y] for i in range(2*t)] + [[(i, i+t), x] for i in range(t)]
    extra = sum(w for _, w in P) - (N-2*t); assert extra >= 0
    for _ in range(extra): max(P, key=lambda z: z[1])[1] -= 1
    E = []; k = 2*t
    for (u, v), w in P:
        for _ in range(w): E.append((u, k)); u = k; k += 1
        E.append((u, v))
    assert k == N and len(E) == N+t == r+1+K(r) and len(set(E)) == len(E)
    return E, N

def good(r, E, N):
    n = 2*r+3; adj = [0]*n
    for a, b in E: adj[a] |= 1 << b; adj[b] |= 1 << a
    iso = n-N
    for j in range(max(0, 3-iso), 4):
        for D in combinations(range(N), j):
            left = (1 << N)-1
            for d in D: left &= ~(1 << d)
            S = 1
            for _ in range(iso-(3-j)): S |= S << 1
            while left:
                c = f = left & -left
                while f:
                    v = (f & -f).bit_length()-1; f &= f-1
                    q = adj[v] & left & ~c; c |= q; f |= q
                left &= ~c; S |= S << bin(c).count('1')
            if S >> r & 1: return False
    return True

# ---------- 3
def sums(sz):
    S = 1
    for a in sz: S |= S << a
    return S
def W(a, b): return (1 << (b+1))-(1 << a)
def plist(total, mx, S, win):
    """partitions of total into parts <= mx whose subset sums, added to S, avoid win"""
    out = []
    def rec(left, m, S, cur):
        if S & win: return
        if left == 0: out.append(tuple(cur)); return
        for a in range(min(m, left), 0, -1): rec(left-a, a, S | S << a, cur+[a])
    rec(total, mx, S, []); return out
def types(sz, c):
    """all ways to give the sizes values t >= -1 with sum of (t+1) <= c"""
    if not sz: yield (); return
    s = sz[0]
    for t in range(-1, min(c-1, s*(s-1)//2-s)+1):
        for z in types(sz[1:], c-t-1): yield ((s, t),)+z
def st(x): return tuple(sorted(x))
def game(r):
    @lru_cache(None)
    def win(state, d):
        if sums(s for s, _ in state) & W(r, r+d): return True
        if d == 0: return False
        for i, (s, t) in enumerate(state):
            if s == 1 or (i and state[i-1] == (s, t)): continue
            rest = state[:i]+state[i+1:]; SR = sums(a for a, _ in rest)
            # (G1) a non-cut vertex
            if win(st(rest+((s-1, -1 if t == -1 else 99),)), d-1): return True
            # (G2) average degree < 3: isolate a vertex of degree <= 2 with two deletions
            if t < 99 and d >= 2 and s >= 4 and 2*t < s and \
               all(win(st(rest+((1, -1),)+tuple((a, 99) for a in p)), d-2) for p in plist(s-3, s-3, SR | SR << 1, W(r, r+d-2))): return True
            if t == -1:
                w = W(r, r+d-1)
                # (G3) a vertex whose branches away from a root have <= m vertices each and >= m in all
                for m in range(1, s//2+1):
                    ok = True
                    for tot in range(m, s):
                        c0 = s-1-tot
                        for p in plist(tot, m, SR | SR << c0, w):
                            if not win(st(rest+tuple((a, -1) for a in p)+(((c0, -1),) if c0 else ())), d-1): ok = False; break
                        if not ok: break
                    if ok: return True
                # (G4) a centroid
                if all(win(st(rest+tuple((a, -1) for a in p)), d-1) for p in plist(s-1, s//2, SR, w)): return True
            elif t in (0, 1) and d >= 2:
                # (G5) two vertices of a block, or else one cut vertex, leave parts <= s/2
                if all(win(st(rest+q), d-2) for p in plist(s-2, s//2, SR, W(r, r+d-2)) for q in types(p, t)) and \
                   all(win(st(rest+q), d-1) for p in plist(s-1, s//2, SR, W(r, r+d-1)) for q in types(p, t+1)): return True
            elif 2 <= t < 99 and d >= 3:
                # (G6) the Lemma
                M = max(s-(-(-s//t))-2, s//2)
                if all(win(st(rest+tuple((a, 99) for a in p)), 0) for p in plist(s-3, min(M, s-3), SR, W(r, r))): return True
        return False
    return win
def sizes(r):
    n = 2*r+3; k = K(r); w = W(r, r+3)
    def rec(left, m, S, cur):
        if S & w: return
        if left == 0:
            if len(cur)+k-r-3 >= 0: yield tuple(cur), len(cur)+k-r-3
            return
        for a in range(min(m, left), 0, -1): yield from rec(left-a, a, S | S << a, cur+[a])
    yield from rec(n, n, 1, [])

if __name__ == '__main__':
    print("inequalities ok", flush=True)
    for r in range(3, 31):
        E, N = construction(r); assert good(r, E, N), r
    print("constructions r = 3..30 ok", flush=True)
    for r in range(6, 46):
        win = game(r); left = []; num = 0
        for sz, c in sizes(r):
            for q in types(sz, c):
                num += 1
                if not win(st(q), 3): left.append(st(q))
        print("r =", r, "states", num, "left for core3.c:", sorted(set(left)), flush=True)
    # (7,15): cores with a tree of 11 or 12 vertices; one vertex leaves parts <= 7
    win = game(7)
    assert all(win(st(q+((1, -1), (1, -1))), 2) for p in plist(14, 7, 0b111, W(7, 9)) for q in types(p, 3))
    print("r = 7, C = 15 with a heavy tree ok")
