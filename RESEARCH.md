# Erdős Problem 714: the exact value of ex(2r+3; K_{r,r}) for every r

**Label: partial result (a finite regime, n = 2r+3). It says nothing about the asymptotic question, whether ex(n;K_{r,r}) >> n^(2-1/r).**

## Result
The working report of erdosproblemaday.com on #714 (28 July 2026) does n = 2r and n = 2r+1. Our earlier note (github.com/backlands420/erdos-714-near-complete) does n = 2r+2; the same value for n = 2r+2 was obtained independently by Fernando Moreno Ruiz (github.com/f3rnandomoreno/erdos-714-krr-on-2r-plus-2-vertices, same day), with an exhaustive search for r <= 10. This is n = 2r+3, and here the answer is a closed formula.

**Theorem.** ex(2r+3;K_{r,r}) = C(2r+3,2) - (r + 4 + ceil(2 sqrt(r+3))) for every r >= 3, and ex(7;K_{2,2}) = 9 (12 missing edges, one more than the formula).

| r | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 20 | 30 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| missing edges | 12 | 14 | 15 | 16 | 18 | 19 | 20 | 22 | 23 | 24 | 25 | 34 | 46 |

(The value for r = 2 is the classical ex(7;C4) = 9.)

**Status of the parts.** Upper bound on the missing edges: written proof for all r >= 3. Lower bound: written proof for r >= 46; for 6 <= r <= 45 the same Lemma plus a finite check by computer (`check_proof.py`, and `core3.c` for r = 6, 7, 8, 10); for r <= 5 a complete enumeration (`enumerate.c`).

Notation: s = ceil(2 sqrt(r+3)) and K = 3+s, so the claim is that r+1+K edges are missing. For positive integers a, b with ab >= r+3 we have a+b >= s, and floor(s/2) ceil(s/2) = floor(s^2/4) >= r+3. Hence
(*) K = min{ L+t : t >= 2, L >= 3, (t-1)(L-2) >= r+3 }.

## Reformulation
Let H be the complement of G, on n = 2r+3 vertices. G contains K_{r,r} iff for some set D of 3 vertices the component sizes of H-D have a subset sum r. H is *good* if this never happens. We want the least number of edges of a good H.

**Remark (free deletions).** If after deleting d <= 3 vertices some union of components has r+i vertices with 0 <= i <= 3-d, then H is not good: delete i more vertices in the union and 3-d-i outside it.

## Construction (r+1+K edges, r >= 3)
Let a = floor(s/2), b = ceil(s/2), t = a+1, L = b+2, N = r+1+L = r+3+b. As r >= 3, s >= 5, so t >= 3 and L >= 5. We have
- N <= ab+b = t(L-2);
- N >= 2t: (s-1)^2/4 < r+3 gives r+3 >= a^2+1 if b = a+1, and r+3 >= a(a-1)+1 if b = a (then a >= 3); in both cases r+3+b >= 2a+2;
- N <= 2r+3, that is b <= r: b <= (s+1)/2 <= sqrt(r+3)+1 <= r for r >= 4, and b = 3 for r = 3.

Let F be the Moebius ladder on 2t >= 6 vertices i mod 2t, with rim edges i,i+1 and rungs i,i+t. It is simple, cubic and has no triangle.
*Every edge cut of F with at most 3 edges isolates a single vertex.* Let X be a proper nonempty vertex set with |X| <= t and at most 3 cut edges. The number of cut rim edges is even and positive, so it is 2, and X is an arc of the rim. As |X| <= t, all |X| rungs at X are cut. So |X| = 1.

Choose y = floor((L-4)/3) and x = L-4-2y. Subdividing each rim edge with y and each rung with x vertices would give 2t+t(L-4) = t(L-2) >= N vertices; use fewer subdivision vertices so that the result C has exactly N. Then the interior vertices of the three edges at any vertex of F number at most L-4 in all. C has N+t = r+1+K edges, and H is C plus 2r+3-N isolated vertices.

*H is good.* For r = 3 this is checked directly (`check_proof.py`); let r >= 4, so that t >= 4 (r = 4, 5, 6 have s = 6, a = 3). Delete 3 vertices, at most 3 of them in C. Each deleted vertex of C is a vertex of F or lies on an edge of F, which it cuts. We show that C keeps a component with at least N-L = r+1 of the 2r remaining vertices; then no subset sum is r.
Let F' be F without the deleted vertices and cut edges.
- Suppose F' is disconnected, and split its components in two nonempty classes. Add the deleted vertices of F one at a time to the two sides, each to a side where it has at least as many neighbours already placed. Each adds at most 1 edge to the cut, and each cut edge adds at most 1. So the two enlarged sides have a cut of at most 3 edges, hence exactly 3, all three deletions lie in C, and one side is a single vertex. If F' had three or more components, then grouping them as one against the others and using the previous sentence for each of them would make each a single vertex and F would have at most 6 vertices if there are three; with four or more, a grouping two against two is impossible. As 2t >= 8, F' has exactly two components, one of them a single vertex v, and the three deletions hit the three edges at v, one each (at the far end or in the interior). Lost: v, the 3 deleted vertices, and at most L-4-(number of deletions in the interior) others. So at most L vertices of C are lost.
- Suppose F' is connected. Only interior vertices between two deleted vertices on the same subdivided edge are lost besides D. Two deleted vertices on one edge: at most (L-4)+3. Three deleted vertices u, v, w giving two such edges uv and vw: these are adjacent edges, again at most (L-4)+3. Three such edges would be a triangle. So fewer than L vertices are lost.

## Lemma
**Let C be a connected graph with N vertices and N+t edges, t >= 2, N >= 4. Then some set D of at most 3 vertices leaves only components with at most max(N - ceil(N/t) - 2, floor(N/2)) vertices.**

*Proof.* Look at the block tree of C. Either some vertex v leaves only components with at most N/2 vertices, and we are done, or there is a block Q such that, w(u) being the number of vertices attached to C through u in Q (u included), all w(u) <= N/2. (Otherwise every cut vertex and every block points to a neighbour in the block tree on whose side lie more than N/2 vertices, and two neighbours would point at each other.) If Q is an edge, delete its ends.

*Splitting a path.* Suppose a cyclic sequence of weights, each at most N/2, has total N, where one item may stand for the whole connected rest of C. Delete a first vertex, and move a second one along until the weight from the first to it, both included, is at least N/2. The part between has less than N/2 and the part beyond at most N/2. This settles the case that Q is a cycle. It also settles the case that some path of Q with interior vertices of degree 2 in Q has interior weight more than N/2: take the end u of the path as the first vertex; the second one stops inside the path.

Otherwise Q is a subdivision of a 2-connected loopless multigraph F with all degrees >= 3, with excess t' = e(F)-v(F), 1 <= t' <= t. Write W_e for the interior weight of the edge e of F, W_e <= N/2. If t' = 1, F has two vertices and three parallel edges; delete the two vertices. Let t' >= 2.

Suppose L' is an integer such that every D with |D| <= 3 leaves a component with at least N-L' vertices, where N-L' > N/2. Call it the big component. We prove N <= t(L'-2). This is enough: if N-ceil(N/t)-1 > N/2, take L' = ceil(N/t)+1: then t(L'-2) < N, so some D leaves only components with at most N-L'-1 vertices, as claimed. If not, take the largest L' with N-L' > N/2; it is smaller than ceil(N/t)+1, so again some D has all components smaller than N-L', the least integer above N/2.

(a) *A vertex v of degree 3 in F*, with edges e1, e2, e3 to u1, u2, u3 (not all equal, as t' >= 2 and F is 2-connected). Delete the u_i. Let S be the component of v, with w(v)+W_{e1}+W_{e2}+W_{e3} vertices. If S had more than N/2 vertices, move the deleted vertices one after another along their edges towards v, one step at a time, until the component of v has at most N/2 vertices (this happens at the latest when it is only v and what hangs at it). Just before, it had more than N/2, and the difference is the last vertex passed and what hangs at it; so what lies outside has less than N/2, and what hangs at a vertex has less than N/2. (If u1 = u2 = u, the deletions are u, u3 and a free one. Slide the free one along one of the two parallel edges, then u itself along the other. If one of them has no interior vertex, and at most one can as C is simple, u stays deleted and the free one slides along the other edge. S is the same set with D = {u, u3}, so S has at most N/2 vertices there too.) That contradicts the assumption. So the big component is neither S nor hanging at a u_i, and
 w(v)+W_{e1}+W_{e2}+W_{e3}+w(u1)+w(u2)+w(u3) <= L' if the u_i are distinct.
If u1 = u2 = u, delete u, u3 and one vertex y of the big component left by {u,u3}. The new big component is not S, so it is in the rest, and w(v)+sum W+w(u)+w(u3)+1 <= L'. So in all cases
 sum W_{ei} <= L' - w(v) - sum w(u_i) + delta, delta = w(u)-1 if u is a double neighbour, 0 if there is none.
(b) *A vertex v of degree d >= 4 in F.* For two edges e, f at v, to u and u', delete v, u, u'. The parts W_e, W_f and hanging parts have at most N/2, so w(v)+W_e+W_f+w(u)+w(u') <= L', and if u = u' a third deletion y as before gives the same with w(u') replaced by 1. Add over the C(d,2) pairs and divide by d-1:
 sum W_e <= (d/2)(L'-w(v)) - sum w(u_e) + delta, delta = sum over neighbours u of C(m,2)(w(u)-1)/(d-1), m = number of edges vu.
As m <= d, each term of delta is at most (m/2)(w(u)-1). In (a), m = 2 and the same holds.

Add (a) and (b) over all v in F. The left side is 2 sum W. The deltas charge each u at most (deg(u)/2)(w(u)-1). With N = sum W + sum w,
 2N <= sum_v [ c(v)(L'-w) - dw + 2w + (d/2)(w-1) ], d = deg(v), w = w(v), c = 1 if d = 3 and c = d/2 if d >= 4.
For d = 3 the bracket is L'-2w+(3/2)(w-1) <= L'-2. For d >= 4 it is (d/2)L'-(d-2)w-d/2 <= (d/2)L'-(3d/2-2) = (d-2)(L'-2)-(d/2-2)(L'-1) <= (d-2)(L'-2). So 2N <= (L'-2) sum (d-2) = 2t'(L'-2) <= 2t(L'-2). QED

**Case t <= 1.** The same proof shows that at most 2 deletions leave only parts with at most N/2 vertices; more exactly, either one vertex v does it, or two vertices of a 2-connected block or cycle Q do. (If Q is a single edge uv, then w(u)+w(v) = N with both at most N/2, so both are N/2 and deleting u alone is enough.) In the second case the cyclomatic number has dropped by at least 1, as the first deleted vertex is on a cycle.

## Lower bound for r >= 46
For r >= 46: K <= 4+2 sqrt(r+3) and u = sqrt(r+3) >= 7 give 3K <= 12+6u <= u^2+5 = r+8; also 2K <= r+3, K <= r-1 and 2K-5 <= r. Let H be good with at most r+K edges, p components, and cyclomatic numbers c(X) of its components X. Then p >= n-(r+K)+sum c(X) = r+3-K+sum c(X).

**Step 1: some component has at least r+4 vertices.** By the Remark with d = 0, no subset of the component sizes has a sum in [r,r+3]. Suppose all sizes are at most r-1. The sum of (size-1) is n-p <= r+K. Let there be j sizes >= 5, with sum B, so B-j <= r+K. Put them in decreasing order into two groups, each into the group with the smaller sum; let s1 <= s2 be the final sums and a the last size put into the second group. If a was one of the first two, s2 = a <= r-1. If not, a <= (B-5(j-3))/3, and s2 <= (B+a)/2 <= (4(B-j)-j+15)/6 <= (4(r+K)+12)/6 <= r+3, as 2K <= r+3. So s2 <= r-1 in any case. Add the sizes 1, ..., 4 one at a time to s2: the final sum is n-s1 >= r+4, and steps of at most 4 cannot jump over the four values r, ..., r+3. Contradiction.

**Step 2.** Let C be that component, |C| = N = r+1+L, L >= 3, with N+t edges, t >= -1. The other q = p-1 components have T = r+2-L vertices; let x = T-q. They have at least x edges, so r+1+L+t+x <= r+K, that is x <= K-1-L-t. In particular L <= K <= r-1, so N/2 <= r.
*Some D of 3 vertices of C leaves all components of C-D with at most r vertices.* For t <= 1, use the case t <= 1 of the Lemma and add arbitrary vertices to D. For t >= 2, use the Lemma: N-ceil(N/t)-2 <= r means ceil(N/t) >= L-1, that is N > t(L-2). If N <= t(L-2), then (t-1)(L-2) >= N-(L-2) = r+3 and L+t >= K by (*), but L+t <= K-1.

**Step 3.** The components of C-D have N-3 = r+L-2 vertices in all, each at most r. Some union has between L-2 and r vertices: if the largest has at least L-2, take it; if not, add them one at a time in steps of at most L-3, which cannot jump over that interval since r >= 2L-5. The other components have every subset sum 0, ..., T = r+2-L: at most x of the sizes exceed 1, so at least q-x = T-2x are 1, no size exceeds x+1, and T >= 3x, because r+2-L >= 3(K-1-L-t) follows from 3K <= r+8 <= r+5+2L+3t. So the union can be completed to exactly r, and H is not good. This proves the theorem for r >= 46.

## Lower bound for 6 <= r <= 45 (finite check)
Let H have at most r+K edges, and give each component its size and its excess t_i = edges - vertices. Then sum (t_i+1) <= p+K-r-3. `check_proof.py` runs over all multisets of sizes with sum 2r+3 without a subset sum in [r,r+3] and all such values t_i. For each it plays this game: we delete up to 3 vertices with one of the moves below, the opponent chooses any outcome the move allows, and we win when the Remark applies.
- (G1) A non-cut vertex: a component of size s becomes a connected one of size s-1.
- (G2) If 2t < s, s >= 4, some vertex has degree <= 2 (the average degree is below 3). Two deletions isolate it; the other s-3 vertices split in any way. (If its degree is 1, the second deletion is any other vertex.)
- (G3) In a tree, for m < s: root it and take a lowest vertex with at least m+1 vertices in its subtree. Deleting it leaves branches with at most m vertices each and at least m in all, and one more part.
- (G4) A centroid of a tree leaves parts of at most s/2.
- (G5) For t = 0, 1: the case t <= 1 of the Lemma, with the opponent choosing which of the two cases holds; the excesses of the parts satisfy sum (t_i+1) <= t in the case of two deletions and <= t+1 in the case of one.
- (G6) For t >= 2: the Lemma.

We win in every state for r = 9 and 11 <= r <= 45. For r = 6, 7, 8, 10 a few states remain, all with one component C of excess 2 and trees:
r = 6: (11|2,2), (11|3,1); r = 7: (12|3,2), (12|4,1), (13|2,2), (13|3,1), (15|1,1); r = 8: (13|2,2,2), (13|4,1,1); r = 10: (15|2,2,2,2), (15|5,1,1,1).
`core3.c` runs over all possible C in them: its 2-core is a subdivision of one of the 15 connected multigraphs with cyclomatic number 3 and minimum degree >= 3 (`kernels.py`), and each vertex u of the 2-core carries a tree part of w(u)-1 further vertices. After deleting u only the subset sums 0 and w(u)-1 of that part are used, so the shape of the trees does not matter. At most 3 deletions in the 2-core suffice always, except for 56 weighted cores for (15|1,1), which have a vertex with w(u) = 11 or 12. There some vertex of C leaves only parts of at most 7 vertices: otherwise, by the block-tree step of the Lemma, there would be a block with all w <= 7.5; it is not in the 2-core, because of the weight 11 or 12, and it is not a bridge, because 15 is odd. So the game of `check_proof.py` from there, with two deletions left, is won for every outcome.

## Lower bound for r <= 5
`./enumerate 14 3 5` runs over all graphs without isolated vertices with at most 14 edges, up to isomorphism, padded with isolated vertices. The least number of edges of a good H is 12, 12, 14 for r = 2, 3, 4, and there is none with at most 14 edges for r = 5, where the construction has 15. `./enumerate 15 3 6` (2960520 graphs with 15 edges) also gives the minimum 15 for r = 5 and nothing with at most 15 edges for r = 6, which agrees with the finite check above.

## Files
- `check_proof.py` (Python, standard library, about 2 minutes): inequalities for r < 3000, constructions checked directly for r = 3..30, the game for r = 6..45.
- `core3.c`, `kernels.py`: the remaining states. `./core3 r |C| others...`, for example `./core3 7 12 2 3`.
- `enumerate.c`: the complete enumeration. The numbers of graphs with 1, ..., 14 edges agree with OEIS A000664.
```
python check_proof.py
clang -O2 -w core3.c -o core3 && ./core3 10 15 2 2 2 2
clang -O2 -w enumerate.c -o enumerate && ./enumerate 14 3 5
```
The game of `check_proof.py` for 7 <= r <= 45 has not been confirmed by a second program.

## Review
A separate AI agent, without access to our reasoning, checked the text by hand and found no false step; it asked for four small clarifications, now made. It ran `check_proof.py` and `core3.c` and got the same results, and `enumerate.c` up to 13 edges only. With its own code it
- tested the Lemma by brute force on 8548 random connected graphs with at most 26 vertices (no failure; the bound is attained in 186);
- checked the constructions for r = 3..16;
- repeated the core check for r = 6, 7, 8 (same conclusion), but not the two cases for r = 10;
- searched by annealing for a good H with one edge fewer, r = 3..8, and found none (weak evidence).
It did not write its own version of the game.

## Novelty
On 22 December 2026 we found no earlier statement of this value (web search, GitHub, submissions on #714 at erdosproblemaday.com). A search miss is not proof of novelty. The bipartite analogue near n = 2t has been studied (Griggs and Ouyang; Balbuena, García-Vázquez, Marcote and Valenzuela), and we did not check those papers in full. We did not read erdosproblems.com.

## Who did what
Question, proof, programs and text by Claude (Anthropic, in Claude Code) working for backlands420. No human has checked the mathematics.
