# Kummer-cover accounting for free collision trees of graph sections

This note gives exact Chern bookkeeping for nested collisions of holomorphic
graph sections. It extends the single-chain calculation in the
[Boolean-section Kummer note](boolean_section_kummer_uniform_bound.md).
It is an accounting result, not a bound for arbitrary circle profiles: a
profile-specific estimate on collision trees is still needed to make the
Bogomolov--Miyaoka--Yau deficit negative.

## Setup and free centers

Let $B$ be a smooth projective curve of genus $g$, let $L$ be a line bundle
of degree $e$, and let $s_1,\ldots,s_m$ be distinct global sections of $L$,
with $m\ge3$. Compactify the total space of $L$ to
$Y_0=\mathbb P(\mathcal O_B\oplus L)$. If $C_0$ is the infinity section and
$F$ a fiber, then
\[
C_0^2=-e,\quad C_0\cdot F=1,\quad F^2=0,\quad
S_i\equiv C_0+eF,\quad
K_{Y_0}\equiv -2C_0+(2g-2-e)F,
\]
where $S_i$ is the graph of $s_i$.

Blow up every point where at least two strict graph sections meet, repeating
until their strict transforms are pairwise disjoint. At a center $v$, let
$T_v\subseteq[m]$ be the set of strict sections through it and
$r_v=|T_v|\ge2$. The centers form a forest: children of $v$ are later
collision centers on the new exceptional, with disjoint sets $T_w\subseteq
T_v$.

Every center is **free**, meaning it lies on at most one earlier exceptional.
Use local coordinates $(x,u)$ at a center, with the incoming exceptional, if
present, given by $x=0$, and write the graph germs as $u=f_i(x)$ with
$f_i(0)=0$. Blow up in the chart $u=xv$. The new exceptional is $x=0$ and
the graph transforms meet it at the finite slopes $v=f_i'(0)$. The strict
transform of the incoming exceptional meets the new exceptional in the other
chart, at $v=\infty$. Therefore a child collision center is never at the
intersection of two exceptional curves. This argument repeats at every
child center.

The graph hypothesis matters here. A section of $L$ has a finite fiber
coordinate in every local trivialization, including above infinity when
$B=\mathbb P^1$; its graph is disjoint from the infinity section. Also
$(u-s_i)/(u-s_1)$ is a global rational function on $Y_0$: numerator and
denominator transform by the same line-bundle transition function. Its
divisor is exactly $S_i-S_1$, so it has no vertical or infinity-section
branch component. Meromorphic functions with unaccounted poles are outside
this setup; their pole fibers must be included in the divisor.

## Kummer labels and smoothness

Adjoin square roots of $(u-s_i)/(u-s_1)$ for $2\le i\le m$. The cover has
degree $q=2^{m-1}$: valuations on $S_i$ show that the square classes are
independent. Write $b_i\in(\mathbb F_2)^{m-1}$ for the section inertia
labels. They are nonzero and distinct, with the sole relation
$\sum_{i=1}^m b_i=0$.

At center $v$, let $x_v\in\{0,1\}$ be the branch status of its incoming
exceptional ($x_v=0$ at roots), and let $q_v$ be its inertia label, with
$q_v=0$ when it is unbranched. The new exceptional has label and branch
status
\[
q'_v=q_v+\sum_{i\in T_v}b_i,\qquad
\epsilon_v=1_{q'_v\ne0}.
\]
For a child center, $x_v=\epsilon_{\operatorname{parent}(v)}$.

The normalized cover is smooth after this resolution. To check labels,
represent a label as $b_U=\sum_{i\in U}b_i$; the only ambiguity is
$U\leftrightarrow U^c$. At a center with section set $T_v$, the incoming
support $U$ is either disjoint from $T_v$ or contains $T_v$. At a root take
$U=\varnothing$. After the blowup the new support is $U\triangle T_v$,
which contains $T_v$ in the first case and is disjoint from it in the
second; the property persists at children.

For $|T_v|\ge2$, a nonzero new label cannot equal any $b_i$ with $i\in T_v$:
a support containing $T_v$ is neither $\{i\}$ nor $[m]\setminus\{i\}$, and
a support disjoint from $T_v$ cannot be either. Parent and child exceptional
labels, when both nonzero, are distinct because their difference is
$b_{T_v}\ne0$. Thus every branch-divisor node has two distinct nonzero
labels, independent over $\mathbb F_2$. The local cover is smooth at nodes
and along each smooth branch.

A root with $T_v=[m]$ is allowed: its new label is zero and it is
unbranched. Full-section centers can only continue along an unbranched
prefix; proper descendants satisfy the support argument above.

## Exact node count

Let $c_v$ be the number of children of $v$, and set
\[
s_v=r_v-\sum_{w\text{ child of }v}r_w.
\]
This is the number of sections that split off in singleton directions after
the blowup at $v$. The resolved branch divisor has
\[
N=\sum_v\left(x_v\epsilon_v+\epsilon_v s_v\right)
 =\sum_v\left((\epsilon_v-x_v)r_v+x_v\epsilon_v\right)
\tag{1}
\]
nodes. The first term counts a node between incoming and new exceptionals
when both branch; the second counts nodes where a branched new exceptional
meets singleton sections. A child blowup moves its section cluster to a
finite point and leaves the old exceptional intersection at infinity, so
these are all nodes. The second equality follows from the definition of
$s_v$ and $x_w=\epsilon_v$ for each child $w$.

## Chern formulas

Set $J=K_Y+B/2$ on the final blown-up ruled surface, where $B$ is the
reduced branch divisor. At center $v$, there are $r_v+x_v$ branch
components through the point. Under blowup, the new exceptional coefficient
in $J$, relative to the pullback, is
\[
1-\frac{r_v+x_v}{2}+\frac{\epsilon_v}{2}
=\frac{2-r_v-x_v+\epsilon_v}{2}.
\]
Thus, with $K_4=4K_X^2/q=4J^2$,
\[
K_4=m(m-4)e+8(m-4)(g-1)-\sum_v\kappa_v,\qquad
\kappa_v=(r_v+x_v-2-\epsilon_v)^2.
\tag{2}
\]

For the Euler number, $e(Y)=4(1-g)+s$, where $s$ is the number of centers.
The branch divisor has $m$ genus-$g$ sections and
$b=\sum_v\epsilon_v$ rational exceptional components; its Euler number is
$2m(1-g)+2b-N$. The cover has $q,q/2,q/4$ points over a generic point off
the branch, a smooth branch point, and a node, respectively. Hence, with
$E_4=4c_2(X)/q$,
\[
E_4=4(m-4)(g-1)+4s-4b+N
=4(m-4)(g-1)+\sum_v L_v,
\]
\[
L_v=4(1-\epsilon_v)+(\epsilon_v-x_v)r_v+x_v\epsilon_v.
\tag{3}
\]
The center types and their pair-corrected deficit contributions are
\[
\begin{array}{c|c|c|c}
(x_v,\epsilon_v)&\kappa_v&L_v&
\kappa_v+3L_v-r_v(r_v-1)\\\hline
(0,0)&(r_v-2)^2&4&16-3r_v\\
(0,1)&(r_v-3)^2&r_v&9-2r_v\\
(1,0)&(r_v-1)^2&4-r_v&13-4r_v\\
(1,1)&(r_v-2)^2&1&7-3r_v
\end{array}
\tag{4}
\]
Type $(0,0)$ occurs only for $T_v=[m]$: the XOR of a proper nonempty
subset of section labels is nonzero. Such centers have $r_v=m$ and form
unbranched full-section prefixes. The other three types occur for proper
clusters. For $m\ge7$, the type $(0,0)$ contribution $16-3m$ is also at
most $9-2m$, so every local contribution in (4) is at most $9-2r_v$ in
the large-$m$ range.

Every pair of distinct sections has intersection number $e$. Each blowup
lowers local intersection multiplicity by one for every pair in $T_v$.
Since the resolution separates all pairs,
\[
\sum_v\binom{r_v}{2}=\binom m2e.
\tag{5}
\]
Combining (2)--(5), the exact BMY deficit is
\[
3E_4-K_4
=4(m-4)(g-1)+3me
+\sum_v\bigl(\kappa_v+3L_v-r_v(r_v-1)\bigr).
\tag{6}
\]

There is also a useful lower bound for $K_4$. Directly from (4),
\[
r_v(r_v-1)-\kappa_v
=(3r_v-5)+2(r_v-2)(\epsilon_v-x_v)+x_v\epsilon_v
+(1-x_v)(1-\epsilon_v).
\]
The potentially signed tree sum is nonnegative:
\[
\sum_v(r_v-2)(\epsilon_v-x_v)
=\sum_v\epsilon_v\left(r_v-2-\sum_{w\text{ child}}(r_w-2)\right)
=\sum_v\epsilon_v(s_v+2c_v-2)\ge0.
\]
If $c_v=0$, then $s_v=r_v\ge2$; if $c_v\ge1$, then
$s_v\ge0$ and $2c_v-2\ge0$. It follows that
\[
K_4\ge8(m-4)(g-1)-3me+\sum_v(3r_v-5).
\tag{7}
\]

Equations (1)--(7) reduce nested graph-section collisions to explicit tree
statistics. They do not alone imply a uniform row bound: that requires the
specific polynomial or arithmetic profile to control the number and sizes
of centers, in particular the sum of $9-2r_v$ in (6).

The [polynomial residual-degree gap](variable_imaginary_boolean_kummer_gap.md)
supplies such a bound for laminar Boolean root profiles, including varying
imaginary parts and a fixed positive tolerance in the block degrees.
The [exact checker](check_free_graph_section_collision_tree_kummer.py)
tests sampled jet forests, local labels, partition coarsenings, and the
degree-gap constants. It does not prove the geometric resolution argument.
