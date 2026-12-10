# A polynomial residual-degree gap from Boolean Kummer covers

The constant-imaginary [Boolean-section theorem](boolean_section_kummer_uniform_bound.md)
extends quantitatively to variable imaginary polynomials. Under its full,
equal-degree Boolean block hypotheses, **36 or more nonanchor polynomial rows
force**

\[
                 \max_i\deg Y_i>\frac d{250}.                 \tag{1}
\]

This is a theorem about polynomial families, not about Gaussian integers at
one radius. In particular, it does not interpolate integer rows or prove the
uniform lattice-point bound. The degree-gap proof uses the exact
[free graph-section collision-tree accounting](free_graph_section_collision_tree_kummer_accounting.md),
which allows nested collisions and unbranched full-row centers.

## A weighted-degree criterion

Let \(m\ge7\), and for every nonempty \(T\subseteq[m]\) let
\(H_T\in\mathbb C[t]\) be nonconstant of degree \(a_T\). Coefficientwise
conjugation is denoted by a bar. Suppose

\[
 P_i=K_i\prod_{T\ni i}H_T=X_i+iY_i,
 \qquad K_i\in\mathbb C^\times,\quad X_i,Y_i\in\mathbb R[t],
 \quad Y_i\ne0.                                           \tag{2}
\]

Set \(B=\prod_iY_i\), \(U_i=X_i\prod_{k\ne i}Y_k\), and assume the
\(U_i\) are distinct. For each pair put

\[
 n_T=H_T\bar H_T,\qquad
 G_{ij}=\prod_{T\supseteq\{i,j\}}n_T,\qquad
 D_{ij}=\deg G_{ij}=2\sum_{T\supseteq\{i,j\}}a_T,
 \qquad E=\max_i\deg U_i.                                \tag{3}
\]

We permit common roots among different blocks in this criterion. At each
finite root \(\alpha\), assume the subsets \(T\) for which
\(v_\alpha(n_T)>0\) form a laminar family: any two are nested or disjoint.
Two disjoint nested chains, as in a same-prime two-orientation profile, are
included. Define

\[
 S_0=2\sum_{|T|\ge2}a_T,\qquad
 S_1=2\sum_{|T|\ge2}|T|a_T,\qquad
 Q=\sum_{i<j}(E-D_{ij}).                                \tag{4}
\]

Every summand of \(Q\) is nonnegative. The following two simultaneous
inequalities are impossible:

\[
 \begin{aligned}
 16-4m+3mE+9S_0-2S_1+5Q&<0,\\
 32-8m-3mE+3S_1-5S_0&>0.                 \tag{5}
 \end{aligned}
\]

The criterion needs no prime-disjointness. Its laminar condition is an
explicit hypothesis, rather than an inference from polynomial norms.

For the proof, the imaginary part of \(\bar P_iP_j\) is
\(X_iY_j-X_jY_i\). Both products defining it are divisible by \(G_{ij}\),
so

\[
             U_i-U_j=G_{ij}R_{ij},\qquad R_{ij}\in\mathbb R[t].       \tag{6}
\]

View the graphs of the \(U_i\) as global sections of
\(\mathcal O_{\mathbb P^1}(E)\) on \(\mathbb F_E\). Each pair has
intersection number \(E\). At a root \(\alpha\) the laminar block
supports, repeated according to \(v_\alpha(n_T)\), define a **core
collision forest**: place larger nested supports before smaller ones,
and run disjoint chains in parallel. A block of size \(r\ge2\)
supplies one ideal center at each of its multiplicity layers.
Pairwise core contact is precisely
\(v_\alpha(G_{ij})\). Equation (6) says that the actual collision
partition at every layer coarsens this core partition. The total actual
pair contact beyond the core, including possible contacts at infinity, is
exactly \(Q\).

At a layer let one actual cluster of size \(R\) contain \(q\) core
clusters of sizes \(r_1,\ldots,r_q\ge2\) and \(u\) remaining singleton
rows. If \(q\ge1\), then \(R=\sum r_j+u\) and

\[
 \begin{aligned}
 (9-2R)-\sum_j(9-2r_j)&=-9(q-1)-2u\le0,\\
 (3R-5)-\sum_j(3r_j-5)&=5(q-1)+3u\ge0.                 \tag{7}
 \end{aligned}
\]

If \(q=0\), this actual center contributes at most \(5\) to the first
weight and at least \(1\) to the second. It consumes at least one unit
of the \(Q\) extra pair contacts. Summing over every finite layer and
infinity therefore gives

\[
 \sum_{\mathrm{actual}}(9-2r_v)\le9S_0-2S_1+5Q,
 \qquad
 \sum_{\mathrm{actual}}(3r_v-5)\ge3S_1-5S_0.          \tag{8}
\]

The free-tree calculation in the linked note gives, for the smooth
\(2^{m-1}\)-fold Kummer cover \(X\),

\[
 \frac{3c_2(X)-K_X^2}{2^{m-3}}
 \le16-4m+3mE+\sum_{\mathrm{actual}}(9-2r_v),
 \qquad
 \frac{4K_X^2}{2^{m-1}}
 \ge32-8m-3mE+\sum_{\mathrm{actual}}(3r_v-5).       \tag{9}
\]

The first bound includes full-row centers: their unbranched local term
is \(16-3m\le9-2m\) for \(m\ge7\). Equations (8)--(9) prove (5).
If (5) held, \(K_X^2>0\); also \(K_X\) has positive intersection with
the nef pullback of a general ruling fiber because \(m>4\). Riemann--Roch
then gives quadratic pluricanonical growth, as in the constant-imaginary
note. Thus \(X\) is of general type, while the first line of (5)
contradicts Bogomolov--Miyaoka--Yau.
For this inequality on smooth projective surfaces of general type,
including nonminimal surfaces, see
[Hirzebruch, Section 2.5](https://hirzebruch.mpim-bonn.mpg.de/244/1/hirzebrucharr.pdf).

## Equal-degree gap

Now assume every \(a_T=d\ge1\), and all \(H_T,\bar H_T\) are pairwise
coprime, including each block versus its conjugate. This implies the
laminar condition. The \(U_i\) are distinct: if \(U_i=U_j\), then
\(\bar P_iP_j=P_i\bar P_j\); at a root of an \(H_T\) with
\(i\in T,j\notin T\), its two sides are respectively nonzero and zero,
contrary to coprimality.

Write \(h=\max_i\deg Y_i\). If \(h>d/250\), (1) holds. Otherwise
\(h<D=2^{m-1}d=\deg P_i\), so \(\deg X_i=D\). With
\(y_i=\deg Y_i\),

\[
 E=D+\sum_i y_i-\min_i y_i=D+\Delta,
 \qquad 0\le\Delta\le(m-1)h,
 \qquad D_{ij}=D,
 \qquad Q=\binom m2\Delta.                         \tag{10}
\]

The binomial sums in the constant-imaginary note give from (5)

\[
 \begin{aligned}
 \frac{3c_2-K_X^2}{2^{m-3}}
 &\le16-4m-d\bigl[(m-36)2^{m-1}+14m+18\bigr]
       +\left(3m+5\binom m2\right)\Delta,\\
 \frac{4K_X^2}{2^{m-1}}
 &\ge32-8m+d\bigl[(3m-20)2^{m-1}+4m+10\bigr]-3m\Delta.
                                                               \tag{11}
 \end{aligned}
\]

For \(m=36\), the negative degree coefficient in the first line is
\(522\), whereas its error is at most
\((3m+5\binom m2)(m-1)d/250=456.12d\). For \(m\ge37\), the
negative coefficient is at least \(2^{m-1}\), while the error is at
most \(3m^3d/250<2^{m-1}d\). The constant \(16-4m\) is negative.
The last strict inequality holds at \(m=37\) and persists because
\(((m+1)/m)^3\le(38/37)^3<2\). For positivity in the second line,
use \(d\ge1\), \(3m-20\ge1\), and \(2^{m-1}\ge m^2\) for
\(m\ge36\). Dropping positive terms leaves the lower bound
\(32+d\,m(247m-1997)/250>0\). Both inequalities in (5) would
hold, a contradiction. This proves (1).

The conclusion is a fixed polynomial degree gap. It does not supply a
lower bound on the integer sizes of imaginary parts or pair residuals
in a single circle profile.

## A positive width at forty rows

The weighted criterion also tolerates genuinely unequal block degrees at
one fixed row count. Suppose \(m=40\), all \(a_T\) satisfy

\[
 \left|\frac{a_T}{d}-1\right|\le\eta=10^{-4},
 \qquad d\ge1,                                          \tag{12}
\]

and retain the laminar-root and distinct-\(U_i\) hypotheses above. Then
\(\max_i\deg Y_i>d\). In particular, a two-chain same-root core is
allowed; pairwise coprimality of the blocks is unnecessary for this
corollary.

Indeed, suppose \(h=\max_i\deg Y_i\le d\), and put
\(D_0=2^{39}d\). Since every row-product degree is at least
\((1-\eta)D_0>d\), each \(X_i\) has the full degree of \(P_i\).
Equations (3)--(4) give

\[
 E\le(1+\eta)D_0+39d,
 \qquad Q\le\binom{40}{2}(2\eta D_0+39d).             \tag{13}
\]

At equal degree, \(3S_1-5S_0=220D_0+170d\) and
\(9S_0-2S_1=-124D_0-578d\). The first sum has positive
termwise weights, so it is at least \((1-\eta)(220D_0+170d)\).
The second is at most its equal-degree value plus

\[
 \eta d\sum_{r=2}^{40}|18-4r|\binom{40}{r}
 \le196\eta D_0.                                      \tag{14}
\]

Consequently (9) and (13) give the explicit incompatible bounds

\[
 \begin{aligned}
 \frac{4K_X^2}{2^{39}}
 &\ge-288+(100-340\eta)D_0-(4510+170\eta)d>0,\\
 \frac{3c_2(X)-K_X^2}{2^{37}}
 &\le-144+(-4+8116\eta)D_0+156202d<0.             \tag{15}
 \end{aligned}
\]

At \(\eta=10^{-4}\), the coefficient of \(D_0\) in the second line
is \(-3.1884\), while \(D_0=2^{39}d\); both strict signs hold for
every \(d\ge1\). Bogomolov--Miyaoka--Yau again rules out the cover.

For a larger full Boolean family, choose any forty rows and group all
original factors with the same intersection with those forty labels.
Each grouped nonempty block contains exactly \(2^{m-40}\) original
blocks, so its degree lies within the same relative \(\eta\) of
\(d'=2^{m-40}d\). Intersecting a laminar support family with the
chosen labels preserves laminarity. Thus the same conclusion applies
to every \(m\ge40\): some selected imaginary polynomial has degree
\(>d'\), provided the grouped row functions remain distinct.

The [exact checker](check_free_graph_section_collision_tree_kummer.py)
checks 36 jet forests with 64,348 centers, 2,901 partition coarsenings,
135 equal-degree substitutions
for \(36\le m\le80\), and four positive-width substitutions using rational
arithmetic. These checks complement the proof; they do not verify an
integer-height analogue. The
[ordinary digit-lift counterfamily](integer_digit_lift_small_residual_obstruction.md)
shows why a small numerical imaginary part alone cannot justify replacing
its polynomial degree by a small value.
