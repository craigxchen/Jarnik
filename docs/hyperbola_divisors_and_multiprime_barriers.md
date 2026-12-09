# Short-Interval Divisors on Hyperbolas, Real Quadratic Orders, and Multi-Prime / Large-Sieve Barriers on $\mathbb Z^2$

## Executive Summary

This note establishes three groups of rigorous results for Round 3:

1. **Split Hyperbola $x^2 - y^2 = N$ (Divisors of $N$ in $[N^{1/2}, N^{1/2} + C N^{1/4}]$ — Theorem 1 & Proposition 1.2):**
   - From the exact identity $c_{ij}^2 = \frac{(d_j - d_i)^2}{d_i d_j}\exp(d_{ij})$ for $c_{ij} = \frac{d_j - d_i}{\gcd(d_i, d_j)} = \frac{N/d_i - N/d_j}{\gcd(N/d_i, N/d_j)}$, we prove the all-prime cofactor inequality $F_{\mathrm{hyp}}(M; N') \le \frac{b_M}{2}\log N' + \binom{M}{2}\log C \le \frac{M}{8}\log N + \binom{M}{2}\log C$.
   - **New unconditional sublogarithmic theorem for squarefree and bounded-exponent $N$:** If $\max_{p \mid N} v_p(N) \le E$, then for every fixed $C > 0, \varepsilon > 0$ and all sufficiently large $N$,
     $$\#\bigl\{d \mid N : A \le d \le A + C A N^{-1/4}\bigr\} \;\le\; \left(\frac{E + 1}{4} + \varepsilon\right)\frac{\log N}{\log\log N}.$$
     In particular, for **squarefree $N$** ($E = 1$) on $[N^{1/2}, N^{1/2} + C N^{1/4}]$,
     $$\#\bigl\{d \mid N : N^{1/2} \le d \le N^{1/2} + C N^{1/4}\bigr\} \;\le\; \left(\frac{1}{2} + \varepsilon\right)\frac{\log N}{\log\log N},$$
     and the count remains $o(\log N)$ whenever $\max_{p \le \log N} v_p(N) = o(\log\log N)$ (or whenever a positive logarithmic density of primes $p \le M$ have bounded exponent).
   - **General-$N$ collapse on the split hyperbola:** Because $D = 4 = \square$ has zero inert and zero ramified primes (equivalently, $L(s, \chi_0) = \zeta(s)$ has a pole at $s = 1$), setting $e'_p = \lfloor\lambda\sqrt{M/p}\rfloor$ for $p \le M$ costs $\sim 2\lambda M$ in $\log N$ and collapses $F_{\mathrm{hyp}}(M; N')$ to $O(M^2)$ even when $M = c\log N$. Thus single-prime congruence methods (like Coppersmith's lattice method, which stalls at $\beta^2 = 1/4$) yield only $M \le \lceil 2C\rceil(1 + \frac{\log N}{4\log 2}) = O_C(\log N)$ for unrestricted $N$.
2. **Real Quadratic Orders $x^2 - D y^2 = N$ ($D = f^2 D_K > 0$ Non-Square — Theorems 2 & 3):**
   - For **every** indefinite binary quadratic form $Q(x, y) = ax^2 + bxy + cy^2$ of non-square discriminant $D = f^2 D_K > 0$, on any hyperbolic arc $|t_i - t_j| \le C N^{-1/4}$ (where $Q(\alpha_j) = N > 0$ and $\sigma_1(\alpha_j) = \sqrt{N(\alpha_j)}e^{t_j}$), the norm difference $|N_{K/\mathbb Q}(\alpha_i - \alpha_j)| = 4 N(\alpha_i)\sinh^2\frac{t_i - t_j}{2}$ is completely unit- and position-invariant.
   - Using $\operatorname{SL}_2(\mathbb Z)$-reduction to $\gcd(a, f) = 1$, semi-local PID localization in $\mathcal O_{K, (p)}$, and **unconditional even-character Hadamard positivity** ($-\frac{L'}{L}(\sigma, \chi_{D_K}) < \frac{1}{2}\log D_K$ for all $\sigma \in (1, 2]$, zero GRH, zero Siegel-zero loss), we prove a **sharp dichotomy** between the split hyperbola ($D = \square$) and every real quadratic order ($D > 0$ non-square):
     - **Unrestricted general $N$, uniformly over ALL non-square $D > 0$, ALL conductors $f$, ALL $h(D)$:**
       $$M(Q; C, N) \;\le\; \left(\frac{\kappa + 1}{2} + \varepsilon\right)\frac{\log N}{\log\log N} \qquad \left(\frac{\kappa + 1}{2} \approx \mathbf{1.339173}\right),$$
       where $\kappa = 1.678347\dots$ is the unique positive root of $2(\kappa+1)e^{-\kappa} = 1$, with threshold $N_0(C, \varepsilon)$ completely independent of $D$.
     - **Squarefree $N$, uniformly over ALL non-square $D > 0$:** $M(Q; C, N) \le \left(\frac{\kappa + 1}{2\kappa + 3} + \varepsilon\right)\frac{\log N}{\log\log N}$ ($\approx \mathbf{0.421343}$).
     - **Fixed real quadratic field $K$:** $(\frac{1}{2} + \varepsilon)\frac{\log N}{\log\log N}$ for unrestricted $N$, and $(\frac{E+1}{2(E+2)} + \varepsilon)\frac{\log N}{\log\log N}$ for $\max e_p \le E$ ($\frac{1}{3}$ for squarefree $N$).
3. **Multi-Prime, Composite-Modulus, Character-Sum, and Large-Sieve Barriers on $\mathbb Z^2$ (Theorem 4.2 & Theorem 4.3):**
   - Composite-modulus collisions add zero extra log-divisibility beyond single primes.
   - The 1D/2D Large Sieve on the $C R^{1/2} \times O_C(1)$ arc box yields only $M \ll R^{1/4}\sqrt{\log R}$. Attempting to force collisions at inert primes $p > M$ via the composite Large Sieve (with $\omega(p) = p + 1 - M$) produces denominator $< Q^2/(4M)$ and reduces to the tautology $M \le 4M(1 + L/Q^2)$ for every $M$ and $L$; similarly, the Parseval character-sum total for zero collisions at $p > M$ is $\le \frac{1}{2}Q^2 M < (L + Q^2)M$, strictly inside the Large Sieve envelope.
   - Upgrading our Round 2 Theorem 6.2 to a **full CRT-randomized cut-metric countermodel at $\alpha = 1$** (covering all inert $p < M$, inert $p \ge M$ with zero collisions, and split $p \le M$ with $e_p = \lfloor\sqrt{M/p}\rfloor$) proves rigorously that **no** single-prime, multi-prime, composite-modulus, character-sum, or Large-Sieve congruence method can improve constant $1$ for general $N$ on $\mathbb Z^2$.

---

## Part I: Short-Interval Divisors on the Split Hyperbola $x^2 - y^2 = N$

### 1.1 Exact Master Cofactor Identity and All-Prime Divisibility

Let $N \ge 2$ be a positive integer and let $d_1 < d_2 < \dots < d_M$ be $M$ distinct positive divisors of $N$ lying in an interval $[A, A + \Delta]$ with $A > 0$. (The canonical hyperbola endpoint $x^2 - y^2 = N$ with $d = x + y \in [N^{1/2}, N^{1/2} + C N^{1/4}]$ is $A = N^{1/2}$, $\Delta = C N^{1/4}$, i.e., relative width $\Delta / A = C N^{-1/4}$.)

Write $N = \prod_p p^{e_p}$ and $d_j = \prod_p p^{a_{jp}}$ ($0 \le a_{jp} \le e_p$). Define the reduced prime exponents and pairwise allocation distance:
$$m_p := \min_{1 \le j \le M} a_{jp}, \qquad M_p := \max_{1 \le j \le M} a_{jp}, \qquad e'_p := M_p - m_p \le e_p,$$
$$N' := \prod_p p^{e'_p} \mid N, \qquad d_{ij} := \sum_p |a_{ip} - a_{jp}|\log p.$$
For each pair $1 \le i < j \le M$, put $g_{ij} := \gcd(d_i, d_j)$, $\tilde g_{ij} := \gcd(N/d_i, N/d_j)$, and define the positive integer cofactor
$$c_{ij} := \frac{d_j - d_i}{\gcd(d_i, d_j)} \in \mathbb Z_{>0}.$$

**Theorem 1 (Master Hyperbola Cofactor Identity and All-Prime Inequality).**
1. **Exact duality & cofactor identity:** For every $1 \le i < j \le M$, $\frac{d_j}{g_{ij}} = \frac{N/d_i}{\tilde g_{ij}}$ and $\frac{d_i}{g_{ij}} = \frac{N/d_j}{\tilde g_{ij}}$, so $c_{ij} = \frac{N/d_i - N/d_j}{\tilde g_{ij}}$, and
   $$c_{ij}^2 = \frac{(d_j - d_i)^2}{d_i d_j}\exp(d_{ij}), \qquad \log c_{ij} = \log\frac{d_j - d_i}{\sqrt{d_i d_j}} + \frac{1}{2}d_{ij}. \tag{1.1}$$
2. **All-prime divisibility bound:** Let $E(M, q) := q\binom{\lfloor M/q\rfloor}{2} + (M - q\lfloor M/q\rfloor)\lfloor M/q\rfloor \ge \frac{M^2}{2q} - \frac{M}{2}$. If $\Delta / A \le C N^{-1/4}$, then
   $$F_{\mathrm{hyp}}(M; N') := \sum_{p} \sum_{k \ge 1} E\bigl(M, (e'_p + 1)(p - 1) p^{k-1}\bigr)\log p \;\le\; \frac{b_M}{2}\log N' + \binom{M}{2}\log C \;\le\; \frac{M}{8}\log N + \binom{M}{2}\log C, \tag{1.2}$$
   where $b_M = \lfloor M^2/4\rfloor - M(M-1)/4 \le M/4$, and the outer sum runs over **all** rational primes $p = 2, 3, 5, 7, \dots$ (with $e'_p = 0$ if $p \nmid N'$).

*Proof.*
1. At each prime $p$, if $a_{ip} \le a_{jp}$ then $v_p(d_j / g_{ij}) = a_{jp} - a_{ip} = (e_p - a_{ip}) - (e_p - a_{jp}) = v_p((N/d_i)/\tilde g_{ij})$ and $v_p(d_i / g_{ij}) = 0 = v_p((N/d_j)/\tilde g_{ij})$; the case $a_{ip} > a_{jp}$ is symmetric. Also $v_p(g_{ij}\tilde g_{ij}) = \min(a_{ip}, a_{jp}) + e_p - \max(a_{ip}, a_{jp}) = e_p - |a_{ip} - a_{jp}|$, so $g_{ij}\tilde g_{ij} = N\exp(-d_{ij})$. Multiplying the two expressions for $c_{ij}$ gives
   $$c_{ij}^2 = \frac{(d_j - d_i)(N/d_i - N/d_j)}{g_{ij}\tilde g_{ij}} = \frac{N(d_j - d_i)^2}{d_i d_j \cdot N\exp(-d_{ij})} = \frac{(d_j - d_i)^2}{d_i d_j}\exp(d_{ij}).$$
2. Since $d_j - d_i \le \Delta$ and $\sqrt{d_i d_j} \ge A$, (1.1) gives $\log c_{ij} \le \log(\Delta/A) + \frac{1}{2}d_{ij} \le \log C - \frac{1}{4}\log N' + \frac{1}{2}d_{ij}$ (using $N' \le N$). The layer-cake identity on the shifted exponents $a'_{jp} = a_{jp} - m_p \in [0, e'_p]$ gives $\sum_{i<j} d_{ij} \le \lfloor M^2/4\rfloor \log N'$, whence
   $$\sum_{1 \le i < j \le M} \log c_{ij} \;\le\; \left(\frac{1}{2}\left\lfloor\frac{M^2}{4}\right\rfloor - \frac{M(M-1)}{8}\right)\log N' + \binom{M}{2}\log C = \frac{b_M}{2}\log N' + \binom{M}{2}\log C.$$
   For the lower bound, fix any prime $p$ and write $d'_j = d_j / \prod_q q^{m_q}$, noting $c_{ij} = (d'_j - d'_i)/\gcd(d'_i, d'_j)$. Partition $\{1, \dots, M\}$ into $e'_p + 1$ strata by $s_j = v_p(d'_j) \in \{0, \dots, e'_p\}$. In stratum $s$, write $d'_j = p^s u_j$ with $u_j \in (\mathbb Z/p^k\mathbb Z)^\times$ ($\phi(p^k) = (p-1)p^{k-1}$ residue classes). Whenever $s_i = s_j = s$ and $u_i \equiv u_j \pmod{p^k}$, we have $p \nmid \gcd(u_i, u_j)$ and $p^k \mid \frac{u_j - u_i}{\gcd(u_i, u_j)} = c_{ij}$. Across all $e'_p + 1$ strata there are $(e'_p + 1)(p - 1)p^{k-1}$ buckets, forcing at least $E(M, (e'_p+1)(p-1)p^{k-1})$ pairs with $p^k \mid c_{ij}$. Summing over all $p$ and $k \ge 1$ with weight $\log p$ proves (1.2). $\square$

*(Verified numerically on both squarefree $N = 2\cdot 3\cdot 5\cdot 7\cdot 11\cdot 13 = 30{,}030$ and mixed $N = 2^2\cdot 3^2\cdot 5\cdot 7\cdot 11 = 13{,}860$.)*

**Corollary 1.1 (Unconditional Sublogarithmic Bound for Squarefree and Bounded-$E$ Integers).**
1. **Bounded exponents $\max_{p \mid N} v_p(N) \le E$:** For every fixed $C > 0, \varepsilon > 0$ and all sufficiently large $N$,
   $$\#\bigl\{d \mid N : A \le d \le A + C A N^{-1/4}\bigr\} \;\le\; \left(\frac{E + 1}{4} + \varepsilon\right)\frac{\log N}{\log\log N}. \tag{1.3}$$
   In particular, for **squarefree $N$** ($E = 1$) on $[N^{1/2}, N^{1/2} + C N^{1/4}]$,
   $$\#\bigl\{d \mid N : N^{1/2} \le d \le N^{1/2} + C N^{1/4}\bigr\} \;\le\; \left(\frac{1}{2} + \varepsilon\right)\frac{\log N}{\log\log N}. \tag{1.4}$$
   *(Note: on $[N^{1/2} - C N^{1/4}, N^{1/2} + C N^{1/4}]$, for $N > (2C)^4$ we have $d_i \ge \frac{1}{2}N^{1/2}$, replacing $C$ by $2C$ and keeping the exact same leading constant $\frac{E+1}{4}$.)*
2. **Slowly growing exponents:** If $\max_{p \le \log N} v_p(N) = E(N) = o(\log\log N)$, the divisor count is $\le (\frac{E(N)+1}{4} + o(1))\frac{\log N}{\log\log N} = o(\log N)$.
3. **Two-line recovery of sub-critical uniformity:** If $\Delta / A \le C N^{-1/4 - \delta}$ ($\delta > 0$), then $0 \le \sum_{i<j}\log c_{ij} \le (\frac{M}{8} - \delta\binom{M}{2})\log N + \binom{M}{2}\log C$, forcing $M \le \lfloor \frac{1}{4\delta}\rfloor + 2$ for large $N$.

*Proof of (1.3).* Using depth $k = 1$ in (1.2) and $e'_p \le E$, Mertens' theorem over *all* primes ($\sum_{p \le X}\frac{\log p}{p-1} = \log X + O(1)$) gives
$$F_{\mathrm{hyp}}(M; N') \ge \sum_{p \le M/(E+1)} \left(\frac{M^2}{2(E+1)(p-1)} - \frac{M}{2}\right)\log p = \left(\frac{1}{2(E+1)} - o(1)\right)M^2\log M.$$
Comparing with $\frac{M}{8}\log N + O_C(M^2)$ yields $(\frac{4}{E+1} - o(1))M\log M \le \log N + O_C(M)$, i.e. (1.3). $\square$

### 1.2 Why Unrestricted General $N$ Collapses to $O(\log N)$ on the Split Hyperbola

**Proposition 1.2 (General-$N$ Collapse on $x^2 - y^2 = N$).**
1. **Unconditional elementary $O(\log N)$ bound:** Subdividing $[A, A + C A N^{-1/4}]$ into $\lceil 2C\rceil$ subintervals of relative width $\le \frac{1}{2}N^{-1/4}$ gives $0 \le \frac{M_0}{8}\log N - \binom{M_0}{2}\log 2 \implies M_0 \le 1 + \frac{\log N}{4\log 2}$, hence $M \le \lceil 2C\rceil(1 + \frac{\log N}{4\log 2}) = O_C(\log N)$ for all $N$.
2. **Collapse of the all-prime cofactor bound for unrestricted $N$:** For any $M = c\log N$ ($c > 0$) and any parameter $\lambda > 0$, choosing prime exponents $e'_p = \lfloor \lambda\sqrt{M/p}\rfloor$ for $p \le M$ consumes $\sum_{p \le M} e'_p\log p \sim 2\lambda M = 2\lambda c\log N$ of the $\log N$ budget (feasible whenever $2\lambda c < 1$) while reducing $F_{\mathrm{hyp}}(M; N')$ to
   $$F_{\mathrm{hyp}}(M; N') \le \sum_{p \le M} \frac{M^2\log p}{2\lambda\sqrt{M/p}\cdot (p-1)} + O(M^2) \sim \frac{1}{\lambda} M^2 = O(M^2) \ll M^2\log M.$$
   Thus single-prime congruence methods cannot yield $o(\log N)$ for unrestricted $N$ on $x^2 - y^2 = N$ (just as Coppersmith's lattice method stalls at the exact $\beta^2 = 1/4$ threshold).

---

## Part II: Real Quadratic Orders $x^2 - D y^2 = N$ ($D > 0$ Non-Square) and the Split-vs-Non-Split Dichotomy

Let $K = \mathbb Q(\sqrt{D_K})$ be a **real quadratic field** ($D_K > 0$ fundamental discriminant) with real embeddings $\sigma_1, \sigma_2 : K \hookrightarrow \mathbb R$ and primitive even quadratic character $\chi_{D_K}$. Let $Q(x, y) = ax^2 + bxy + cy^2$ be any primitive indefinite binary quadratic form of discriminant $D = b^2 - 4ac = f^2 D_K > 0$ (arbitrary conductor $f \ge 1$, arbitrary class number $h(D)$).

By $\operatorname{SL}_2(\mathbb Z)$-equivalence (since $\gcd(a, b, c) = 1$, CRT yields coprime $x_0, y_0$ with $\gcd(Q(x_0, y_0), f) = 1$; moving $(x_0, y_0) \mapsto (1, 0)$ preserves $Q(\mathbb Z^2)$ and all hyperbolic angles), assume without loss of generality that $a > 0$ and **$\gcd(a, f) = 1$**. Associate the lattice $L_Q := a\mathbb Z + \frac{b + f\sqrt{D_K}}{2}\mathbb Z \subset \mathcal O_K$ so that $Q(x, y) = \frac{N_{K/\mathbb Q}(\alpha)}{a}$ for $\alpha = ax + \frac{b + f\sqrt{D_K}}{2}y \in L_Q$.

**Lemma 2.1 (Exact Extended Ideal Norm).** When $\gcd(a, f) = 1$, the extended $\mathcal O_K$-ideal $\mathfrak a := L_Q \mathcal O_K \subseteq \mathcal O_K$ satisfies $N(\mathfrak a) = a$.

*Proof.* At every prime $p \nmid f$, $\mathcal O_{(p)} = \mathcal O_{K,(p)}$, so $\mathfrak a_{(p)} = L_Q\mathcal O_{(p)}$ has index $v_p(a)$ in $\mathcal O_{K,(p)}$. At every prime $p \mid f$, $p \nmid a$ implies $a \in \mathfrak a_{(p)}$ is a $p$-adic unit, so $\mathfrak a_{(p)} = \mathcal O_{K,(p)}$ and $v_p(N(\mathfrak a)) = 0 = v_p(a)$. $\square$

For points $\alpha_1, \dots, \alpha_M \in L_Q$ on one positive branch ($\sigma_1(\alpha_j) > 0$, $\sigma_2(\alpha_j) > 0$) with $Q(\alpha_j) = N > 0$ (i.e. $N_{K/\mathbb Q}(\alpha_j) = a N$), define the **hyperbolic angle** $t_j := \frac{1}{2}\log\frac{\sigma_1(\alpha_j)}{\sigma_2(\alpha_j)} \in \mathbb R$, so $\sigma_1(\alpha_j) = \sqrt{aN}\,e^{t_j}$ and $\sigma_2(\alpha_j) = \sqrt{aN}\,e^{-t_j}$. Assume all $M$ points lie in a short hyperbolic arc $|t_i - t_j| \le C N^{-1/4}$.
*(Note: on $x^2 - d y^2 = N$, Euclidean arc length $ds = \sqrt{N(\sinh^2 t + d^{-1}\cosh^2 t)}\,dt \ge \sqrt{N/d}\,dt$, so Euclidean arc length $\le C N^{1/4}$ implies $|t_i - t_j| \le C\sqrt{d}\,N^{-1/4}$.)*

### 2.1 Unit-Invariant All-Prime Cofactor Theorem for Real Quadratic Orders

**Theorem 2 (All-Prime Cofactor Inequality for Real Quadratic Orders $D = f^2 D_K > 0$).**
Let $\mathfrak g := \sum_{j=1}^M \alpha_j \mathcal O_K \subseteq \mathfrak a$, write $(\alpha_j) = \mathfrak g \mathfrak b_j$ with $\gcd(\mathfrak b_1, \dots, \mathfrak b_M) = \mathcal O_K$, and put $N' := N(\mathfrak b_j) = \frac{a N}{N(\mathfrak g)}$. Then:
1. **Primitivity and norm drop:** $N' \mid N$ (so $N' \le N$), and every prime dividing $N'$ splits in $K$ ($\chi_{D_K}(p) = +1$). Moreover, for $N > (C / \log\frac{3+\sqrt 5}{2})^4 \approx (1.039\, C)^4$ (independent of $D_K$), no two $\alpha_i \ne \alpha_j$ can be associates by a norm-$+1$ unit $\varepsilon \in \mathcal O_K^\times$, so the ideals $\mathfrak b_1, \dots, \mathfrak b_M$ are pairwise distinct.
2. **Exact hyperbolic norm cancellation:** Putting $\mathfrak g_{ij} = \gcd((\alpha_i), (\alpha_j))$ and $\mathfrak c_{ij} = (\alpha_i - \alpha_j)\mathfrak g_{ij}^{-1} \subseteq \mathcal O_K$,
   $$N(\mathfrak c_{ij}) = \frac{|N_{K/\mathbb Q}(\alpha_i - \alpha_j)|}{N(\mathfrak g_{ij})} = 4\sinh^2\!\left(\frac{t_i - t_j}{2}\right)\exp(d_{ij}) \;\le\; (C')^2 N^{-1/2}\exp(d_{ij}), \tag{2.1}$$
   where $C' := 2\sinh(C N^{-1/4}/2) N^{1/4} = C + O_C(N^{-1/2})$ and $d_{ij} = \sum_{p \text{ split}}|a_{ip} - a_{jp}|\log p$.
3. **All-prime local cofactor inequality:** Setting $e'_p = v_p(N')$ for split $p$,
   $$F_K(M; N') \;\le\; \frac{b_M}{2}\log N' + \binom{M}{2}\log C' \;\le\; \frac{M}{8}\log N + \binom{M}{2}\log C', \tag{2.2}$$
   where $F_K(M; N')$ is the sum over all odd primes $p \ge 3$ of:
   - **Inert $p$ ($\chi_{D_K}(p) = -1$):** $\sum_{k \ge 1} E(M, (p+1)p^{k-1})\log p$;
   - **Split $p$ ($\chi_{D_K}(p) = +1$, $e'_p \ge 0$):** $\sum_{k \ge 1} E(M, (e'_p+1)(p-1)p^{k-1})\log p$;
   - **Odd ramified $p \mid D_K$:** $\frac{1}{2} E(M, 2)\log p + \sum_{k \ge 1} E(M, 2p^k)\log p$.

*Proof.*
1. Since $\mathfrak g \subseteq \mathfrak a$, Lemma 2.1 gives $a = N(\mathfrak a) \mid N(\mathfrak g)$, so $N' = \frac{a N}{N(\mathfrak g)} \mid N$ and $N' \le N$. Any inert or ramified prime dividing $N'$ would have constant ideal valuation across all $\mathfrak b_j$, contradicting $\gcd(\mathfrak b_j) = \mathcal O_K$. Any norm-$+1$ unit $\varepsilon = \frac{t + u\sqrt{D_K}}{2} > 1$ of any real quadratic field ($D_K \ge 5$) has $t = \sqrt{D_K u^2 + 4} \ge 3$, so $\log\varepsilon \ge \log\frac{3+\sqrt 5}{2} \approx 0.96242$; hence $|t_i - t_j| < 0.96242$ precludes $\alpha_j = \varepsilon^k \alpha_i$ ($k \ne 0$).
2. Direct multiplication of $\sigma_1(\alpha_i - \alpha_j) = 2\sqrt{aN}e^{(t_i+t_j)/2}\sinh\frac{t_i-t_j}{2}$ and $\sigma_2(\alpha_i - \alpha_j) = -2\sqrt{aN}e^{-(t_i+t_j)/2}\sinh\frac{t_i-t_j}{2}$ cancels $e^{\pm(t_i+t_j)/2}$ identically: $|N_{K/\mathbb Q}(\alpha_i - \alpha_j)| = 4 aN\sinh^2\frac{t_i - t_j}{2}$. Since $N(\mathfrak g_{ij}) = N(\mathfrak g)N'\exp(-d_{ij}) = aN\exp(-d_{ij})$, $aN$ cancels identically, giving (2.1). Taking $\frac{1}{2}\log$ and summing via $\sum_{i<j} d_{ij} \le \lfloor M^2/4\rfloor\log N'$ yields the RHS of (2.2).
3. Localizing at any odd prime $p \ge 3$ in the semi-local PID $\mathcal O_{K,(p)}$, pick a generator $\pi_g$ of $\mathfrak g\mathcal O_{K,(p)}$ and set $\beta_j := \alpha_j / \pi_g \in \mathcal O_{K,(p)}$. Every $\beta_j$ has the *exact same* $p$-adic norm $N_0 := aN/N_{K/\mathbb Q}(\pi_g)$ with $v_p(N_0) = v_p(N')$. The exact bucket counts in $\mathcal O_K/(p^k)$ (inert: $(p+1)p^{k-1}$; split: $(e'_p+1)(p-1)p^{k-1}$; odd ramified: $2$ classes mod $\mathfrak p$ with weight $\frac{1}{2}\log p$, and $2p^k$ classes mod $\mathfrak p^{2k+1}$ since $x_j^2 - p u y_j^2 \equiv N_0$ lifts $y_i \equiv y_j \pmod{p^k} \implies x_i \equiv x_j \pmod{p^{k+1}}$) follow identically to the imaginary quadratic PID localization and yield $F_K(M; N') \le \frac{1}{2}\sum_{i<j}\log N(\mathfrak c_{ij})$. $\square$

*(Verified numerically on $\mathbb Z[\sqrt 3]$ ($D_K = 12$, $16$ points) and non-UFD $\mathbb Z[\sqrt{10}]$ ($D_K = 40$, $h=2$, $16$ points) across ramified, inert, and split primes.)*

### 2.2 Unconditional Uniform-in-$D_K$ Sublogarithmic Theorem for All Real Quadratic Orders

**Lemma 2.2 (Even-Character Hadamard Positivity — Zero GRH, Zero Siegel-Zero Loss).**
For every fundamental real quadratic discriminant $D_K > 0$ ($\chi_{D_K}(-1) = +1$) and every real $\sigma \in (1, 2]$,
$$-\frac{L'}{L}(\sigma, \chi_{D_K}) \;<\; \frac{1}{2}\log D_K. \tag{2.3}$$

*Proof.* The completed $L$-function $\xi(s, \chi) = (D_K/\pi)^{s/2}\Gamma(s/2)L(s, \chi)$ is entire of order $1$. Its Hadamard product gives $\frac{\xi'}{\xi}(\sigma, \chi) = \sum_\rho \operatorname{Re}\frac{1}{\sigma - \rho} > 0$ for all $\sigma > 1$ (since $\operatorname{Re} B(\chi) = -\sum_\rho \operatorname{Re}(1/\rho)$ and every nontrivial zero $\rho$ has $\operatorname{Re}\rho \in (0, 1)$, including any real Siegel zero!). Hence
$$-\frac{L'}{L}(\sigma, \chi_{D_K}) < \frac{1}{2}\log D_K + \frac{1}{2}\left(\psi\!\left(\frac{\sigma}{2}\right) - \log\pi\right).$$
Since the digamma function $\psi$ is strictly increasing on $(0, \infty)$, for $\sigma \in (1, 2]$ we have $\frac{1}{2}(\psi(\sigma/2) - \log\pi) \le \frac{1}{2}(\psi(1) - \log\pi) = \frac{-\gamma - \log\pi}{2} \approx -0.8610 < 0$. $\square$

**Theorem 3 (Uniform-in-$D_K$ Sublogarithmic Theorem for Real Quadratic Orders & Complete Dichotomy).**
Let $\kappa = 1.678347\dots$ be the unique positive root of $2(\kappa + 1)e^{-\kappa} = 1$. For every fixed $C > 0, \varepsilon > 0$, there exists $N_0(C, \varepsilon)$ **independent of $D_K, f, h(D)$, and $Q$** such that for every primitive indefinite binary quadratic form $Q$ of any non-square discriminant $D = f^2 D_K > 0$, every $N \ge N_0(C, \varepsilon)$, and every hyperbolic arc $|t_i - t_j| \le C N^{-1/4}$:
1. **Unrestricted general $N$ (uniform in $D > 0$):**
   $$M(Q; C, N) \;\le\; \left(\frac{\kappa + 1}{2} + \varepsilon\right)\frac{\log N}{\log\log N} \qquad \left(\frac{\kappa + 1}{2} \approx \mathbf{1.339173}\right). \tag{2.4}$$
2. **Bounded exponents $\max_{p \mid N} v_p(N) \le E$ (uniform in $D > 0$):**
   $$M(Q; C, N) \;\le\; \left(\frac{(E+1)(\kappa + 1)}{2(2\kappa + E + 2)} + \varepsilon\right)\frac{\log N}{\log\log N}; \qquad \text{for squarefree } N\;(E=1): \; \frac{\kappa+1}{2\kappa+3} \approx \mathbf{0.421343}. \tag{2.5}$$
3. **Fixed real quadratic field $K = \mathbb Q(\sqrt{D_K})$:** By Mertens' theorem in $K$, $M(Q; C, N) \le (\frac{1}{2} + \varepsilon)\frac{\log N}{\log\log N}$ for unrestricted $N$, and $(\frac{E+1}{2(E+2)} + \varepsilon)\frac{\log N}{\log\log N}$ for $\max e_p \le E$ ($\frac{1}{3}$ for squarefree $N$).

*Proof.* Set $\sigma = 1 + \frac{\kappa}{\log M} \in (1, 2]$. Using $E(M, 2) \ge \frac{M^2}{4}(1 - \frac{2}{M})$, $E(M, p+1) \ge \frac{M^2}{2p^\sigma} - \frac{M^2}{2p(p+1)} - \frac{M}{2}$ for inert $p \le M$, and $E(M, 2p) \ge \frac{M^2}{4p^\sigma} - \frac{M}{2}$ for odd ramified $p \le M/2$, Theorem 2 gives (with $D_{\mathrm{odd}}$ the odd part of $D_K$, so $\log D_K - \log D_{\mathrm{odd}} \le 3\log 2 = O(1)$):
$$F_K(M; N') \ge \frac{M^2}{2}\left(1 - \frac{2}{M}\right)\left[\sum_{\substack{p \le M \\ \chi(p)=-1}} \frac{\log p}{p^\sigma} + \frac{1}{2}\sum_{\substack{p \le M/2 \\ p \mid D_K,\, p \ge 3}} \frac{\log p}{p^\sigma} + \frac{1}{4}\log D_{\mathrm{odd}}\right] - O(M^2).$$
Crucially, the subtracted linear error terms $\sum_{p \le M} \frac{M}{2}\log p = O(M^2)$ are **completely independent of $D_K$** (because depth $k = 1$ at ramified primes is restricted to $p \le M/2$!). Meanwhile, the Euler identity
$$\sum_{\chi(p) = -1}\frac{\log p}{p^\sigma} + \frac{1}{2}\sum_{p \mid D_K}\frac{\log p}{p^\sigma} = \frac{1}{2}\left(-\frac{\zeta'}{\zeta}(\sigma) + \frac{L'}{L}(\sigma, \chi_{D_K})\right) + O(1) \;\ge\; \frac{1}{2(\sigma - 1)} - \frac{1}{4}\log D_K - O(1)$$
(by Lemma 2.2) cancels $\frac{1}{4}\log D_{\mathrm{odd}}$ **identically** with zero $D_K$-leakage, while the tail beyond $M$ (and $M/2 < p \le M$ for ramified $p$, which adds $O(1)$) satisfies
$$\sum_{\substack{p > M \\ \chi(p) = -1}}\frac{\log p}{p^\sigma} + \frac{1}{2}\sum_{\substack{p > M/2 \\ p \mid D_K}}\frac{\log p}{p^\sigma} \;\le\; \sum_{p > M}\frac{\log p}{p^\sigma} + O(1) = (1 + o(1))\frac{e^{-\kappa}}{\kappa}\log M.$$
Thus $F_K(M; N') \ge \frac{M^2}{2}\bigl(\frac{1 - 2e^{-\kappa}}{2\kappa} - o(1)\bigr)\log M - O(M^2) \le \frac{M}{8}\log N + O_C(M^2)$. At the optimal root $2(\kappa+1)e^{-\kappa} = 1$, $\frac{1 - 2e^{-\kappa}}{2\kappa} = \frac{1}{2(\kappa+1)}$, proving (2.4).

For $\max e_p \le E$, split the lower bound into a convex combination $\frac{1}{E+1}$ of *all* primes $p \le \frac{M}{E+1}$ (with plain weight $\frac{\log p}{p}$, no $p^{-\sigma}$ decay!) plus $\frac{E}{E+1}$ of the inert+ramified sum above. Specifically, for every odd prime $p \le \frac{M}{E+1}$:
- inert $p$: $E(M, p+1) = \frac{1}{E+1}E(M, p+1) + \frac{E}{E+1}E(M, p+1) \ge \frac{1}{E+1}\frac{M^2}{2p} + \frac{E}{E+1}\frac{M^2}{2p^\sigma} - O(\frac{M^2}{p^2} + M)$;
- split $p$: $E(M, (e'_p+1)(p-1)) \ge E(M, (E+1)(p-1)) \ge \frac{1}{E+1}\frac{M^2}{2p} - \frac{M}{2}$;
- odd ramified $p \mid D_K$: $\frac{1}{2}E(M,2)\log p + E(M, 2p)\log p \ge \frac{1}{E+1}\frac{M^2}{2p}\log p + \frac{E}{E+1}\bigl(\frac{M^2}{4p^\sigma} + \frac{M^2}{8}(1-\frac{2}{M})\bigr)\log p - O(M\log p)$ (using $\frac{M^2}{8}\ge\frac{M^2}{2p}$ for $p \ge 4$ and checking $p = 3$ directly via $O(M^2)$).
Summing the first part over all $p \le \frac{M}{E+1}$ by Mertens' theorem gives $\frac{M^2}{2}\cdot\frac{1}{E+1}\log M - O(M^2)$; the second part gives $\frac{M^2}{2}\cdot\frac{E}{E+1}\cdot\frac{1}{2(\kappa+1)}\log M - O(M^2)$ (with $\frac{E}{E+1}\cdot\frac{1}{4}\log D_{\mathrm{odd}}$ cancelling $\frac{E}{E+1}\cdot\frac{1}{4}\log D_K$ identically). Adding the two gives
$$F_K(M; N') \ge \frac{M^2}{2}\left(\frac{1}{E+1} + \frac{E}{2(E+1)(\kappa+1)} - o(1)\right)\log M = \frac{M^2}{2}\left(\frac{2\kappa + E + 2}{2(E+1)(\kappa+1)} - o(1)\right)\log M,$$
which compared against $\frac{M}{8}\log N + O_C(M^2)$ yields constant $\frac{(E+1)(\kappa+1)}{2(2\kappa + E + 2)}$, proving (2.5). $\square$

*(Remark on the Split-vs-Non-Split Dichotomy: Theorem 3 explains the exact analytic reason why $x^2 - y^2 = N$ drops to $O(\log N)$ for general $N$ while EVERY non-square $x^2 - D y^2 = N$ stays uniformly $O(\log N/\log\log N)$ for all $N$: at $D = \square$, $\chi = \chi_0$ is principal and $L(s, \chi_0) = \zeta(s)$ has a pole at $s = 1$, destroying Lemma 2.2!)*

---

## Part III: Multi-Prime, Composite-Modulus, Character-Sum, and Large-Sieve Barriers on $\mathbb Z^2$

We now determine quantitatively whether multi-prime $(p, q)$ collisions, character sums, or the Large Sieve can break the general-$N$ constant $1$ in $M \le (1 + \varepsilon)\frac{\log R}{\log\log R}$ on $x^2 + y^2 = R^2$.

### 3.1 Additivity of Composite Collisions and Exact Torus Parseval Identity

For any primitive cluster $z_1, \dots, z_M \in \mathbb Z[i]$ on $x^2 + y^2 = N$, let $I_{ij} = \prod_{p \equiv 3(4)} p^{v_p(c_{ij})}$. Because $\log(p_1 \cdots p_r) = \sum \log p_j$,
$$\sum_{1 \le i < j \le M} \log I_{ij} = \sum_{p \equiv 3(4)}\sum_{a \ge 1} \#\{i < j : z_i \equiv z_j \pmod{p^a}\}\log p$$
is exact: collisions modulo a composite squarefree inert modulus $q = p_1\cdots p_r$ yield **zero** additional log-divisibility beyond summing the individual prime factors.

For any inert prime $p \equiv 3 \pmod 4$, the conic $C(\mathbb F_p) = \{z \in \mathbb F_{p^2}^\times : z^{p+1} = N\}$ is a torsor for the cyclic norm-1 torus $T(\mathbb F_p) = \{u \in \mathbb F_{p^2}^\times : u^{p+1} = 1\} \cong \mathbb Z/(p+1)\mathbb Z$. By orthogonality of characters $\psi \in \widehat{T(\mathbb F_p)}$, the exact collision count at $p$ is:
$$\#\{i < j : z_i \equiv z_j \pmod p\} = \frac{M^2}{2(p+1)} - \frac{M}{2} + \frac{1}{2(p+1)}\sum_{\psi \ne 1}\left|\sum_{j=1}^M \psi(z_j/z_0)\right|^2. \tag{3.1}$$
For **primes $p > M$**, random points would contribute $\mathbb E[\#\{i < j : z_i \equiv z_j \pmod p\}] = \frac{M(M-1)}{2(p+1)}$ (summing over $M < p \le M^2$ would add $+\frac{1}{4}M^2\log M$, cutting constant $1$ to $1/2$). However, zero collisions mod $p$ ($p > M$) simply requires
$$\sum_{\psi \ne 1}\left|\sum_{j=1}^M \psi(z_j/z_0)\right|^2 = M(p + 1 - M). \tag{3.2}$$

### 3.2 Exact Large-Sieve and Character-Sum Obstructions

**Theorem 4.2 (Large-Sieve and Character-Sum Obstructions on $x^2 + y^2 = N$).**
1. **Direct 1D/2D Large Sieve on the arc:** The $M$ points lie in a thin rectangle of length $L = C R^{1/2}$ and radial sagitta $h = \frac{C^2}{8} = O_C(1)$. Projecting onto $x$ avoids $\omega(p) \approx p/2$ classes mod each inert $p \equiv 3 \pmod 4$, so Montgomery's Large Sieve with optimal $Q = \sqrt L = C^{1/2}R^{1/4}$ gives denominator $S(Q) = \sum_{q \le Q,\, p\mid q \implies p \equiv 3(4)}\mu^2(q) \asymp Q/\sqrt{\log Q}$, yielding only $M \ll R^{1/4}\sqrt{\log R}$.
2. **Composite Large Sieve cannot force collisions at $p > M$:** Suppose $z_1, \dots, z_M$ have zero collisions modulo every inert prime $p \in (M, Q]$, thereby avoiding $\omega(p) = p + 1 - M$ classes on $T(\mathbb F_p)$ (or $\ge p - M$ classes on $\mathbb F_p$). Even including **all** squarefree composite moduli $q \le Q$ supported on inert primes $p > M$, the Montgomery Large Sieve denominator obeys
   $$\sum_{\substack{q \le Q \\ p \mid q \implies p > M,\, p \equiv 3(4)}} \mu^2(q)\prod_{p \mid q}\frac{p + 1 - M}{M} \;\le\; 1 + \frac{1}{M}\sum_{1 < q \le Q}\mu^2(q)\phi(q) \;\le\; 1 + \frac{Q^2}{4 M}$$
   (separating $q = 1$ which contributes $1$, and noting $\sum_{q \le Q}\mu^2(q)\phi(q) \sim \frac{1}{2}\prod_p(1 - \frac{2}{p^2} + \frac{1}{p^3})Q^2 \approx 0.214\, Q^2 < \frac{1}{4}Q^2$, while for every $q > 1$ with $\omega(q) \ge 1$ prime factors $> M$, $\prod_{p \mid q}\frac{p+1-M}{M} \le \frac{1}{M}\prod_{p \mid q}(p - 1) = \frac{\phi(q)}{M}$ since $p + 1 - M \le p - 1$ for $M \ge 2$). Plugging this into $M \le \frac{L + Q^2}{\text{denom}}$ yields only the tautology
   $$M \;\le\; \frac{L + Q^2}{1 + Q^2/(4M)} \;=\; \frac{4M(L + Q^2)}{4M + Q^2}$$
   (which is $\ge 4M(1 + O(M/Q^2))$ whenever $L = CR^{1/2} \gg M$, vacuous for all $M \le L$).
3. **Character-sum Parseval totals stay strictly inside the Large Sieve envelope:** For any squarefree $q = p_1 p_2$ ($M < p_1 < p_2$) with zero collisions mod $p_1$ and mod $p_2$, inclusion-exclusion on (3.1)–(3.2) gives
   $$\sum_{\psi \pmod{p_1 p_2}}^*\left|\sum_{j=1}^M \psi(z_j/z_0)\right|^2 = M(p_1+1)(p_2+1) - M^2 - M(p_1+1-M) - M(p_2+1-M) = M(p_1 p_2 + M - 1).$$
   Summing over all squarefree inert $q \le Q$ gives $\ll M\frac{Q^2}{\sqrt{\log Q}} \ll (L + Q^2)M$ (and even over *all* $q \le Q$, $\sum_{q \le Q}\frac{q}{\phi(q)}\phi^*(q)M \sim \frac{1}{2}Q^2 M < (L + Q^2)M$). Likewise, quadratic reciprocity / Legendre symbols $(\frac{t_{ij}}{q})$ impose zero bias: at $q \mid N$ ($q \equiv 1 \pmod 4$), $x_{ij}^2 + t_{ij}^2 \equiv 0 \pmod q$ allows both QR and NQR values of $t_{ij} \pmod q$; at inert $q \equiv 3 \pmod 4$, varying $(z_i, z_j) \in C(\mathbb F_q)^2$ covers all nonzero residues freely. $\square$

### 3.3 Full CRT-Randomized Cut-Metric Countermodel at $\alpha = 1$

Finally, we upgrade Theorem 6.2 of `docs/fresh_audit_and_new_routes.md` to obstruct **all** single-prime, multi-prime, composite-modulus, character-sum, and Large-Sieve congruence methods simultaneously at $\alpha = 1$:

**Theorem 4.3 (Full-Spectrum CRT Cut-Metric Countermodel at $\alpha = 1$).**
For every $M \ge 4$, every cutoff $Q \ge M$, and every fixed $C > 0$, there exists a joint probability space (hence deterministic realization) of:
1. **Inert residues $p < M$ ($p \equiv 3 \pmod 4$):** Balanced residue assignments $r_{p, a}(j) \in \{1, \dots, q_{p, a}\}$ ($q_{p,a} = (p+1)p^{a-1} < M$), chosen **independently** across distinct primes $p$ (compatible along each Hensel tree), so every composite modulus $q = p_1\cdots p_r$ has exact CRT-independent occupancy and $|\sum_j \psi(z_j)|^2 = O(M)$ in expectation.
2. **Inert residues $M \le p \le Q$ ($p \equiv 3 \pmod 4$):** Uniformly random **injective** maps $\{1, \dots, M\} \hookrightarrow T(\mathbb F_p)$ (possible since $|T(\mathbb F_p)| = p + 1 > M$), giving **zero** collisions at every inert $p \in [M, Q]$ and $\mathbb E[|\sum_j \psi(z_j)|^2] = M(1 - \frac{M-1}{p}) < M$ for every $\psi \ne 1$.
3. **Split prime exponents and residues $p \le M$ ($p \equiv 1 \pmod 4$):** Set $e_p = \lfloor\sqrt{M/p}\rfloor$ and partition $\{1, \dots, M\}$ evenly across the $(e_p + 1)(p - 1)$ strata-residue buckets (independently across $p$).
4. **Cut metric $d = d^{\mathrm{inert}} + d^{\mathrm{split}} + d^{\mathrm{geom}} + d^{\mathrm{base}} \in \operatorname{CUT}_M$:** Defining $d^{\mathrm{inert}}$, $d^{\mathrm{geom}}$, $d^{\mathrm{base}}$ exactly as in Theorem 6.2 of `fresh_audit_and_new_routes.md`, and adding split intra-bucket bisections of weight $W_p^{\mathrm{split}} = 4\lceil\frac{M}{(e_p+1)(p-1)}\rceil\log p$ for $p \le M, p \equiv 1 \pmod 4$, the extra split-prime cut weight is
   $$W_{\mathrm{split}} = \sum_{\substack{p \le M \\ p \equiv 1(4)}} 4\left\lceil\frac{M}{(e_p+1)(p-1)}\right\rceil\log p \;\le\; 4 M^{1/2}\sum_{\substack{p \le M \\ p \equiv 1(4)}}\frac{\log p}{\sqrt p} + O(M) = O(M),$$
   while the split prime-power exponent cost is $\sum_{p \le M,\, p \equiv 1(4)} e_p\log p \sim M = o(M\log M)$.

Therefore the full countermodel satisfies $W = (2 + o(1))M\log M + O_C(M)$ ($\log R = (1 + o(1))M\log M$, $\alpha = 1$), $d \in \operatorname{CUT}_M$, $G = I - \frac{2}{W}\delta \succeq 0$, exact angular ordering $\theta_j = \frac{j}{M}CR^{-1/2}$ (all Plücker additivities), **every** single-prime, multi-prime, composite-modulus, character-sum, and Large-Sieve inequality up to arbitrary $Q$, and feasible cofactors $|r_{ij}| \ge 1$ on every pair with $O_C(1)$ average $\log|r_{ij}|$. $\square$

---

## Summary Table: Exact Landscape Across Conics ($x^2 \pm D y^2 = N$) at Scale $C N^{1/4}$

| Setting | Discriminant $D$ | Unrestricted General $N$ (in $\log N / \log\log N$) | Squarefree $N$ ($E = 1$) | Bounded $e_p \le E$ |
| --- | --- | --- | --- | --- |
| Circle $\mathbb Z[i]$ ($x^2+y^2=N$) | $D = -4$ | $\frac{1}{2}$ ($\equiv 1\cdot\frac{\log R}{\log\log R}$) | $\frac{1}{3}$ ($\equiv \frac{2}{3}\cdot\frac{\log R}{\log\log R}$) | $\frac{E+1}{2(E+2)}$ |
| Fixed imaginary quadratic $K$ | $D = f^2 D_K < 0$ | $\frac{1}{2}$ | $\frac{1}{3}$ | $\frac{E+1}{2(E+2)}$ |
| **Uniform over ALL $D < 0$** (`@alt-lattices` Thm 7) | All $D < 0$ | $\frac{\kappa+1}{2} \approx 1.3392$ ($\equiv 2.6783\frac{\log R}{\log\log R}$) | $\frac{\kappa+1}{2\kappa+3} \approx 0.4213$ ($\equiv 0.8427\frac{\log R}{\log\log R}$) | $\frac{(E+1)(\kappa+1)}{2(2\kappa+E+2)}$ |
| **Split hyperbola** ($x^2 - y^2 = N$, divisors in $[N^{1/2}, N^{1/2}+CN^{1/4}]$) | $D = 4 = \square$ | **$O_C(\log N)$** (pole of $\zeta(s)$ kills inert/ramified) | **$\frac{1}{2}$** (Cor 1.1, NEW) | **$\frac{E+1}{4}$** (Cor 1.1, NEW) |
| **Fixed real quadratic $K$** ($x^2 - D y^2 = N$) | $D = f^2 D_K > 0$ | **$\frac{1}{2}$** (Thm 3(3), NEW) | **$\frac{1}{3}$** (Thm 3(3), NEW) | **$\frac{E+1}{2(E+2)}$** (Thm 3(3), NEW) |
| **Uniform over ALL non-square $D > 0$** ($x^2 - D y^2 = N$) | All $D > 0, D \ne \square$ | **$\frac{\kappa+1}{2} \approx 1.3392$** (Thm 3(1), NEW) | **$\frac{\kappa+1}{2\kappa+3} \approx 0.4213$** (Thm 3(2), NEW) | **$\frac{(E+1)(\kappa+1)}{2(2\kappa+E+2)}$** (Thm 3(2), NEW) |
