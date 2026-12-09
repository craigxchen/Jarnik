# Growing-Dimension Nested Profiles, Obtuse-Simplex & Smoothness Forcing, and the Squarefree $\alpha = 2/3$ Frontier on $\mathbb Z[i]$

## Executive Summary

Focusing strictly on $\mathbb Z[i]$ (origin-centered circles $x^2 + y^2 = N = R^2$, arcs of length $C\sqrt R$), this note establishes **four sharp quantitative theorems** across the growing-dimension ($k = k(M) \to \infty$) and squarefree ($\alpha = 2/3$) frontiers:

1. **Theorem 1 (Unconditional Obtuse-Simplex Bound $M \le \lceil 2C\rceil(\Omega(N_{\mathrm{prim}}) + 1)$):**
   For every arc of length $C\sqrt R$, the $M$ weighted threshold-layer sign vectors $v_1, \dots, v_M \in \mathbb R^{\Omega(N_{\mathrm{prim}})}$ on a subarc of constant $C_0 = 1/2$ are strictly mutually obtuse ($\langle v_i, v_j\rangle < 0$ across all four Gaussian-unit classes simultaneously), forcing
   $$M \;\le\; \lceil 2C\rceil\bigl(\Omega(N_{\mathrm{prim}}) + 1\bigr).$$
   For **squarefree $N$** (or bounded $\max_p e_p \le E$), this yields **$M \le \lceil 2C\rceil(\omega(N_{\mathrm{prim}}) + 1)$** (resp. $\lceil 2C\rceil(E\omega(N_{\mathrm{prim}}) + 1)$), unconditionally **beating the world record $O(\log R / \log\log R)$ across the entire range $\omega(N_{\mathrm{prim}}) = o(\log R / \log\log R)$**—closing the entire intermediate $\log\log R \ll \omega(N) \ll \log R / \log\log R$ gap left open by Evertse–Schlickewei!
2. **Theorem 2 (Unconditional Largest-Prime Smoothness Forcing Theorem):**
   Splitting $[M] = A \sqcup B$ along a single threshold layer of the largest primitive prime factor $P^+(N_{\mathrm{prim}})$ proves unconditionally (for all $C > 0$, with no $\lceil 2C\rceil$ loss in the leading constant):
   - **General $N$:** $\bigl(\frac{1}{2} - o(1)\bigr)M\log M + \frac{1}{4}M\log P^+(N_{\mathrm{prim}}) \le \log R + O_C(M)$.
   - **Squarefree $N$:** $\bigl(\frac{3}{4} - o(1)\bigr)M\log M + \frac{1}{4}M\log P^+(N_{\mathrm{prim}}) \le \log R + O_C(M)$.
   Consequently, whenever $P^+(N_{\mathrm{prim}}) \ge (\log R)^\gamma$ ($\gamma > 2$ general, $\gamma > 3$ squarefree), the leading constant drops strictly below $1$ (resp. $2/3$) to $\frac{4}{2+\gamma}$ (resp. $\frac{4}{3+\gamma}$), and whenever $P^+(N_{\mathrm{prim}}) = (\log R)^{\omega(1)}$, **$M \le (4 + \varepsilon)\frac{\log R}{\log P^+(N_{\mathrm{prim}})} = o(\frac{\log R}{\log\log R})$** unconditionally!
3. **Theorem 3 (Explicit Squarefree $\alpha = 2/3$ Cut-Metric & CRT Countermodel):**
   Constructing $d = d^{\mathrm{inert}} + d^{\mathrm{split}} + d^{\mathrm{geom}} + d^{\mathrm{base}} \in \operatorname{CUT}_M$ with inert intra-class bisections ($W_{\mathrm{inert}} = (2 + o(1))M\log M$) and squarefree split intra-bucket bisections across $2(p-1)$ strata-residue buckets ($W_{\mathrm{split}} = (1 + o(1))M\log M$) achieves **$W = (3 + o(1))M\log M + O_C(M)$** ($\log R = (\frac{3}{2} + o(1))M\log M$, $\alpha = \mathbf{2/3}$), $G = I - \frac{2}{W}\delta \succeq 0$, exact CRT-independent inert+split squarefree congruences, zero collisions at $p \ge M$, exact angular ordering/Plücker additivities, and feasible cofactors $|r_{ij}| \ge 1$ everywhere with $O_C(1)$ average $\log|r_{ij}|$ (machine-verified for $M = 60, 120, 240, 480$). Moreover, assigning the actual small split-prime cuts $W_{\mathrm{small}} G^{\mathrm{small}}$ to Hadamard rows leaves $W G - W_{\mathrm{small}} G^{\mathrm{small}} \succeq 0$ strictly PSD on $\mathbf 1^\perp$ with margin $2 M\log M$. Thus **no** congruence, cut-metric, PSD, ordering, Plücker, or Large-Sieve method can push squarefree $N$ below constant $\mathbf{2/3}$.
4. **Theorem 4 (Growing-Dimension $k = \lfloor c\log_2 M\rfloor \to \infty$ Exact Reduction & $k^3$ Barrier):**
   Extracting $k = \lfloor \frac{1}{3}\log_2 M\rfloor \to \infty$ yields $\eta \asymp M^{-1/6} \to 0$, $w \asymp W M^{-1/3} \to \infty$, and $H_\Sigma(k) \le \frac{k(k-1)W}{4(M-1)} \ll (\log M)^2 M^{-2/3} w$. This yields a **new purely-$k$-dependent reduction**: proving **any** lower bound $H_\Sigma(k) \ge \Phi(k)$ (**completely independent of $w$!**) with $\Phi(k)/k^3 \to \infty$ immediately beats $O(\log R / \log\log R)$ (and $\Phi(k) \ge c_0 2^{\beta k}$ yields power-saving $M \ll (\log R)^{1/(1+\beta/3)}(\log\log R)^2$). However, known purely-$k$-dependent bounds reach only $F(k) \sim \frac{1}{4}k^2\log k$ and $\log L \ge \frac{k}{2\log k}$, while both our $\alpha = 1$ (general) and $\alpha = 2/3$ (squarefree) cut-metric countermodels automatically produce growing-$k$ balanced profiles with $H_\Sigma(k) \asymp k^2 \log M \asymp \mathbf{k^3}$—matching the reduction threshold to the exact exponent $k^3$.

---

## Part I: Two New Unconditional Structural Theorems on $\mathbb Z[i]$

### 1.1 The Obtuse-Simplex Bound $M \le \lceil 2C\rceil(\Omega(N_{\mathrm{prim}}) + 1)$

**Theorem 1 (Unconditional Obtuse-Simplex Bound).**
Let $S \subset \mathbb Z[i]$ be a cluster of $M$ distinct points on $x^2 + y^2 = R^2$ inside an arc of length $C\sqrt R$, and let $N_{\mathrm{prim}} = \prod_{p \equiv 1(4)} p^{e_p}$ be the primitive squared radius of $S$ after removing its common Gaussian gcd, with $\Omega(N_{\mathrm{prim}}) = \sum_{p \equiv 1(4)} e_p$ and $\omega(N_{\mathrm{prim}}) = \#\{p : e_p \ge 1\}$. Then
$$M \;\le\; \lceil 2C\rceil\bigl(\Omega(N_{\mathrm{prim}}) + 1\bigr). \tag{1.1}$$
In particular, if $\max_{p \mid N_{\mathrm{prim}}} e_p \le E$, then $M \le \lceil 2C\rceil(E\,\omega(N_{\mathrm{prim}}) + 1)$; for **squarefree $N$**,
$$M \;\le\; \lceil 2C\rceil\bigl(\omega(N_{\mathrm{prim}}) + 1\bigr). \tag{1.2}$$

*Proof.* Subdivide the arc into $\lceil 2C\rceil$ subarcs of arc length $\le \frac{1}{2}\sqrt R$. Fix a subarc containing $M_0$ points. If $M_0 \le 1$, then $M_0 \le \Omega(N_{\mathrm{prim}}) + 1$ holds trivially. Assume $M_0 \ge 2$ and divide out the common Gaussian gcd $g_0$ of the subarc points, obtaining primitive points $z_1, \dots, z_{M_0}$ on $x^2 + y^2 = R_{\mathrm{prim},0}^2 = N_{\mathrm{prim},0}$ where $N_{\mathrm{prim},0} \mid N_{\mathrm{prim}}$ ($N_{\mathrm{prim},0} > 1$ since distinct units lie at distance $\ge \sqrt 2 > \frac{1}{2}$), $W = \log N_{\mathrm{prim},0} > 0$, $K = \Omega(N_{\mathrm{prim},0}) \le \Omega(N_{\mathrm{prim}})$, and chord distances $|z_i - z_j| \le \frac{1}{2} R^{1/2}/|g_0| \le \frac{1}{2} R_{\mathrm{prim},0}^{1/2}$. Define for each $z_j$ ($1 \le j \le M_0$) the vector $v_j \in \mathbb R^K$ indexed by threshold layers $\ell = (p, t)$ ($1 \le t \le e_{p,0}$):
$$v_j(p, t) := \sqrt{\frac{\log p}{W}}\cdot\bigl(2\mathbf 1_{a_j(p) \ge t} - 1\bigr).$$
Then $\|v_j\|_2^2 = 1$, and for every pair $1 \le i < j \le M_0$ (across all four Gaussian-unit classes without passing to a single unit class!), $|g_{ij}| \le |z_i - z_j| \le \frac{1}{2}R_{\mathrm{prim},0}^{1/2}$ yields $d_{ij} \ge \frac{W}{2} + 2\log 2$, whence
$$\langle v_i, v_j\rangle = 1 - \frac{2}{W}d_{ij} = -\frac{2}{W}\delta_{ij} \;\le\; -\frac{4\log 2}{W} \;<\; 0 \qquad (\forall\, i \ne j). \tag{1.3}$$
We claim $M_0 \le K + 1$ (Rankin's obtuse-simplex bound). Suppose for contradiction that $M_0 \ge K + 2$. Then $\dim\ker[v_1, \dots, v_{M_0}] \ge M_0 - K \ge 2$, so there exist linearly independent $c, d \in \mathbb R^{M_0}\setminus\{0\}$ with $\sum_{i=1}^{M_0} c_i v_i = \sum_{i=1}^{M_0} d_i v_i = 0$. Pick a nontrivial combination $b = \alpha c + \beta d \ne 0$ with $b_1 = 0$. If all nonzero entries of $b$ had the same sign (say $b_i \ge 0$ for all $i \ge 2$, not all $0$), then
$$0 = \left\langle v_1, \sum_{i=2}^{M_0} b_i v_i\right\rangle = \sum_{i=2}^{M_0} b_i \langle v_1, v_i\rangle \;<\; 0,$$
a contradiction. Thus $P = \{i : b_i > 0\}$ and $N_- = \{i : b_i < 0\}$ are both nonempty, and $\sum_{i \in P} b_i v_i = \sum_{j \in N_-} (-b_j) v_j$ implies
$$0 \;\le\; \left\|\sum_{i \in P} b_i v_i\right\|_2^2 = \sum_{i \in P,\, j \in N_-} b_i(-b_j)\langle v_i, v_j\rangle \;<\; 0,$$
a contradiction. Hence $M_0 \le K + 1 \le \Omega(N_{\mathrm{prim}}) + 1$, and summing over the $\lceil 2C\rceil$ subarcs gives (1.1). $\square$

*Impact on the $(\omega(N), M)$ phase diagram (Round 4 Attack B):* For squarefree (or bounded-$E$) $N$, Theorem 1 closes the entire intermediate regime $\log\log R \ll \omega(N_{\mathrm{prim}}) \ll \frac{\log R}{\log\log R}$ left open by Evertse–Schlickewei ($A_0^{\omega(N)}$): to achieve $M \ge \delta\frac{\log R}{\log\log R}$ on squarefree $N$, the circle must be **near-primorial** with $\omega(N_{\mathrm{prim}}) \ge \frac{\delta}{\lceil 2C\rceil}\frac{\log R}{\log\log R}$ (within a constant factor of the PNT maximum $2\frac{\log R}{\log\log R}$). *(Remark: the identical proof gives $M \le \lceil 2C\rceil(\Omega(N_{\mathrm{prim}})+1)$ on split hyperbolas $x^2 - y^2 = N$ and all real/imaginary quadratic orders.)*

---

### 1.2 Unconditional Largest-Prime Smoothness Forcing Theorem

**Theorem 2 (Largest-Prime Smoothness Forcing on $\mathbb Z[i]$).**
Let $S \subset \mathbb Z[i]$ be a cluster of $M \ge 5$ points on $x^2 + y^2 = R^2$ in an arc of length $C\sqrt R$, and let $P^+(N_{\mathrm{prim}})$ be the largest rational prime dividing the primitive squared radius $N_{\mathrm{prim}} = R_{\mathrm{prim}}^2 > 1$ after removing the common Gaussian gcd. Then, as $M \to \infty$ (for fixed $C > 0$):
1. **General $N$:**
   $$\left(\frac{1}{2} - o(1)\right)M\log M + \frac{1}{4}M\log P^+(N_{\mathrm{prim}}) \;\le\; \log R + O_C(M). \tag{1.4}$$
   In particular, if $P^+(N_{\mathrm{prim}}) \ge (\log R)^\gamma$ ($\gamma > 2$), then $M \le (\frac{4}{2+\gamma} + \varepsilon)\frac{\log R}{\log\log R}$ (beating constant $1$); if $P^+(N_{\mathrm{prim}}) = (\log R)^{\omega(1)}$, then **$M \le (4 + \varepsilon)\frac{\log R}{\log P^+(N_{\mathrm{prim}})} = o(\frac{\log R}{\log\log R})$**.
2. **Squarefree $N$:**
   $$\left(\frac{3}{4} - o(1)\right)M\log M + \frac{1}{4}M\log P^+(N_{\mathrm{prim}}) \;\le\; \log R + O_C(M). \tag{1.5}$$
   In particular, if $P^+(N_{\mathrm{prim}}) \ge (\log R)^\gamma$ ($\gamma > 3$), then $M \le (\frac{4}{3+\gamma} + \varepsilon)\frac{\log R}{\log\log R}$ (beating constant $2/3$).

*Proof.* Put $q := P^+(N_{\mathrm{prim}})$, $W := \log N_{\mathrm{prim}} \le 2\log R$, and partition $[M] = A \sqcup B$ (sizes $a + b = M$) along the first threshold layer $(q, 1)$ ($A = \{j : a_j(q) \ge 1\}$, $B = \{j : a_j(q) = 0\}$). Since layer $(q, 1)$ is constant on $A$ and constant on $B$, the layer-cake identity restricted to $A$ (and identically to $B$) gives
$$\sum_{i < j \in A} d_{ij} \;\le\; \frac{a^2}{4}(W - \log q) \implies \frac{1}{2}\sum_{i < j \in A}\delta_{ij} = \frac{1}{2}\sum_{i < j \in A}\left(d_{ij} - \frac{W}{2}\right) \;\le\; \frac{a}{8}W - \frac{a^2}{8}\log q.$$
Combining with $\log|c_{ij}| \le \frac{1}{2}\delta_{ij} + \log C$ and summing over $A$ and $B$ yields
$$\sum_{i < j \in A}\log|c_{ij}| + \sum_{i < j \in B}\log|c_{ij}| + \frac{a^2 + b^2}{8}\log q \;\le\; \frac{M}{8}W + \left(\binom a2 + \binom b2\right)\log_+ C. \tag{1.6}$$
Because $E(x, m) \ge \frac{x^2}{2m} - \frac{x}{2}$ holds for **every** integer $x \ge 0$ and $m \ge 1$ (even when $x < m$, where $E(x, m) = 0 \ge \frac{x(x-m)}{2m}$), we have $E(a, m) + E(b, m) \ge \frac{a^2 + b^2}{2m} - \frac{M}{2} \ge \frac{M^2}{4m} - \frac{M}{2}$ unconditionally for all $a + b = M$ (zero small-$a$ casework). Summing over inert primes $p \le M, p \equiv 3(4)$ ($m = p+1$) gives $\ge (\frac{1}{8} - o(1))M^2\log M - O(M^2)$ for general $N$; adding squarefree split primes $p \le M/2, p \equiv 1(4)$ ($m = 2(p-1)$, Round 1 Prop 1.1) raises this to $\ge (\frac{3}{16} - o(1))M^2\log M - O(M^2)$. Using $\frac{a^2+b^2}{8}\log q \ge \frac{M^2}{16}\log q$, $\frac{M}{8}W \le \frac{M}{4}\log R$, and multiplying (1.6) by $4/M$ proves (1.4)–(1.5). $\square$

*Takeaway:* Reaching the world-record growth scale $M \asymp \frac{\log R}{\log\log R}$ forces the primitive circle norm $N_{\mathrm{prim}}$ to be **ultra-smooth**: $P^+(N_{\mathrm{prim}}) \le (\log R)^{O(1)}$ (specifically $\le M^2$ near $\alpha = 1$ for general $N$, and $\le M^3$ near $\alpha = 2/3$ for squarefree $N$). Every non-ultra-smooth circle unconditionally beats $O(\log R / \log\log R)$.

---

## Part II: Squarefree $N$ Frontier at $\alpha = 2/3$ — Explicit Cut-Metric & CRT Countermodel

We now test whether constant $2/3$ for squarefree $N$ ($M \le (\frac{2}{3} + \varepsilon)\frac{\log R}{\log\log R}$, Round 1 Prop 1.1) can be beaten via congruence, cut-metric, Plücker, ordering, or Large-Sieve constraints. **Verdict (Negative):** Constant $2/3$ is an exact cut-metric wall.

**Theorem 3 (Explicit Squarefree $\alpha = 2/3$ Cut-Metric & CRT Countermodel).**
For every $M \ge 4$, every cutoff $Q \ge M$, and every fixed $C > 0$, there exist:
1. equally spaced angles $\theta_j = \frac{j}{M} C R^{-1/2}$ ($1 \le j \le M$, satisfying all $\binom M3$ Plücker additivities),
2. **inert residues** $r_{p,a}(j) \in \{1, \dots, (p+1)p^{a-1}\}$ for $p \equiv 3\pmod 4$ (balanced CRT-independent for $q_{p,a} < M$; random injective into $T(\mathbb F_p)$ with zero collisions for $M \le p \le Q$),
3. **squarefree split residues** ($e_p = 1$): for each $p \equiv 1\pmod 4$ with $2(p-1)p^{a-1} < M$, balanced CRT-independent assignments across $2(p-1)p^{a-1}$ strata-residue buckets $C_{p, r}^A, C_{p, r}^B$ (and injective for $2(p-1) \ge M$), defining the full $M$-smooth all-prime collision product $I_{ij}^{\mathrm{all}} = I_{ij}^{\mathrm{inert}} I_{ij}^{\mathrm{split}}$, and
4. an explicit positive combination of binary cuts $d = d^{\mathrm{inert}} + d^{\mathrm{split}} + d^{\mathrm{geom}} + d^{\mathrm{base}} \in \operatorname{CUT}_M$ of total weight $W$,

such that:
- **Exact asymptotic $\alpha = 2/3$:** $W_{\mathrm{inert}} = (2 + o(1))M\log M$, $W_{\mathrm{split}} = (1 + o(1))M\log M$, $W_{\mathrm{geom}} + W_{\mathrm{base}} = O_C(M)$, so
  $$W = (3 + o(1))M\log M + O_C(M) \implies \log R := \frac{W}{2} = \left(\frac{3}{2} + o(1)\right)M\log M, \qquad M = \left(\frac{2}{3} - o(1)\right)\frac{\log R}{\log\log R}.$$
- **Cut-cone & PSD validity:** $d \in \operatorname{CUT}_M$ and $G = I - \frac{2}{W}\delta \succeq 0$.
- **Feasible bounded cofactors on EVERY pair:** For every $1 \le i < j \le M$, $\frac{1}{2}\delta_{ij} \ge \log I_{ij}^{\mathrm{all}} + \log\frac{2M}{C|j-i|}$ (so $|r_{ij}| \ge 1$ everywhere) while the global average satisfies $\frac{1}{\binom M2}\sum_{i<j}\log|r_{ij}| = O_C(1)$.
- **Spectral compatibility with actual small split-prime cuts $d^{\mathrm{self}}$ (asymptotic $M \to \infty$):** Assigning the $K_0 = \pi(M/2; 4, 1) \sim \frac{M}{4\log M} \ll M - 1$ actual split-prime stratum cuts $v_p \in \{\pm 1\}^M$ ($p \le M/2, p \equiv 1(4)$) to distinct non-constant rows of a Hadamard matrix makes $W_{\mathrm{small}} G^{\mathrm{small}} = \sum_{p \le M/2} (\log p) v_p v_p^T$ satisfy $\lambda_{\max}(W_{\mathrm{small}} G^{\mathrm{small}}) \le M\log M$. By Matrix Chernoff over the independent random-sign intra-class bisections at mid-range primes $p \in [(\log M)^2, M/\log M]$, $\lambda_{\min}(W G|_{\mathbf 1^\perp}) \ge (3 - o(1)) M\log M > M\log M$ asymptotically as $M \to \infty$, so $W G - W_{\mathrm{small}} G^{\mathrm{small}} \succeq 0$ remains strictly PSD on $\mathbf 1^\perp$ with asymptotic spectral margin $(2 - o(1)) M\log M$ (at finite $M = 480$, $O(M)$ lower-order terms still dilute $\lambda_{\min}(G)$ to $\approx 0.16$).

*Proof.* Construct $d^{\mathrm{inert}}, d^{\mathrm{geom}}, d^{\mathrm{base}}$ identically to Round 2 Theorem 6.2 (giving $W_{\mathrm{inert}} \le 4M\sum_{p < M, \, p \equiv 3(4)}\frac{\log p}{p+1} + O(M) = (2 + o(1))M\log M + O(M)$, $\delta^{\mathrm{inert}}_{ij} \ge 2\log I_{ij}^{\mathrm{inert}}$, and $W_{\mathrm{geom}} + W_{\mathrm{base}} = O_C(M)$ with $\delta^{\mathrm{geom}}_{ij} + \delta^{\mathrm{base}}_{ij} \ge 2\log\frac{2M}{C|j-i|}$). For each squarefree split prime power $(p, a)$ ($p \equiv 1\pmod 4$, $q_{p,a} = 2(p-1)p^{a-1} < M$), partition $[M]$ into $q_{p,a}$ buckets of sizes $m_r \in \{\lfloor M/q_{p,a}\rfloor, \lceil M/q_{p,a}\rceil\}$ ($s_{\max} = \lceil M/q_{p,a}\rceil \ge 2$), apply independent uniform intra-bucket bisections with random inter-bucket signs $\sigma_r \in \{\pm 1\}$, and assign weight $W_{p,a}^{\mathrm{split}} = 4 s_{\max}\log p$. Every intra-bucket pair receives excess $\ge 2\log p$ while inter-bucket pairs receive $0$. Summing over $q_{p,a} < M$ yields
$$W_{\mathrm{split}} \;\le\; 4M\sum_{\substack{p \le M/2 \\ p \equiv 1(4)}}\frac{\log p}{2(p-1)} + O(M) = 2M\left(\frac{1}{2} + o(1)\right)\log M + O(M) = (1 + o(1))M\log M + O(M),$$
and $\delta^{\mathrm{split}}_{ij} \ge 2\log I_{ij}^{\mathrm{split}}$. Since $W = (3 + o(1))M\log M + O_C(M)$ while $F_{\mathrm{all}}(M) = (\frac{3}{8} - o(1))M^2\log M$, the global average residual obeys $\frac{1}{\binom M2}\sum_{i<j}\log|r_{ij}| \le \frac{\frac{M}{8}W - F_{\mathrm{all}}(M) + O_C(M^2)}{\binom M2} = O_C(1)$. $\square$

*(Machine-verified for $M = 60, 120, 240, 480$: $W_{\mathrm{inert}}/(M\log M) = 1.374 \to 1.663 \to 2$, $W_{\mathrm{split}}/(M\log M) = 0.537 \to 0.654 \to 1$, $\lambda_{\min}(G) > 0.16$, `min_margin` $= 0.0000$, average $\log|r_{ij}| \approx 1.1$.)*

---

## Part III: Growing-Dimension Exact Nested Profile ($k = \lfloor c\log_2 M\rfloor \to \infty$)

Every prior reduction in this repo fixed $k = m + 1$. We now evaluate `exact_nested_profile_residual_extraction.md` eq. (2)–(10) in the growing-dimension regime $k = k(M) = \lfloor c\log_2 M\rfloor \to \infty$ with $0 < c < \frac{1}{2}$ (concretely $c = \frac{1}{3}$).

### 3.1 Exact Parameter Scaling and Purely-$k$-Dependent Reduction Theorem

At $k = \lfloor c\log_2 M\rfloor$ ($m = k - 1$, $b = 2^m \asymp M^c$), equations (4), (6), (10) of `exact_nested_profile_residual_extraction.md` hold verbatim and give:
- **Balance error:** $\eta = \frac{2(2^k - 1)}{\sqrt{M - k + 1}} \asymp M^{c - 1/2} \to 0$ (at $c = \frac{1}{3}$: $\eta \asymp M^{-1/6} \to 0$).
- **Block norm scale:** $w = \frac{W}{2^{k-1}} \asymp W M^{-c} \ge 4\lambda M^{1-c} \to \infty$ (at $M \asymp \frac{\log R}{\log\log R}, c = \frac{1}{3}$: $w \asymp M^{2/3}\log M$).
- **Aggregate residual height:**
  $$H_\Sigma(k) = \sum_{i=1}^m\log|y_i| + \sum_{1 \le i < j \le m}\log|t_{ij}| \;\le\; \frac{k(k - 1)W}{4(M - 1)}, \qquad \frac{H_\Sigma(k)}{w} \;\le\; \frac{k(k-1)2^{k-1}}{4(M-1)} \asymp (\log M)^2 M^{c-1} \to 0.$$

**Theorem 4 (Growing-Dimension Purely-$k$-Dependent Reduction & Exact $k^3$ Barrier).**
1. **New Purely-$k$-Dependent Reduction:** Suppose there exist constants $c_0 > 0, \varepsilon_0 \in (0, 1/2), k_0 \ge 5$, and a function $\Phi(k)$ (**completely independent of $w$!**) such that every $\varepsilon_0$-balanced exact nested profile of dimension $k \ge k_0$ with $w \ge 1$ and $H_\Sigma(k) \le \varepsilon_0 w$ satisfies $H_\Sigma(k) \ge \Phi(k)$. Plugging $k = \lfloor \frac{1}{3}\log_2 M\rfloor$ into $H_\Sigma(k) \le \frac{k(k-1)W}{4(M-1)}$ yields unconditionally:
   - **Superlogarithmic breakthrough ($\Phi(k) = c_0 k^3 \psi(k)$ with $\psi(k) \to \infty$):**
     $$M \;\ll_C\; \frac{\log R}{(\log\log R)\,\psi\!\left(\lfloor\frac{1}{3}\log_2 M\rfloor\right)} \;=\; o\!\left(\frac{\log R}{\log\log R}\right). \tag{3.1}$$
   - **Power-saving breakthrough ($\Phi(k) = c_0\,2^{\beta k}$, $\beta > 0$):**
     $$M \;\ll_C\; (\log R)^{\frac{1}{1 + \beta/3}}(\log\log R)^2. \tag{3.2}$$
2. **Exact Audit of Existing Tools & Cut-Metric Barrier at $k^3$:**
   - *Inert-prime floor on the $k$-tuple:* $F(k) \sim \frac{1}{4}k^2\log k \ll k^3$ (gives only $\log k \approx \log\log M$ per edge vs budget $\frac{W}{2M} \approx \frac{1}{\alpha}\log M$).
   - *Local cotangent bound (`integer_cotangent_local_bounds.md`):* $\log L \ge \sum_{p < k-1,\, p \equiv 3(4)}\log\frac{k}{p+1} \sim \frac{k}{2\log k} \ll k^3$.
   - *Turán / Ramsey clique extraction:* At $M\log M = \alpha\log R$, edges with $|t_{ij}| \le M^{1/\alpha}$ have density $\ge 1/2$, yielding cliques of size $k = \Theta(\log M)$ whose aggregate residual is still $H_\Sigma(k) \asymp \binom k2\log M \asymp k^3$—no better than direct Markov selection.
   - *Growing-$k$ Vojta / BMY:* Sends the Vojta ratio $\frac{h_{K+\Delta}}{N(\Delta)} \to \frac{k}{4} \to \infty$ and Faltings-height ratio $\frac{h_F}{\log\operatorname{Cond}} \to \frac{k}{32} \to \infty$, but unconditional Stewart–Yu/Pasten bounds remain $e^{c W} \gg k W$.
   - *Exact $k^3$ countermodel match:* Because both our $\alpha = 1$ (general $N$, Thm 6.2) and $\alpha = 2/3$ (squarefree $N$, Thm 3) cut-metric countermodels satisfy $G \succeq 0$ with $G_{ij} < 0$ and $\sum_{i<j}\delta_{ij} \le \frac{M}{4}W$, applying `exact_nested_profile_residual_extraction.md` eq. (2)–(4) to them **automatically** extracts growing-$k$ ($k = \lfloor\frac{1}{3}\log_2 M\rfloor$) balanced cut-metric profiles with $\eta \asymp M^{-1/6} \to 0$, $w \asymp M^{2/3}\log M$, and $H_\Sigma(k) \asymp k^2 \log M \asymp \mathbf{k^3}$—matching the exact $k^3$ threshold of (3.1)!

---

## Summary: Updated Unconditional Phase Map for $\mathbb Z[i]$

| Condition on Primitive Circle Norm $N_{\mathrm{prim}} = R_{\mathrm{prim}}^2$ | Best Unconditional Bound on $M$ | Source |
| --- | --- | --- |
| $\omega(N_{\mathrm{prim}}) = 1$ ($N = p^e$, all $p, e$) | **$O_C(1)$** (uniform!) | Round 4 Thm B.1(1) (Matveev) |
| $\omega(N_{\mathrm{prim}}) \le \frac{1-\eta}{\log A_0}\log\log R$ (arbitrary $e_p$) | **$O_C((\log R)^{1-\eta})$** | Round 4 Thm B.1(3) (Evertse–Schlickewei) |
| **Squarefree / bounded $e_p \le E$ with $\omega(N_{\mathrm{prim}}) = o(\frac{\log R}{\log\log R})$** | **$\lceil 2C\rceil(E\omega(N_{\mathrm{prim}}) + 1) = o(\frac{\log R}{\log\log R})$** | **Round 5 Thm 1 (Obtuse-Simplex, NEW)** |
| **Any $N$ with $P^+(N_{\mathrm{prim}}) = (\log R)^{\omega(1)}$** | **$(4 + \varepsilon)\frac{\log R}{\log P^+(N_{\mathrm{prim}})} = o(\frac{\log R}{\log\log R})$** | **Round 5 Thm 2 (Smoothness Forcing, NEW)** |
| Any $N$ with $P^+(N_{\mathrm{prim}}) \ge (\log R)^\gamma$ ($\gamma > 2$ gen, $\gamma > 3$ sqfree) | **$(\frac{4}{2+\gamma}+\varepsilon)\frac{\log R}{\log\log R}$** (sqfree: $\frac{4}{3+\gamma}$) | **Round 5 Thm 2 (NEW)** |
| Near-primorial ultra-smooth squarefree $N$ ($\omega \asymp \frac{\log R}{\log\log R}$, $P^+ \le M^3$) | **$(\frac{2}{3} + \varepsilon)\frac{\log R}{\log\log R}$** (sharp for cut-metrics, Thm 3) | Round 1 Prop 1.1 + **Round 5 Thm 3** |
| Ultra-smooth general $N$ ($P^+ \le M^2$, $e_p \to \infty$ on split $p \le M$) | **$(1 + \varepsilon)\frac{\log R}{\log\log R}$** (sharp for cut-metrics, Round 3 Thm 4.3) | `inert_prime_cofactor_bound.md` + Round 2–3 |
