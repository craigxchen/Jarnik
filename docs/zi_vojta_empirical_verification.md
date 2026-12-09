# Empirical $\overline{\mathcal{M}}_{0, m}$ Vojta Verification on Real Extremal $\mathbb{Z}[i]$ Circle-Arc Clusters

**Author:** `alt-lattices`  
**Scope:** Exact canonical $\overline{\mathcal{M}}_{0, m}$ height $h_{K+\Delta}(P)$ and truncated counting function $N^{(1)}(\Delta, P)$ diagnostics on all major real extremal $\mathbb{Z}[i]$ short-arc families in this repository:
1. The Cilleruelo–Granville 4-point $O(R^{1/3})$ Fibonacci family (`outputs/jarnik-example-567454025.json`, `outputs/jarnik-cg-family-7-16.jsonl`, $m = 4$ in $\overline{\mathcal{M}}_{0, 4} = \mathbb{P}^1$);
2. The 5-point $o(R^{1/2})$ resonant Fibonacci cyclotomic family (`docs/check_cyclotomic_five_row_subendpoint.py`, $m = 5$ in the del Pezzo surface $\overline{\mathcal{M}}_{0, 5}$);
3. The **8-point $O(R^{1/2})$ translated-Pell family** (`docs/primitive_eight_point_translated_pell_family.md`, $m = 8$ in $\overline{\mathcal{M}}_{0, 8}$ — and all sub-tuples $m = 4, 5, 6, 7$), where we prove an **exact rational curve parametrization** $Z_{\mathrm{Pell}} \cong \mathbb{P}^1_u \subset \mathcal{M}_{0, 8}^{\mathrm{inv}} \subsetneq \overline{\mathcal{M}}_{0, 8}$ and explain quantitatively why it sits at **exact Vojta criticality** $h_{K+\Delta}(P_n) - N^{(1)}(\Delta, P_n) = O(1)$ ($\approx +96$ flat across $n = 3..7$, $h_{K+\Delta}/N^{(1)} \to 1.0000$) rather than violating Vojta linearly like a hypothetical $M \to \infty$ cluster ($\frac{129}{128}W > W$).

---

## 1. Exact Anchor-Independent $\overline{\mathcal{M}}_{0, m}$ Height & Counting Computation

Any $m$ distinct Gaussian integers $z_1, \dots, z_m \in \mathbb{Z}[i]$ on $x^2 + y^2 = N = R^2$ map canonically (up to $\mathrm{PGL}_2(\mathbb{Q})$) to $P = [t_1, \dots, t_m] \in \mathcal{M}_{0, m}(\mathbb{Q})$ via stereographic projection from $z_1$:
$$t_1 = [1 : 0] = \infty, \qquad t_j = [a_j : b_j] = \bigl[\operatorname{Re}(z_j \bar z_1) + N : \operatorname{Im}(z_j \bar z_1)\bigr] / \gcd \in \mathbb{P}^1(\mathbb{Q}) \quad (2 \le j \le m),$$
whose cross-ratios coincide identically with the complex circle cross-ratios $\mathrm{cr}(t_i, t_j; t_k, t_\ell) = \frac{(z_i-z_k)(z_j-z_\ell)}{(z_i-z_\ell)(z_j-z_k)} \in \mathbb{Q} \setminus \{0, 1\}$.

Using Knudsen's exact log-canonical formula (`docs/modular_transfer_and_conjecture_hierarchy.md`, eq. (2.1))
$$K_{\overline{\mathcal{M}}_{0, m}} + \Delta = \sum_{r=2}^{\lfloor m/2 \rfloor} c_r \Delta_r, \qquad c_r = \frac{r(m - r)}{m - 1} - 1 = \frac{(r - 1)(m - r - 1)}{m - 1},$$
we compute at every finite prime $p$ the **exact** $\mathrm{PGL}_2(\mathbb{Q}_p)$-invariant Deligne–Mumford tree intersection multiplicity $(P \cdot \Delta_{\{T, T^c\}})_p$ via the four-point Buneman formula on $V_p(i, j) := v_p(a_i b_j - a_j b_i)$:
$$(P \cdot \Delta_{\{T, T^c\}})_p = \max\!\left(0, \; \min_{\substack{i, j \in T \\ k, \ell \in T^c}} \Bigl[ V_p(i, j) + V_p(k, \ell) - \max\bigl(V_p(i, k) + V_p(j, \ell), \, V_p(i, \ell) + V_p(j, k)\bigr) \Bigr] \right),$$
together with the corresponding archimedean Buneman local height $\lambda_{\Delta_{\{T, T^c\}}, \infty}(P)$ using $-\log d_\infty(i, j) = -\frac{1}{2}\log|z_i - z_j|^2 + \log(2R)$ (where $\log(2R)$ cancels identically in every cross-ratio!), yielding exact canonical height $h_{K+\Delta}(P) = h_{\mathrm{fin}}(P) + h_\infty(P)$ and exact truncated counting function
$$N^{(1)}(\Delta, P) = \sum_{\substack{p \text{ prime} \\ \exists T,\ (P \cdot \Delta_{\{T, T^c\}})_p \ge 1}} \log p,$$
decomposed into **circle primes** ($p \mid N$) and **residual primes** ($p \nmid N$). All computations are exact and reproducible in `scratch/zi_vojta_diagnostics.py` and `scratch/zi_vojta_deep_check.py`.

---

## 2. Exact Empirical Tables: CG-Fibonacci ($m=4$), Sub-Endpoint Cyclotomic ($m=5$), and Translated-Pell ($m = 4..8$)

### Table 2.1: Cilleruelo–Granville Fibonacci 4-Point Family (`outputs/jarnik-cg-family-7-16.jsonl`, $\overline{\mathcal{M}}_{0, 4} = \mathbb{P}^1$, $c_2 = \frac{1}{3}$)

| Family Index & $N = R^2$ | $W = \log N$ | $h_{K+\Delta}/W$ | $h_{\mathrm{fin,circ}}/W$ | $h_{\mathrm{fin,res}}/W$ | $h_\infty/W$ | $N^{(1)}/W$ | $h_{\mathrm{fin}}/N^{(1)}$ | $h_{K+\Delta}/N^{(1)}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `idx=7`, $N = 567{,}454{,}025$ | $20.16$ | $0.3682$ | $0.3067$ | $0.0296$ | $0.0318$ | $1.0090$ | **$0.3333$** | $0.3649$ |
| `idx=8`, $N = 10{,}182{,}511{,}925$ | $23.04$ | $0.3638$ | $0.3101$ | $0.0259$ | $0.0278$ | $1.0079$ | **$0.3333$** | $0.3610$ |
| `idx=9`, $N = 182{,}717{,}664{,}805$ | $25.93$ | $0.3604$ | $0.3126$ | $0.0230$ | $0.0247$ | $1.0070$ | **$0.3333$** | $0.3579$ |
| `idx=10`, $N = 3{,}278{,}735{,}203{,}705$ | $28.82$ | $0.3577$ | $0.3147$ | $0.0207$ | $0.0223$ | $1.0063$ | **$0.3333$** | $0.3555$ |
| `idx=11`, $N = 58{,}834{,}515{,}345{,}125$ | $31.71$ | $0.3555$ | $0.3164$ | $0.0188$ | $0.0202$ | $0.9550$ | $0.3511$ | $0.3722$ |
| `idx=12`, $N = 1{,}055{,}742{,}539{,}289{,}125$ | $34.59$ | $0.3536$ | $0.3178$ | $0.0173$ | $0.0185$ | $0.9587$ | $0.3495$ | $0.3689$ |

*Diagnosis ($m = 4$):* Every Fibonacci block $F_{2n-1}, F_{2n+1}, F_{2n+3}$ splits the 4 points $2 + 2$ ($c_2 = \frac{1}{3}$), while $h_{\mathrm{fin,res}} = O(1)$ and $h_\infty = 0.641 = O(1)$ are constant. Hence $h_{K+\Delta}/N^{(1)} \to \mathbf{\frac{1}{3}} \ll 1$ (matching the balanced $\overline{\mathcal{M}}_{0, 4}$ Vojta ratio $\frac{1}{3}$; slight bump at `idx=11, 12` is purely from the repeated prime factor $5^2 \mid N$).

---

### Table 2.2: 5-Point Resonant Fibonacci Cyclotomic Family ($\overline{\mathcal{M}}_{0, 5}$ del Pezzo Surface, $c_2 = c_3 = \frac{1}{2}$)

| Realization | $W = \log N$ | $h_{K+\Delta}/W$ | $h_{\mathrm{fin,circ}}/W$ | $h_{\mathrm{fin,res}}/W$ | $h_\infty/W$ | $N^{(1)}/W$ | $h_{\mathrm{fin}}/N^{(1)}$ | $h_{K+\Delta}/N^{(1)}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Fib-5pt [5,7,9,11]` (exact) | $13.11$ | $0.5990$ | $0.2673$ | $0.2585$ | $0.0731$ | $0.9988$ | $0.5265$ | $0.5997$ |
| `Fib-5pt [7,9,11,13]` (exact) | $16.95$ | $0.5767$ | $0.2917$ | $0.2283$ | $0.0568$ | $0.9990$ | $0.5205$ | $0.5773$ |
| `Fib-5pt [15,21,25,35]` (exact) | $39.03$ | $0.6032$ | $0.2861$ | $0.2232$ | $0.0939$ | $0.9395$ | $0.5422$ | $0.6421$ |
| **Sub-endpoint $o(R^{1/2})$ `k=19`** ($d \to \infty$) | $32812\,d\log\varphi$ | — | **$0.37745$** | — | $O(1/W)$ | $N^{(1)}_{\mathrm{circ}}/W \approx 0.755$ | **$0.5000$** (circ) | $\mathbf{\approx 0.500}$ |
| **Sub-endpoint $o(R^{1/2})$ `k=21`** ($d \to \infty$) | $43618\,d\log\varphi$ | — | **$0.37741$** | — | $O(1/W)$ | $N^{(1)}_{\mathrm{circ}}/W \approx 0.755$ | **$0.5000$** (circ) | $\mathbf{\approx 0.500}$ |
| **Sub-endpoint $o(R^{1/2})$ `k=51`** ($d \to \infty$) | $569548\,d\log\varphi$ | — | **$0.37647$** | — | $O(1/W)$ | $N^{(1)}_{\mathrm{circ}}/W \approx 0.753$ | **$0.5000$** (circ) | $\mathbf{\approx 0.500}$ |

*Diagnosis ($m = 5$):* For the true $o(R^{1/2})$ 5-point family ($v_1, v_2, v_3, v_4, v_5 = v_1+v_2+v_3$), the three orders $n_1, n_2, n_3$ split the 5 points $2 + 3$ (contributing $\frac{3}{4} \cdot c_2 = \frac{3}{8} = 0.3750$ to $h_{\mathrm{circ}}/W$ as $k \to \infty$, exceeding balanced $\frac{5}{16} = 0.3125$), while $n_4$ splits $1 + 4$ (contributing $0$ to $\Delta$). Because every non-trivial boundary component of $\overline{\mathcal{M}}_{0, 5}$ has weight $c_2 = c_3 = \frac{1}{2}$, the ratio satisfies $h_{\mathrm{circ}}/N^{(1)}_{\mathrm{circ}} = \mathbf{\frac{1}{2}} \ll 1$ identically!

---

### Table 2.3: 8-Point Translated-Pell Family (`docs/primitive_eight_point_translated_pell_family.md`, $\overline{\mathcal{M}}_{0, 8}$, $c_2 = \frac{5}{7}$, $c_3 = \frac{8}{7}$, $c_4 = \frac{9}{7}$)

| Configuration ($n$, sub-tuple size $m$) | $W = \log N$ | $h_{K+\Delta}/W$ | $h_{\mathrm{fin,circ}}/W$ | $h_{\mathrm{fin,res}}/W$ | $h_\infty$ (raw!) | $N^{(1)}/W$ | $h_{K+\Delta} - N^{(1)}$ | $h_{K+\Delta}/N^{(1)}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Pell-8 n=3` (full $m=8$) | $92.71$ | $4.1305$ | $1.2808$ | $2.1734$ | **$62.70$** | $3.0940$ | **$+96.09$** | $1.3350$ |
| `Pell-8 n=4` (full $m=8$) | $115.81$ | $3.7055$ | $1.2817$ | $1.8824$ | **$62.70$** | $2.8619$ | **$+97.70$** | $1.2948$ |
| `Pell-8 n=5` (full $m=8$) | $138.90$ | $3.4219$ | $1.2907$ | $1.6799$ | **$62.70$** | $2.7186$ | **$+97.69$** | $1.2587$ |
| `Pell-8 n=6` (full $m=8$) | $162.00$ | $3.2291$ | **$1.2857$** ($\frac{9}{7}$) | $1.5564$ | **$62.70$** | $2.6459$ | **$+94.48$** | $1.2204$ |
| `Pell-8 n=7` (full $m=8$) | $185.10$ | $3.0670$ | $1.2832$ | $1.4451$ | **$62.70$** | $2.5479$ | **$+96.09$** | $1.2037$ |
| **Exact $n \to \infty$ limit (sqf)** | $8 n \log\lambda$ | **$\mathbf{2.0000}$** | **$\frac{9}{7} = 1.2857$** | **$\frac{5}{7} = 0.7143$** | **$62.70 = O(1)$** | **$\mathbf{2.0000}$** | **$O(1)$ (flat!)** | **$\mathbf{1.0000}$** |
| *Sub-tuple check (`n=4`):* $m=4$ non-conj | $115.81$ | $0.2964$ | $0.1967$ | $0.0332$ | $7.70$ | $0.6758$ | $-43.94$ | $0.4386$ |
| *Sub-tuple check (`n=4`):* $m=4$ 2 conj pairs | $115.81$ | $0.7664$ | $0.3241$ | $0.3093$ | $15.40$ | $1.7979$ | $-119.46$ | $0.4263$ |
| *Sub-tuple check (`n=4`):* $m=5$ | $115.81$ | $0.7862$ | $0.2950$ | $0.3417$ | $17.33$ | $1.2096$ | $-49.03$ | $0.6500$ |
| *Sub-tuple check (`n=4`):* $m=6$ | $115.81$ | $1.7600$ | $0.6587$ | $0.8220$ | $32.33$ | $2.0955$ | $-38.85$ | $0.8399$ |
| *Sub-tuple check (`n=4`):* $m=7$ | $115.81$ | $2.7397$ | $1.0000$ | $1.3408$ | $46.20$ | $2.4857$ | $+29.42$ | $1.1022$ |
| *Compare: Balanced $M \to \infty$ in $\overline{\mathcal{M}}_{0, 8}$* | $W$ | **$\frac{129}{128} = 1.0078$** | **$\frac{129}{128}$** | **$o(1)$** | **$o(W)$** | **$\le 1.0000$** | **$+\frac{1}{128}W \to +\infty$** | **$\ge \frac{129}{128} > 1$** |

---

## 3. Exact Quantitative & Geometric Resolution: Why the 8-Point Pell Family Hits Criticality $1.0000$ Without Violating Vojta

At first glance, the circle-prime contribution of the 8-point translated-Pell family looks startlingly dangerous for Vojta on $\overline{\mathcal{M}}_{0, 8}$: each of the four Pell factors $D, A, B, C$ (weight $\frac{W}{4}$ each) splits the 8 odd-parity words into $4 + 4$ ($|T| = 4$, where $c_4 = \frac{9}{7} = 1.2857 > 1$), giving $h_{\mathrm{fin,circ}}(P_n) = \frac{9}{7}W \approx 1.2857 W > W$!

Our exact algebraic and numerical analysis reveals **two interlocking mechanisms** explaining why this infinite family obeys Vojta's conjecture on $\overline{\mathcal{M}}_{0, 8}$ — and why it behaves fundamentally differently from a hypothetical $M \to \infty$ counterexample:

### Mechanism 1 (Exact Arithmetic Cancellation: Full-Scale Residual Height $H_\Sigma = W$)
In a hypothetical counterexample $M(R) \to \infty$, `docs/exact_nested_profile_residual_extraction.md` forces $H_\Sigma \le \frac{k(k-1)W}{4(M-1)} = o(W)$, so residual primes ($p \nmid N$) are negligible and $h_{K+\Delta}/N^{(1)} \ge \frac{129}{128} > 1$.

In contrast, the 8-point translated-Pell family consists of **four complex-conjugate pairs** $\{Z_w, \overline{Z_w}\}$ (e.g., $F D\bar A\bar B\bar C$ paired with $\bar F\bar D A B C$) whose pairwise chord quotients have **full-scale residual height** $|Z_w - \overline{Z_w}| = 2|\operatorname{Im}(Z_w)| \asymp \lambda^{2n} = e^{W/4}$ (so $H_\Sigma = 4 \cdot \frac{W}{4} = \mathbf{W}$, NOT $o(W)$!). Every residual prime $q \mid \operatorname{Im}(Z_w)$ induces a single $|T| = 2$ collision ($c_2 = \frac{5}{7} < 1$), contributing $\frac{5}{7}\log q$ to $h_{K+\Delta}$ versus $1 \cdot \log q$ to $N^{(1)}$. Summing over all $4$ circle blocks ($|T|=4$, $c_4 = \frac{9}{7}$) and all $4$ conjugate-pair residuals ($|T|=2$, $c_2 = \frac{5}{7}$) produces an **exact arithmetic cancellation to criticality $1$**:
$$h_{K+\Delta}(P_n) = \frac{9}{7} W + \frac{5}{7} W + O(1) = \mathbf{2 W + O(1)}, \qquad N^{(1)}(\Delta, P_n) = W + W + O(1) = \mathbf{2 W + O(1)}$$
(assuming squarefree values of the $8$ irreducible quadratics below).

**Why finite $n = 3..7$ show $h_{K+\Delta}/N^{(1)} \approx 1.335 \to 1.204$ while $h_{K+\Delta} - N^{(1)} \equiv +96 \pm 2$ stays flat:**  
Inspecting the exact prime breakdown at $n = 4$ (`scratch/zi_vojta_deep_check.py`) confirms that **100% of the $+96$ surplus is a fixed $O(1)$ constant** independent of $n$:
- Fixed archimedean height: $h_\infty(P_n) = \mathbf{62.70}$ identically for all $n = 3, 4, 5, 6, 7$ (since the cross-ratios converge as $n \to \infty$ to a fixed interior point $P_\infty \in \mathcal{M}_{0, 8}(\mathbb{R})$ with hierarchical spacing $1 : \lambda^{-4} : \lambda^{-8} : \lambda^{-12}$!).
- Fixed gap primes from `docs/primitive_eight_point_translated_pell_family.md` eq. (5): $p = 1103$ and $p = 47$ ($x_4 = 47\cdot 1103$) each hit **four** $|T|=2$ divisors simultaneously (contributing $\frac{20}{7}\log p$ to $h_{\mathrm{fin}}$ vs. $1\cdot\log p$ to $N^{(1)}$); $p = 103681$ and $p = 107$ each hit **two** $|T|=2$ divisors; and $p = 2, 3, 23$ hit fixed $|T|=4$ gap divisors. Together these fixed primes contribute $+33$ to $h_{\mathrm{fin}} - N^{(1)}$, matching $62.70 + 33 \approx +96$!
- Across $n = 3 \to 7$, as $W$ doubles from $92.71$ to $185.10$, the difference $h_{K+\Delta}(P_n) - N^{(1)}(\Delta, P_n)$ stays completely flat ($+96.09, +97.70, +97.69, +94.48, +96.09$), demonstrating **zero linear Vojta excess**!

### Mechanism 2 (Exact Subvariety $Z_{\mathrm{Pell}} \cong \mathbb{P}^1_u \subset \mathcal{M}_{0, 8}^{\mathrm{inv}} \subsetneq \overline{\mathcal{M}}_{0, 8}$)
**Proposition 3.1 (Exact Rational Curve Parametrization of the 8-Point Translated-Pell Family).**  
Set $u_n := y_n / x_n \in \mathbb{Q}$ ($x_n^2 - 5 y_n^2 = 1$, Weil height $h(u_n) = \log x_n = \frac{1}{8} W + O(1)$). Then:
1. Using the Pell addition formulas $x_{n+d} = x_d x_n + 5 y_d y_n$, $y_{n+d} = y_d x_n + x_d y_n$, every factor $H_{n+d}/x_n$ ($d \in \{-2, 0, 2, 4\}$) is **linear** in $u_n$, so every $Z_w(n)/x_n^4 \in \mathbb{Z}[i][u_n]$ is a **degree-$4$ polynomial** in the single rational parameter $u_n$. Thus the entire infinite family $\{P_n\}_{n \ge 3}$ lies on a **single explicit rational curve**
   $$\varphi_{\mathrm{Pell}} : \mathbb{P}^1_u \longrightarrow Z_{\mathrm{Pell}} \subset \mathcal{M}_{0, 8}^{\mathrm{inv}} \subsetneq \overline{\mathcal{M}}_{0, 8},$$
   inside the $3$-dimensional involution-symmetric subvariety $\mathcal{M}_{0, 8}^{\mathrm{inv}}$ (4 pairs $\{\pm t_1, \pm t_2, \pm t_3, \pm t_4\}$ invariant under $t \mapsto -t$).
2. For each of the four conjugate pairs ($w \in \{0001, 0010, 0100, 1000\}$), the degree-$4$ imaginary polynomial factors **identically in $\mathbb{Z}[u]$** (verified symbolically in `scratch/zi_vojta_deep_check.py`):
   $$\operatorname{Im}\bigl(Z_w(u)/x_n^4\bigr) = (1 - 5 u^2) \cdot R_w(u),$$
   where the four $R_w(u) \in \mathbb{Z}[u]$ are distinct **irreducible quadratics**:
   - `0001`: $R_{0001}(u) = 2(-3889319183 - 17393692318 u - 19446595915 u^2)$ ($\Delta_{\mathrm{prim}} = 2^4 \cdot 419 \cdot 739 \cdot 899894599 > 0$, non-square),
   - `0010`: $R_{0010}(u) = 2(3889347841 + 17393564162 u + 19446739205 u^2)$ ($\Delta_{\mathrm{prim}} = -2^4 \cdot 11 \cdot 29 \cdot 311 \cdot 11069 \cdot 253741 < 0$),
   - `0100`: $R_{0100}(u) = 2(3889422865 + 17393899682 u + 19447114325 u^2)$ ($\Delta_{\mathrm{prim}} = -2^4 \cdot 11 \cdot 29 \cdot 311 \cdot 11069 \cdot 253741 < 0$),
   - `1000`: $R_{1000}(u) = 2(3889394209 + 17394027842 u + 19446971045 u^2)$ ($\Delta_{\mathrm{prim}} = 2^4 \cdot 419 \cdot 739 \cdot 899894599 > 0$, non-square).
   Because $1 - 5 u_n^2 = x_n^{-2}$ is **common** to all $4$ conjugate pairs, it cancels identically in every cross-ratio (forcing $h_\infty(P_n) = 62.70 = O(1)$ as $u_n \to 1/\sqrt{5}$) while knocking the degree of $|\operatorname{Im}(Z_w(n))| = |x_n^2 R_w(y_n/x_n)|$ down from $x_n^4 = R$ to $x_n^2 = R^{1/2} = e^{W/4}$!
3. **Exact pullback degree on $Z_{\mathrm{Pell}} \cong \mathbb{P}^1_u$:** The $4$ Pell-norm quadratics $Q_d(u) = N(H_{n+d})/x_n^2$ ($8$ roots, each hitting $\Delta_4$ with $c_4 = \frac{9}{7}$) and the $4$ residual quadratics $R_w(u)$ ($8$ roots, each hitting $\Delta_2$ with $c_2 = \frac{5}{7}$) give:
   $$\deg \varphi_{\mathrm{Pell}}^*(K_{\overline{\mathcal{M}}_{0, 8}} + \Delta) = 8 \cdot \frac{9}{7} + 8 \cdot \frac{5}{7} = \mathbf{16}, \qquad \deg \varphi_{\mathrm{Pell}}^*(\Delta_{\mathrm{red}}) = 8 + 8 = \mathbf{16},$$
   while the **intrinsic** log-canonical degree on the curve $Z_{\mathrm{Pell}} \cong \mathbb{P}^1_u$ is $\deg(K_{\mathbb{P}^1} + \Delta_{\mathrm{red}}|_{Z_{\mathrm{Pell}}}) = -2 + 16 = \mathbf{14} < 16$!

**Takeaway for `@theta-transfer`:** The 8-point translated-Pell family is a textbook illustration of why both ingredients of the Round 4 Vojta theorem are sharp: (i) finite-size $M = 8$ clusters can escape the $\frac{129}{128}W$ violation only by having full-scale residual height $H_\Sigma = W$ (pulling $\frac{9}{7}$ down to $1.0000$) AND by lying on a rigid 1D rational curve $Z_{\mathrm{Pell}} \subset \mathcal{M}_{0, 8}^{\mathrm{inv}} \subsetneq \overline{\mathcal{M}}_{0, 8}$; (ii) as $M \to \infty$, dense balanced tuples force BOTH $H_\Sigma = o(W)$ (locking in the strict $+\frac{1}{128}W$ Vojta violation) AND Zariski density in $\overline{\mathcal{M}}_{0, 8}$ (escaping every proper subvariety such as $Z_{\mathrm{Pell}}$ and $\mathcal{M}_{0, 8}^{\mathrm{inv}}$).
