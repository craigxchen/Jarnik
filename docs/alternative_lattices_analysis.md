# Alternative 2D Lattices, Non-Origin Circles, and Higher-Dimensional Analogues for the $C R^{1/2}$ Short-Arc Problem

**Author:** `alt-lattices`  
**Scope:** Complete structural classification of 2D lattices $\Lambda \subset \mathbb{R}^2$ for origin-centered circle arcs of length $C R^{1/2}$; ideal-theoretic and genus-theoretic analysis of arithmetic 2D lattices (UFD, non-UFD, non-principal ideal classes, non-maximal orders, large $h(D)$); universal 4-point $O(R^{1/3})$ and 5-point $o(R^{1/2})$ lower-bound families; comparison with non-origin-centered circles and higher-dimensional lattices ($\mathbb{Z}^3$, $\mathbb{Z}^4$, Hurwitz quaternions); bridge audit for theta-lift / genus-averaging strategies; and empirical laboratory data.

---

## Executive Summary of Main Results

| Setting / Lattice Class | Entire Circle $|\Lambda \cap S_R|$ | Open Semicircle / $C R^{1/2}$ Arc | Status & Mechanism |
| :--- | :--- | :--- | :--- |
| **2D lattice, $\mathbb{Q}$-rank $r(\Lambda) = 3$** | $\le 2$ (sharp) | $\le 1$ (sharp) | **Proved (Theorem 1):** $\mathbb{Q}$-linear independence of $(a,b,c)$ forces antipodality. |
| **2D lattice, $\mathbb{Q}$-rank $r(\Lambda) = 2$, $D_{\mathrm{rel}} \notin \square$** | $\le 2$ (sharp) | $\le 1$ (sharp) | **Proved (Theorem 2a):** Closed hyperbolic geodesic in $\mathbb{H}$; no rational orthogonal reflection. |
| **2D lattice, $\mathbb{Q}$-rank $r(\Lambda) = 2$, $D_{\mathrm{rel}} \in \square$** | $\le 4$ (sharp) | $\le 2$ (sharp on $O(1)$-arcs) | **Proved (Theorem 2b):** Conic intersection / homogeneous elimination; rational reflection $\tau$ on $\Lambda \cap \tau(\Lambda)$. |
| **2D arithmetic lattice, $r(\Lambda) = 1$** ($K = \mathbb{Q}(\sqrt{D_K})$, any $f \ge 1$, any $[\mathfrak{a}] \in \mathrm{Cl}(\mathcal{O}_f)$) | Unbounded ($\exp(c \frac{\log R}{\log\log R})$) | $\ge 5$ (for all $C>0$), $\le O((C+1)\log R)$ uniformly in $D_K, h(D_K), f$, and $\le O_{C,K}(\frac{\log R}{\log\log R})$ | **Uniform $O_C(1)$ OPEN** (depends *only* on $K$, **Theorem 3**); uniform-in-$D_K$ log bound (**Theorem 4**); universal 5-pt $o(R^{1/2})$ family (**Theorem 5**). |
| **Fixed irrational center $(\alpha,\beta) \notin \mathbb{Q}^2$ in $\mathbb{Z}^2$** | $\le 1$ ($\dim_{\mathbb{Q}}(1,\alpha,\beta)=3$) or $\le 2$ ($\dim=2$) | $\le 1$ or $\le 2$ (sharp on $O(1)$-arcs) | **Proved (Proposition 6.1):** Inhomogeneous linear relation cuts circle with a rational line. |
| **Fixed rational center $(p_1/q, p_2/q)$ in $\mathbb{Z}^2$** | Unbounded | Reduces to origin-centered with $(q^{1/2} C, q R)$ | **Proved (Proposition 6.2):** Clearing denominator $q$. |
| **Varying center $(\alpha,\beta) \in \mathbb{R}^2$ in $\mathbb{Z}^2$** | Unbounded | $M \ge 3 \implies q \le \frac{C^3}{4} R^{1/2}$, maps to $L' \le O((R')^{2/3})$ on origin circle | **Proposition 6.3:** Sits at origin-centered scale $(R')^{2/3}$. |
| **Great circles $\Pi \cap S^{d-1}_R$ in $\mathbb{Z}^d$ ($d \ge 3$)** | Unbounded | $\le \lceil 2C \rceil (1 + \frac{\log R}{2\log 2})$ **uniformly in $\Pi$ and $d$** | **Proved (Corollary 4.2):** Follows from uniform-in-$D_K$ Theorem 4. |
| **Spherical caps of radius $C R^{1/2}$ on $S^{d-1}_R$ ($d \ge 3$)** | Unbounded | **UNBOUNDED:** $\ge \exp((\log 2 + o(1))\frac{\log R}{\log\log R})$ ($d=3$); $\gg_\varepsilon R^{1/2-\varepsilon}$ ($d=4$, $\mathbb{Z}^4$ & Hurwitz $D_4^*$); $\gg R^{(d-3)/2}$ ($d \ge 5$) | **Proved (Theorem 6.4):** Elementary hyperplane slice $x_d = m - 1$ at $R = m$. |

---

## 1. Intrinsic Classification of 2D Lattices by $\mathbb{Q}$-Rank

Let $\Lambda = \mathbb{Z} v_1 + \mathbb{Z} v_2 \subset \mathbb{R}^2$ be a full-rank lattice with Gram matrix
$$G = \begin{pmatrix} a & b/2 \\ b/2 & c \end{pmatrix}, \qquad a = \|v_1\|^2 > 0, \quad b = 2\langle v_1, v_2\rangle, \quad c = \|v_2\|^2 > 0,$$
and associated positive-definite binary quadratic form
$$Q(x, y) = \|x v_1 + y v_2\|^2 = a x^2 + b x y + c y^2, \qquad \Delta_Q = b^2 - 4ac = -4(\det \Lambda)^2 < 0.$$
Let $S_R = \{v \in \mathbb{R}^2 : \|v\| = R\}$ denote the origin-centered circle of radius $R > 0$.

**Lemma 1.1 (Basis, Orthogonal, and Scaling Invariance).**  
The $\mathbb{Q}$-subspace $V_\Lambda := \operatorname{span}_{\mathbb{Q}}\{a, b, c\} \subset \mathbb{R}$ and its dimension
$$r(\Lambda) := \dim_{\mathbb{Q}} \operatorname{span}_{\mathbb{Q}}\{a, b, c\} \in \{1, 2, 3\}$$
are invariant under $\mathrm{O}(2)$ isometries, positive dilations $\Lambda \mapsto \lambda \Lambda$ ($\lambda > 0$), and $\mathrm{GL}_2(\mathbb{Z})$ changes of lattice basis.

*Proof.* $\mathrm{O}(2)$ leaves $G$ unchanged. Dilation scales $(a,b,c)$ by $\lambda^2 > 0$, preserving $\dim_{\mathbb{Q}}$. A change of basis $M = \begin{pmatrix} p & q \\ r & s \end{pmatrix} \in \mathrm{GL}_2(\mathbb{Z})$ acts on $(a, b, c)^T$ via the symmetric square matrix $\operatorname{Sym}^2(M^T) \in \mathrm{GL}_3(\mathbb{Z})$ (determinant $(\det M)^3 = \pm 1$), which is invertible over $\mathbb{Q}$ and hence leaves $V_\Lambda$ unchanged. $\square$

---

### Theorem 1 ($\mathbb{Q}$-Rank 3 Lattices)

If $r(\Lambda) = 3$, then for every $R > 0$:
1. $|\Lambda \cap S_R| \le 2$, with every pair of points on $S_R$ antipodal ($\pm v$).
2. Every open semicircle (in particular, every arc of length $C R^{1/2}$ whenever $R > (C/\pi)^2$) contains at most $1$ point of $\Lambda$.
Both bounds are sharp.

*Proof.* Suppose $(x_1, y_1), (x_2, y_2) \in \mathbb{Z}^2$ satisfy $Q(x_1, y_1) = Q(x_2, y_2) = R^2$. Subtracting yields
$$a(x_1^2 - x_2^2) + b(x_1 y_1 - x_2 y_2) + c(y_1^2 - y_2^2) = 0.$$
Because $a, b, c$ are $\mathbb{Q}$-linearly independent and the parenthesized differences are integers,
$$x_1^2 = x_2^2, \qquad x_1 y_1 = x_2 y_2, \qquad y_1^2 = y_2^2.$$
If $x_1 = 0$, then $x_2 = 0$ and $y_2 = \pm y_1$, so $(x_2, y_2) = \pm (x_1, y_1)$. If $x_1 \ne 0$, write $x_2 = \varepsilon x_1$ ($\varepsilon \in \{\pm 1\}$); then $x_1 y_1 = \varepsilon x_1 y_2 \implies y_2 = \varepsilon y_1$, so $(x_2, y_2) = \varepsilon (x_1, y_1)$. Thus $|\Lambda \cap S_R| \le 2$. Antipodal points are separated by arc length $\pi R$, so any open semicircle contains at most $1$ point. Sharpness holds for any $R = \|v\|$ with $v \in \Lambda \setminus \{0\}$. $\square$

---

### Theorem 2 (Complete Classification of $\mathbb{Q}$-Rank 2 Lattices)

Suppose $r(\Lambda) = 2$. Let $(\alpha, \beta, \gamma) \in \mathbb{Z}^3 \setminus \{(0,0,0)\}$ be the unique (up to sign) primitive integer relation
$$\alpha a + \beta b + \gamma c = 0, \qquad \gcd(\alpha, \beta, \gamma) = 1.$$
Define the relation discriminant
$$D_{\mathrm{rel}}(\Lambda) := \beta^2 - \alpha\gamma \in \mathbb{Z}.$$
Then:
1. **(Positivity of $D_{\mathrm{rel}}$):** Necessarily $D_{\mathrm{rel}}(\Lambda) > 0$.
2. **(Universal Bézout / Homogeneous-Elimination Bound):** For every $R > 0$, $|\Lambda \cap S_R| \le 4$ (at most two antipodal pairs), and every open semicircle (hence every $C R^{1/2}$ arc for $R > (C/\pi)^2$) contains at most $2$ points of $\Lambda$.
3. **(Exact 2-vs-4 Dichotomy):**
   - **Subcase 2a ($D_{\mathrm{rel}}(\Lambda)$ is not a perfect square in $\mathbb{Z}$):** For every $R > 0$, $|\Lambda \cap S_R| \le 2$ (at most one antipodal pair), and every open semicircle contains at most $1$ point.
   - **Subcase 2b ($D_{\mathrm{rel}}(\Lambda) = d^2$ for an integer $d > 0$):** There exist unique (up to sign and swap) linearly independent primitive vectors $u_0, w_0 \in \mathbb{Z}^2$ orthogonal with respect to $G$ ($B_Q(u_0, w_0) = 0$) with $Q(u_0)/Q(w_0) \notin \mathbb{Q}$. The orthogonal reflection $\tau \in \mathrm{O}(2)$ fixing $\mathbb{R} u_0$ and negating $\mathbb{R} w_0$ stabilizes the finite-index sublattice $\Lambda_{\mathrm{sym}} := \Lambda \cap \tau(\Lambda) \supseteq \mathbb{Z} u_0 \oplus \mathbb{Z} w_0$. Every non-antipodal pair on $S_R$ is of the form $\{v, \pm \tau(v)\}$ with $v \in \Lambda_{\mathrm{sym}}$. Moreover, $|\Lambda \cap S_R| = 4$ for infinitely many $R$, and taking $v_\pm = m u_0 \pm w_0$ ($m \to \infty$) produces $2$ points on $S_R$ at **constant Euclidean distance** $2\|w_0\| = O(1)$ (hence inside arcs of length $O(1) \ll C R^{1/2}$).

*Proof.*
**(1) Positivity of $D_{\mathrm{rel}}$:** Set $M = \begin{pmatrix} \alpha & \beta \\ \beta & \gamma \end{pmatrix} \ne 0$. Then
$$\operatorname{Tr}(G M) = a\alpha + \frac{b}{2}\beta + \frac{b}{2}\beta + c\gamma = \alpha a + \beta b + \gamma c = 0.$$
Since $G \succ 0$, the symmetric matrix $G^{1/2} M G^{1/2}$ is nonzero with trace $0$, so it has one strictly positive and one strictly negative eigenvalue. Therefore $\det(G)\det(M) = \det(G^{1/2} M G^{1/2}) < 0$, and since $\det(G) > 0$, we obtain $\det(M) = \alpha\gamma - \beta^2 < 0$, i.e. $D_{\mathrm{rel}} = \beta^2 - \alpha\gamma > 0$.

**(2) Universal bound $|\Lambda \cap S_R| \le 4$ (with full degeneracy check):**  
Choose a $\mathbb{Q}$-basis $\{u_1, u_2\}$ of $V_\Lambda$. Clearing denominators, there exist $\mathbb{Q}$-linearly independent integral binary quadratic forms $Q_1, Q_2 \in \mathbb{Z}[x,y]$ such that $Q(x,y) = u_1 Q_1(x,y) + u_2 Q_2(x,y)$. If $\Lambda \cap S_R \ne \varnothing$, fix $(x_0, y_0) \in \Lambda \cap S_R$ and set $m_i = Q_i(x_0, y_0) \in \mathbb{Z}$. Because $u_1, u_2$ are $\mathbb{Q}$-linearly independent, every $(x,y) \in \Lambda \cap S_R$ satisfies the conic intersection system
$$C_1: Q_1(x,y) = m_1, \qquad C_2: Q_2(x,y) = m_2,$$
with $(m_1, m_2) \ne (0,0)$ since $R^2 = u_1 m_1 + u_2 m_2 > 0$.

*Elementary proof:* Form the homogeneous binary quadratic form
$$H(x,y) := m_2 Q_1(x,y) - m_1 Q_2(x,y).$$
Because $Q_1, Q_2$ are $\mathbb{Q}$-linearly independent and $(m_1, m_2) \ne (0,0)$, $H$ is not identically zero. Every $(x,y) \in \Lambda \cap S_R$ satisfies $H(x,y) = 0$. Over $\mathbb{R}$, the zero locus of a nonzero homogeneous binary quadratic form consists of at most $2$ lines through the origin in $\mathbb{R}^2$. Each line through the origin intersects the positive-definite ellipse $Q(x,y) = R^2$ in exactly $2$ antipodal points. Hence $|\Lambda \cap S_R| \le 4$, comprising at most $2$ antipodal pairs, so any open semicircle contains at most $2$ points.

*Bézout / common-component check:* Could $C_1, C_2 \subset \mathbb{P}^2_{\mathbb{C}}$ share a 1-dimensional irreducible component $Z$?
- If $Z$ is an irreducible conic, then $Q_2 - m_2 = \lambda(Q_1 - m_1)$ ($\lambda \in \mathbb{C}^\times$), forcing $Q_2 = \lambda Q_1$, contradicting $\mathbb{Q}$-linear independence.
- If $Z$ is a line $L(x,y) = c_0$:
  - If $c_0 = 0$, then $(0,0) \in C_1 \cap C_2$, forcing $m_1 = m_2 = 0 \implies R^2 = 0$, impossible.
  - If $c_0 \ne 0$, since $Q_i(x,y) - m_i$ is even under $(x,y) \mapsto (-x,-y)$, both $L(x,y) - c_0$ and $L(x,y) + c_0$ divide $Q_i(x,y) - m_i$. These two linear factors are coprime (as $c_0 \ne 0$), so $L(x,y)^2 - c_0^2$ divides both degree-$2$ polynomials $Q_1 - m_1$ and $Q_2 - m_2$, forcing $Q_1, Q_2$ to be scalar multiples of $L^2$, contradicting $\mathbb{Q}$-linear independence.

Thus $C_1, C_2$ have no common component in $\mathbb{P}^2_{\mathbb{C}}$, and Bézout's theorem confirms $|C_1 \cap C_2| \le 2 \cdot 2 = 4$.

**(3) Exact 2-vs-4 dichotomy:**  
Suppose $v_1 = (x_1, y_1)$ and $v_2 = (x_2, y_2)$ are **non-antipodal** points of $\Lambda \cap S_R$. Put $u = v_1 - v_2 = (u_x, u_y) \ne 0$ and $w = v_1 + v_2 = (w_x, w_y) \ne 0$. Then $x_1^2 - x_2^2 = u_x w_x$, $y_1^2 - y_2^2 = u_y w_y$, and $x_1 y_1 - x_2 y_2 = \frac{1}{2}(u_x w_y + u_y w_x) \in \mathbb{Z}$. Subtracting $Q(v_1) - Q(v_2) = 0$ gives
$$a (u_x w_x) + b \left(\frac{u_x w_y + u_y w_x}{2}\right) + c (u_y w_y) = 0.$$
Because $(\alpha, \beta, \gamma)$ generates the 1-dimensional $\mathbb{Q}$-relation space of $(a,b,c)$, there exists $t \in \mathbb{Q}^\times$ such that
$$\left(u_x w_x, \; \frac{u_x w_y + u_y w_x}{2}, \; u_y w_y\right) = t (\alpha, \beta, \gamma).$$
Compute the discriminant of this triple:
$$t^2(\beta^2 - \alpha\gamma) = \left(\frac{u_x w_y + u_y w_x}{2}\right)^2 - u_x w_x u_y w_y = \left(\frac{u_x w_y - u_y w_x}{2}\right)^2 = \bigl(\det(v_1, v_2)\bigr)^2.$$
Since $v_1, v_2 \in S_R$ are non-antipodal, they are linearly independent over $\mathbb{R}$, so $\det(v_1, v_2) \ne 0$. Therefore
$$D_{\mathrm{rel}} = \beta^2 - \alpha\gamma = \left(\frac{\det(v_1, v_2)}{t}\right)^2 \in (\mathbb{Q}^\times)^2,$$
which forces $D_{\mathrm{rel}} \in \mathbb{Z}_{>0}$ to be a **perfect square** $d^2$. This immediately proves **Subcase 2a**.

Conversely, if $D_{\mathrm{rel}} = d^2$ ($d \in \mathbb{Z}_{>0}$), the homogeneous binary quadratic equation $\gamma X^2 - 2\beta X Y + \alpha Y^2 = 0$ has discriminant $4\beta^2 - 4\alpha\gamma = 4 d^2$, so it splits into two distinct rational lines in $\mathbb{Q}^2$, spanned by primitive vectors $u_0, w_0 \in \mathbb{Z}^2$ (unique up to signs and swapping) satisfying $(u_{0,x} w_{0,x}, \frac{u_{0,x} w_{0,y} + u_{0,y} w_{0,x}}{2}, u_{0,y} w_{0,y}) \propto (\alpha, \beta, \gamma)$. Hence $B_Q(u_0, w_0) = 0$. Since $\{u_0, w_0\}$ is a $\mathbb{Q}$-basis of $\mathbb{Q}^2$ in which $G$ diagonalizes to $\operatorname{diag}(Q(u_0), Q(w_0))$, we have $V_\Lambda = \operatorname{span}_{\mathbb{Q}}\{Q(u_0), Q(w_0)\}$, so $r(\Lambda) = 2 \implies Q(u_0)/Q(w_0) \notin \mathbb{Q}$. Every non-antipodal pair $(v_1, v_2)$ on $S_R$ satisfies $\{v_1 - v_2, v_1 + v_2\} \subset \mathbb{Q} u_0 \cup \mathbb{Q} w_0$, i.e. $v_2 = \pm \tau(v_1)$, so $v_1, v_2 \in \Lambda_{\mathrm{sym}} = \Lambda \cap \tau(\Lambda)$. Finally, $m u_0 \pm w_0 \in \Lambda_0 := \mathbb{Z} u_0 \oplus \mathbb{Z} w_0 \subseteq \Lambda_{\mathrm{sym}}$ lie on $S_R$ ($R = \sqrt{m^2 Q(u_0) + Q(w_0)}$) at Euclidean distance $2\|w_0\| = O(1)$ for all $m \ge 1$. $\square$

**Remark 1.2 (Index $> 2$ Subtlety & Modular-Curve Geometry).**  
A common pitfall in Subcase 2b is assuming $\Lambda$ itself must be reflection-invariant (rectangular or centered-rectangular, index $1$ or $2$). That is **false**: the index $[\Lambda : \mathbb{Z} u_0 \oplus \mathbb{Z} w_0] = |\det(u_0, w_0)|$ can be any positive integer! For example, $Q(x,y) = 3x^2 - 2xy + \sqrt{2}\, y^2$ has relation $(\alpha,\beta,\gamma) = (2, 3, 0)$ with $D_{\mathrm{rel}} = 9 = 3^2$, orthogonal primitive vectors $u_0 = (1,0)$ and $w_0 = (1,3)$ of index $3$, and reflection $\tau(0,1) = (-\frac{2}{3}, -1) \notin \mathbb{Z}^2$; yet $\Lambda_0 = \mathbb{Z} u_0 \oplus \mathbb{Z} w_0$ still yields $4$ points $(m \pm 1, \pm 3)$ on $S_R$ with $O(1)$-spaced pairs. Geometrically, in the upper half-plane $\mathbb{H}$ ($\tau = v_2/v_1$), the condition $\alpha a + \beta b + \gamma c = 0$ defines a rational geodesic $\gamma|\tau|^2 + 2\beta\operatorname{Re}(\tau) + \alpha = 0$: Subcase 2b corresponds to geodesics connecting two **rational cusps** in $\mathbb{P}^1(\mathbb{Q})$ (whose Farey distance is $|\det(u_0, w_0)|$), while Subcase 2a corresponds to **closed geodesics** connecting real quadratic conjugates in $\mathbb{Q}(\sqrt{D_{\mathrm{rel}}})$.

---

## 2. Arithmetic 2D Lattices ($r(\Lambda) = 1$): Imaginary Quadratic Orders & Field-Level Invariance

When $r(\Lambda) = 1$, rescaling $\Lambda$ by a positive scalar $\lambda^{-1/2}$ reduces $Q$ to a **primitive integral positive-definite binary quadratic form**
$$Q(x,y) = A x^2 + B x y + C y^2, \qquad A, B, C \in \mathbb{Z}, \quad \gcd(A,B,C) = 1, \quad A > 0, \quad D = B^2 - 4AC < 0.$$
Write $D = f^2 D_K$ where $D_K < 0$ is the fundamental discriminant of $K = \mathbb{Q}(\sqrt{D_K})$ and $f \ge 1$ is the conductor of the order $\mathcal{O}_D = \mathbb{Z} + f\mathcal{O}_K$. Via the $\mathbb{R}$-linear map $\phi(x,y) = A x + \frac{B + \sqrt{D}}{2} y$, we have $|\phi(x,y)|^2 = A \cdot Q(x,y)$, so $\Lambda_Q$ is **isometric** to
$$\Lambda_Q \cong \frac{1}{\sqrt{A}} \mathfrak{a} \subset \mathbb{C}, \qquad \mathfrak{a} = \left[A, \frac{B+\sqrt{D}}{2}\right] \subset \mathcal{O}_D, \quad N(\mathfrak{a}) = A, \quad \det(\Lambda_Q) = \frac{\sqrt{|D|}}{2}.$$

**Normalization convention.** For comparing across lattices of different covolumes, define:
- **Raw arc count:** $M(\Lambda; C, R) := \max\{|\Lambda \cap \Gamma| : \Gamma \subset S_R, \, |\Gamma| = C R^{1/2}\}$ (angular window $\Delta\theta = C R^{-1/2} = C N^{-1/4}$).
- **Covolume-normalized arc count:** $M_{\mathrm{norm}}(\Lambda; C, R) := M(\Lambda; C (\det\Lambda)^{1/4}, R)$ (invariant under dilations $\Lambda \mapsto \lambda\Lambda$, since $(\det \Lambda)^{1/4} R^{1/2}$ scales linearly with $\lambda$).

---

### Theorem 3 (Field-Level Equivalence: Independence of Ideal Class, UFD Property, and Conductor)

Fix an imaginary quadratic field $K = \mathbb{Q}(\sqrt{D_K})$. Let $\Lambda_1, \Lambda_2$ be **any** two arithmetic 2D lattices with endomorphism field $K$ (arbitrary conductors $f_1, f_2 \ge 1$ and arbitrary proper ideal classes $[\mathfrak{a}_1] \in \mathrm{Cl}(\mathcal{O}_{f_1})$, $[\mathfrak{a}_2] \in \mathrm{Cl}(\mathcal{O}_{f_2})$).
1. There exists an injective similarity $T: \Lambda_1 \hookrightarrow \Lambda_2$ of explicit scaling factor $\mu(\Lambda_1, \Lambda_2) > 0$. Specifically:
   - If $f_1 = f_2 = 1$ (maximal-order ideals $\mathfrak{a}_1, \mathfrak{a}_2 \subset \mathcal{O}_K$), then
     $$\mu(\Lambda_1, \Lambda_2) = \sqrt{N(\mathfrak{i})} \le \left(\frac{|D_K|}{3}\right)^{1/4},$$
     where $\mathfrak{i} \subset \mathcal{O}_K$ is an integral ideal of minimal norm in the class $[\mathfrak{a}_1][\mathfrak{a}_2]^{-1} \in \mathrm{Cl}(K)$.
   - For general conductors $f_1, f_2 \ge 1$, $\mu(\Lambda_1, \Lambda_2) \le f_2 \cdot (|D_K|/3)^{1/4}$.
2. Consequently, for all $C > 0$ and $R > 0$:
   $$M(\Lambda_1; C, R) \le M\bigl(\Lambda_2;\, \mu(\Lambda_1, \Lambda_2)^{1/2} C, \; \mu(\Lambda_1, \Lambda_2) R\bigr).$$
3. Therefore, the **Cilleruelo–Granville Uniform Endpoint Conjecture** ($\sup_R M(\Lambda; C, R) < \infty$ for all $C > 0$) and every asymptotic upper bound $O_C(g(R))$ (for slowly varying $g$) depend **ONLY on the imaginary quadratic field $K = \mathbb{Q}(\sqrt{D_K})$** — they are independent of the conductor $f$, the ideal class $[\mathfrak{a}]$, and whether $\mathcal{O}_f$ is a UFD.

*Proof.* First suppose $f_1 = f_2 = 1$, so $\Lambda_j = N(\mathfrak{a}_j)^{-1/2} \mathfrak{a}_j$. The fractional ideal $\mathfrak{c} = \mathfrak{a}_2 \mathfrak{a}_1^{-1} \subset K$ is a lattice in $\mathbb{C}$ of covolume $\det(\mathfrak{c}) = \frac{N(\mathfrak{a}_2)}{N(\mathfrak{a}_1)} \frac{\sqrt{|D_K|}}{2}$. By Hermite's constant $\gamma_2 = 2/\sqrt{3}$ in $\mathbb{R}^2$, there exists $\gamma \in \mathfrak{c} \setminus \{0\}$ with
$$|\gamma|^2 \le \frac{2}{\sqrt{3}} \det(\mathfrak{c}) = \sqrt{\frac{|D_K|}{3}} \frac{N(\mathfrak{a}_2)}{N(\mathfrak{a}_1)}.$$
The map $T_\gamma(z / \sqrt{N(\mathfrak{a}_1)}) := \gamma z / \sqrt{N(\mathfrak{a}_2)}$ injects $\Lambda_1$ into $\Lambda_2$ (since $\gamma \mathfrak{a}_1 \subseteq \mathfrak{a}_2$), and is a Euclidean similarity of scaling factor $\mu = |\gamma| \sqrt{N(\mathfrak{a}_1)/N(\mathfrak{a}_2)} \le (|D_K|/3)^{1/4}$. Note $\mathfrak{i} := \gamma \mathfrak{a}_1 \mathfrak{a}_2^{-1} \subset \mathcal{O}_K$ is an integral ideal in $[\mathfrak{a}_1][\mathfrak{a}_2]^{-1}$ with $N(\mathfrak{i}) = \mu^2$. For general conductors $f_1, f_2$, choose $\mathrm{SL}_2(\mathbb{Z})$-equivalent representatives with $\gcd(N(\mathfrak{a}_j), f_j) = 1$; then $\tilde{\mathfrak{a}}_j := \mathfrak{a}_j \mathcal{O}_K$ has $N(\tilde{\mathfrak{a}}_j) = N(\mathfrak{a}_j)$ and $f_2 \tilde{\mathfrak{a}}_2 \subseteq \mathfrak{a}_2 \subseteq \tilde{\mathfrak{a}}_2$, so multiplying $\gamma$ by $f_2$ maps $\mathfrak{a}_1 \subseteq \tilde{\mathfrak{a}}_1$ into $f_2 \tilde{\mathfrak{a}}_2 \subseteq \mathfrak{a}_2$ with factor $\le f_2 (|D_K|/3)^{1/4}$. Finally, a similarity of factor $\mu$ sends an arc of length $C R^{1/2}$ on $S_R$ to an arc of length $\mu C R^{1/2} = (\mu^{1/2} C) (\mu R)^{1/2}$ on $S_{\mu R}$. $\square$

---

## 3. Genus-Theory Half-Angle Chord Bound & Uniform-in-Discriminant Log Bound

A central question for non-UFD orders ($h(K) > 1$) is how the failure of unique factorization of elements affects the primitive chord inequality (`docs/exact_nested_profile_residual_extraction.md`, eq. (1) and (9)). Remarkably, **Gauss's genus theory** ($\mathrm{Cl}(K)[2]$) completely repairs the half-angle extraction and produces a sharp cancellation of the ramified ideal norm $r$ that makes the logarithmic bound **completely independent of $D_K$ and $h(D_K)$**.

### Lemma 3.1 (Half-Angle Ideal Factorization in $\mathrm{Cl}(K)[2]$)

Let $K = \mathbb{Q}(\sqrt{D_K})$ be any imaginary quadratic field, $\mathfrak{a} \subset \mathcal{O}_K$ a proper ideal of norm $A$, and $z_1, z_2 \in \mathfrak{a}$ two non-associate elements of common norm $A N$. Write $(z_j) = \mathfrak{a} \mathfrak{b}_j$ ($N(\mathfrak{b}_j) = N$), $\mathfrak{d}_{12} := \gcd(\mathfrak{b}_1, \mathfrak{b}_2)$ with $d_{12} := N(\mathfrak{d}_{12})$, and $\mathfrak{b}_j = \mathfrak{d}_{12} \mathfrak{q}_j$. Then:
1. $\mathfrak{q}_2 = \bar{\mathfrak{q}}_1$ and $[\mathfrak{q}_1] \in \mathrm{Cl}(K)[2]$ (a 2-torsion / ambiguous ideal class).
2. The quotient $\tilde{w}_{12} := \frac{z_1 \bar{z}_2}{A d_{12}}$ lies in $\mathcal{O}_K$ with principal ideal $(\tilde{w}_{12}) = \mathfrak{q}_1^2$ and norm $(N / d_{12})^2$.
3. By Gauss's genus theory, $[\mathfrak{q}_1]$ is represented by a squarefree product of ramified prime ideals $\mathfrak{r} = \bar{\mathfrak{r}} \subset \mathcal{O}_K$ with $\mathfrak{r}^2 = (r)$, $r = N(\mathfrak{r}) \mid D_K$, $1 \le r \le \sqrt{|D_K|}$. Then $\mathfrak{r} \mathfrak{q}_1 = (u_{12})$ is **principal**, with $u_{12} \in \mathfrak{r} \subset \mathcal{O}_K$ satisfying
   $$N(u_{12}) = r \frac{N}{d_{12}}, \qquad u_{12}^2 = \varepsilon_{12} \, r \, \tilde{w}_{12} \qquad (\varepsilon_{12} \in \mathcal{O}_K^\times).$$
4. Every nonzero $u \in \mathfrak{r}$ satisfies:
   $$\operatorname{Im}(u) \ne 0 \implies |\operatorname{Im}(u)| \ge \frac{\sqrt{|D_K|}}{2}, \qquad \operatorname{Re}(u) \ne 0 \implies |\operatorname{Re}(u)| \ge \frac{r}{2}.$$

*Proof.* (1)–(2): Since $\mathfrak{q}_1 \bar{\mathfrak{q}}_1 = \mathfrak{q}_2 \bar{\mathfrak{q}}_2$ and $\gcd(\mathfrak{q}_1, \mathfrak{q}_2) = \mathcal{O}_K$, unique factorization of ideals in the Dedekind domain $\mathcal{O}_K$ gives $\mathfrak{q}_2 = \bar{\mathfrak{q}}_1$. Moreover, $[\mathfrak{q}_1] = [\mathfrak{b}_1][\mathfrak{d}_{12}]^{-1} = [\mathfrak{b}_2][\mathfrak{d}_{12}]^{-1} = [\bar{\mathfrak{q}}_1] = [\mathfrak{q}_1]^{-1}$, so $[\mathfrak{q}_1]^2 = 1$. Since $\mathfrak{a}\bar{\mathfrak{a}} = (A)$ and $\mathfrak{d}_{12}\bar{\mathfrak{d}}_{12} = (d_{12})$, we have $(z_1 \bar{z}_2) = (A d_{12}) \mathfrak{q}_1^2$, giving $\tilde{w}_{12} \in \mathcal{O}_K$.  
(3): Every class in $\mathrm{Cl}(K)[2]$ is represented by a ramified ideal $\mathfrak{r} = \prod_{p \in S} \mathfrak{p}_p$ with $\mathfrak{r} = \bar{\mathfrak{r}}$, $\mathfrak{r}^2 = (r)$. Replacing $\mathfrak{r}$ by its complement relative to $(\sqrt{D_K})$ (or $(\sqrt{-m})$ when $D_K = -4m$) preserves the class $[\mathfrak{r}]$ and replaces $r$ by $|D_K|/r$ (or $m/r$), so we may choose $r \le \sqrt{|D_K|}$. Since $[\mathfrak{r} \mathfrak{q}_1] = [\mathfrak{q}_1]^2 = 1$, $\mathfrak{r}\mathfrak{q}_1 = (u_{12})$ is principal and $(u_{12}^2) = (r \tilde{w}_{12})$.  
(4): Since $\mathfrak{r} \subset \mathcal{O}_K$, any $u \in \mathfrak{r}$ with $\operatorname{Im}(u) \ne 0$ has $|\operatorname{Im}(u)| \ge \sqrt{|D_K|}/2$. For the real part, check all four arithmetic cases of $(D_K, r)$:
- $D_K \equiv 1 \pmod 4$ ($r$ odd dividing $|D_K|$): $\mathfrak{r} = \mathbb{Z} r + \mathbb{Z} \frac{r + \sqrt{D_K}}{2}$, so $\operatorname{Re}(u) \in \frac{r}{2}\mathbb{Z}$.
- $D_K = -4m$ ($m \equiv 1, 2 \pmod 4$), $r$ odd dividing $m$: $\mathfrak{r} = \mathbb{Z} r + \mathbb{Z} \sqrt{-m}$, so $\operatorname{Re}(u) \in r\mathbb{Z}$.
- $D_K = -4m$ ($m \equiv 1 \pmod 4$), $r = 2 r_0$ ($r_0 \mid m$ odd): $\mathfrak{r} = \mathbb{Z}(2r_0) + \mathbb{Z}(r_0 + \sqrt{-m})$, so $\operatorname{Re}(u) \in r_0 \mathbb{Z} = \frac{r}{2}\mathbb{Z}$.
- $D_K = -4m$ ($m \equiv 2 \pmod 4$), $r = 2 r_0 \mid m$: $\mathfrak{r} = \mathbb{Z} r + \mathbb{Z} \sqrt{-m}$, so $\operatorname{Re}(u) \in r\mathbb{Z}$.

In every case, $\operatorname{Re}(u) \ne 0 \implies |\operatorname{Re}(u)| \ge r/2$. $\square$

---

### Theorem 4 (Genus-Theory Chord Inequality & Uniform-in-Discriminant Log Bound)

1. **(Chord Bound — Zero $D_K$-Dependence):** Let $z_1, z_2 \in \mathfrak{a} \subset \mathcal{O}_K$ be distinct points of norm $A N$ separated by angle $0 < |\theta_1 - \theta_2| \le C_0 N^{-1/4}$ with $C_0 \le 1/2$ (so $|\theta_1 - \theta_2| < \pi/3$, excluding associates). Then
   $$d_{12} = N(\gcd(\mathfrak{b}_1, \mathfrak{b}_2)) \le \max\!\left(\frac{r}{|D_K|},\, \frac{1}{r}\right) C_0^2 N^{1/2} \le C_0^2 N^{1/2}.$$
2. **(Uniform-in-Discriminant Log Bound):** For **every** primitive positive-definite integral binary quadratic form $Q(x,y) = A x^2 + B x y + C y^2$ of **any** discriminant $D < 0$ (any conductor $f \ge 1$, any class number $h(D)$), every $R \ge 2$, and every $C > 0$, any arc of length $C R^{1/2}$ on $Q(x,y) = R^2$ contains at most
   $$M(\Lambda_Q; C, R) \le \lceil 2C \rceil \left(1 + \frac{\log R}{2 \log 2}\right)$$
   lattice points — with **zero dependence on $D$, $f$, or $h(D)$**.

*Proof.*
**(1)** From Lemma 3.1(3), $u_{12}^2 = \varepsilon_{12} r \tilde{w}_{12}$ with $\arg(\tilde{w}_{12}) = \theta_1 - \theta_2 \in (-1/2, 1/2) \setminus \{0\}$.
- If $D_K < -4$, then $\varepsilon_{12} \in \{+1, -1\}$.
  - If $\varepsilon_{12} = +1$: $\arg(u_{12}) \equiv \frac{\theta_1-\theta_2}{2} \pmod \pi$, so $\operatorname{Im}(u_{12}) \ne 0$ and
    $$\frac{\sqrt{|D_K|}}{2} \le |\operatorname{Im}(u_{12})| = \sqrt{\frac{r N}{d_{12}}}\left|\sin\frac{\theta_1-\theta_2}{2}\right| \le \sqrt{\frac{r N}{d_{12}}} \frac{C_0}{2} N^{-1/4} \implies d_{12} \le \frac{r}{|D_K|} C_0^2 N^{1/2}.$$
  - If $\varepsilon_{12} = -1$: $\arg(u_{12}) \equiv \frac{\pi}{2} + \frac{\theta_1-\theta_2}{2} \pmod \pi$, so $\operatorname{Re}(u_{12}) \ne 0$ and Lemma 3.1(4) gives
    $$\frac{r}{2} \le |\operatorname{Re}(u_{12})| = \sqrt{\frac{r N}{d_{12}}}\left|\sin\frac{\theta_1-\theta_2}{2}\right| \le \sqrt{\frac{r N}{d_{12}}} \frac{C_0}{2} N^{-1/4} \implies d_{12} \le \frac{1}{r} C_0^2 N^{1/2}.$$
    (Notice that replacing $\mathfrak{r}$ by its complement $\mathfrak{r}'$ of norm $|D_K|/r$ swaps $\varepsilon_{12} = -1$ with $+1$ and $1/r$ with $r'/|D_K|$!)
- If $D_K = -3$ ($r = 1$), $\mathcal{O}_K^\times = \{\pm 1, \pm \omega, \pm \omega^2\}$ has squares $\{1, \omega, \omega^2\}$ of index $2$, so multiplying $u_{12}$ by a unit reduces $\varepsilon_{12}$ to $\pm 1$, giving $d_{12} \le C_0^2 N^{1/2}$.
- If $D_K = -4$ ($r = 1$), $\varepsilon_{12} = \pm 1$ gives $d_{12} \le \frac{1}{4} C_0^2 N^{1/2}$; if $\varepsilon_{12} = \pm i$, then $(1 \mp i)u_{12} \in \mathbb{Z}[i]$ has nonzero imaginary part ($\ge 1$) and modulus $\sqrt{2N/d_{12}}$, giving $d_{12} \le \frac{1}{2} C_0^2 N^{1/2}$.

**(2)** Pass to an $\mathrm{SL}_2(\mathbb{Z})$-equivalent representative with $\gcd(A, f) = 1$, and embed $\Lambda_Q \subset \frac{1}{\sqrt{A}}(\mathfrak{a}\mathcal{O}_K)$ (a maximal-order lattice of discriminant $D_K$). Subdivide the arc of length $C R^{1/2}$ into $s = \lceil 2C \rceil$ subarcs of angular width $\le C_0 N^{-1/4}$ with $C_0 = 1/2$. On one subarc containing $M_0$ points, divide out the common ideal gcd $\mathfrak{g} = \gcd_j((z_j))$ (which cancels all inert primes and all ramified primes, leaving a proper ideal $\mathfrak{a}'$ and a reduced norm $N' = N / N(\mathfrak{g}) \le N$ supported solely on split primes of $K$, with angular width $\le C_0 (N')^{-1/4}$). For every pair $a < b$, let $d_{ab}^{\log} = \log(N' / d_{ab}) = \sum_{p \mid N'} |a_a(p) - a_b(p)| \log p$. By Part (1), $d_{ab}^{\log} \ge \frac{W'}{2} + \log 4$ ($W' = \log N'$). Summing over all $\binom{M_0}{2}$ pairs and applying the layer-cake identity $\sum_{a<b} d_{ab}^{\log} \le \frac{M_0^2}{4} W'$ yields
$$\binom{M_0}{2} \left(\frac{W'}{2} + \log 4\right) \le \frac{M_0^2}{4} W' \implies (M_0 - 1) \log 4 \le \frac{W'}{2} \le \log R \implies M_0 \le 1 + \frac{\log R}{2 \log 2}.$$
Multiplying by $s = \lceil 2C \rceil$ completes the proof. $\square$

**Corollary 4.1 (Sublogarithmic Bound for Every $K$).**  
For any fixed imaginary quadratic field $K = \mathbb{Q}(\sqrt{D_K})$, inert primes $q$ with $\left(\frac{D_K}{q}\right) = -1$ have Dirichlet density $1/2$ and cannot divide the primitive ideal norm $N(\mathfrak{q}_i)$. Hence the inert-prime cofactor argument of `docs/inert_prime_cofactor_bound.md` carries over directly (using the ideal-norm chord quotients $N(\tilde{w}_{ij}) = (N'/d_{ij})^2$ or $u_{ij}$ via Lemma 3.1) to yield $M(\Lambda_Q; C, R) \le (c_K + \varepsilon)\frac{\log R}{\log\log R}$ for every arithmetic lattice of field $K$.

**Corollary 4.2 (Uniform All-Great-Circles Bound in $\mathbb{Z}^d$, Any $d \ge 2$).**  
Let $d \ge 2$ and let $\Pi \subset \mathbb{R}^d$ be **any** 2-plane through the origin. Then for every $R \ge 2$ and $C > 0$, any arc of length $C R^{1/2}$ on the great circle $\Pi \cap S^{d-1}_R$ contains at most $\lceil 2C \rceil (1 + \frac{\log R}{2\log 2})$ points of $\mathbb{Z}^d$, **uniformly in $\Pi$ and $d$**.

*Proof.* If $\operatorname{rank}(\mathbb{Z}^d \cap \Pi) \le 1$, the whole great circle has $\le 2$ points. If $\operatorname{rank}(\mathbb{Z}^d \cap \Pi) = 2$, the squared Euclidean norm restricts to $g \cdot Q(x,y)$ where $g \ge 1$ is an integer and $Q$ is a primitive positive-definite integral binary quadratic form. Dividing by $g$ replaces $N$ by $N/g$ and $C$ by $C g^{-1/4} \le C$, so Theorem 4(2) applies with zero dependence on $\Pi$ or $d$. $\square$

---

## 4. What Genuinely Changes Across Arithmetic Lattices: Non-UFD Class Groups, Genus Partitions, and Anisotropy

Although Theorem 3 shows the qualitative uniform-endpoint conjecture depends only on $K$, **four genuine structural differences** arise across imaginary quadratic orders:

1. **Class-group obstruction in the nested Boolean profile ($h(K) > 1$):**  
   In $\mathbb{Z}[i]$ (`docs/exact_nested_profile_residual_extraction.md`), each threshold block $H_T$ ($T \subseteq [m]$) is a principal element and $P_i = \prod_{T \ni i} H_T$. For $h(K) > 1$:
   - Each block $\mathfrak{H}_T$ is an **ideal** of arbitrary class $[\mathfrak{H}_T] \in \mathrm{Cl}(K)$, NOT necessarily principal.
   - However, by Lemma 3.1(1), every row product $\mathfrak{q}_i = \prod_{T \ni i} \mathfrak{H}_T$ satisfies the **$m$ linear class-group constraints**
     $$\prod_{T \ni i} [\mathfrak{H}_T] \in \mathrm{Cl}(K)[2] \qquad (i = 1, \dots, m).$$
   - Consequently, when $h(K)$ is **odd** (e.g., $D_K = -23$, $h=3$; $D_K = -47$, $h=5$), $\mathrm{Cl}(K)[2] = \{1\}$, so every row ideal $\mathfrak{q}_i$ and every edge ideal $\mathfrak{q}_{ij}$ is **automatically principal**, even though the underlying Boolean blocks $\mathfrak{H}_T$ can be non-principal!
   - When $h(K)$ is **even** (e.g., $D_K = -20$, $h=2$; $D_K = -56$, $h=4$), non-trivial 2-torsion classes $\mathfrak{r}_i \in \mathrm{Cl}(K)[2]$ appear as fixed ramified multipliers $\mathfrak{r}_i \mathfrak{q}_i = (P_i)$.

2. **Genus-coset restriction of the exponent box:**  
   In $\mathbb{Z}[i]$, every exponent vector $a \in \prod_{p \mid N} \{0, \dots, e_p\}$ gives an actual circle point. For $h(K) > 1$, flipping $\mathfrak{p}_p \mapsto \bar{\mathfrak{p}}_p$ multiplies the ideal class by $[\mathfrak{p}_p]^{-2} \in \mathrm{Cl}(K)^2$ (the **principal genus**). Thus, for a fixed $N$:
   - All ideals $\mathfrak{b}$ of norm $N$ lie in a **single genus** $\mathcal{G} = [\mathfrak{b}_0] \cdot \mathrm{Cl}(K)^2$.
   - The points of a specific form $Q$ (ideal class $[\mathfrak{a}]$) are cut out by the **class-group congruence**
     $$\prod_{p \mid N} [\mathfrak{p}_p]^{2 a(p) - e_p} = [\mathfrak{a}]^{-1} \prod_{p \mid N} [\mathfrak{p}_p]^{-e_p} \in \mathrm{Cl}(K),$$
     which restricts the exponent box to a single coset of $\ker(\psi: \mathbb{Z}^{\omega(N)} \to \mathrm{Cl}(K)^2)$ of index up to $|\mathrm{Cl}(K)^2| = h(K)/2^{\omega(D_K)-1}$ (for non-principal split primes).
   - **Isometric intra-genus transfer (observed empirically in Section 8 for $\mathbb{Z}[\sqrt{-14}]$!):** If $N$ has a split prime $p$ with $[\mathfrak{p}_p]^2$ of order $2$ (e.g. $C_4$ class group of $D_K = -56$) on which all points of a short-arc cluster agree, swapping $\mathfrak{p}_p \leftrightarrow \bar{\mathfrak{p}}_p$ rigidly rotates the entire cluster into the other ideal class in the same genus, preserving all pairwise angles, $d_{ij}$, and $H_\Sigma$ **identically**.

3. **Split prime $p = 2$ and unit count $w_K$:**  
   - $\mathbb{Z}[\omega]$ ($D_K = -3$) has $w_K = 6$ units and minimal covolume $\sqrt{3}/2 \approx 0.866$, making short arcs appear at much smaller $N$ than in $\mathbb{Z}^2$ (first 3-pt $C=1$ cluster at $N = 6{,}097$ vs $128{,}605$ for $\mathbb{Z}^2$).
   - Discriminants $D_K \equiv 1 \pmod 8$ (such as $\mathcal{O}_{-7}, \mathcal{O}_{-23}, \mathcal{O}_{-47}$) have **$p = 2$ split**! This gives huge multiplicities $r_Q(2^k m)$ at small $N$ (in our exhaustive scan up to $N \le 300{,}000$, $\mathcal{O}_{-7}$ beats both $\mathbb{Z}^2$ and $\mathbb{Z}[\omega]$ in covolume-normalized $\ge 3$-point circle counts: $40$ vs $29$ vs $9$).

4. **Skewness / Anisotropy Barrier for Large $|D_K|$ (and Why Non-Principal Classes Beat Principal Classes at Small $N$):**  
   For the principal form $x^2 + m y^2 = N$ ($m$ large), the lattice is highly skewed ($\lambda_2/\lambda_1 = \sqrt{m}$). We prove an exact skewness barrier near the axes:
   - **Proposition 4.3 (Short-Axis & Long-Axis Skewness Barrier):** Let $Q(x,y) = x^2 + m y^2 = N$ ($m \ge 1$).
     1. Near the long axis $(0, \sqrt{N/m})$: an arc of covolume-normalized length $C_{\mathrm{norm}} R_{\mathrm{norm}}^{1/2}$ has $y$-variation $\Delta y \le \frac{C_{\mathrm{norm}}^2}{2 m^{1/4}}$, forcing **at most $2$ points** whenever $m > (C_{\mathrm{norm}}^2 / 2)^4$.
     2. Near the short axis $(\sqrt{N}, 0)$: if $3$ distinct points $(x_1, y_1), (x_2, y_2), (x_3, y_3)$ ($x_1 > x_2 > x_3 \ge 0$) satisfy $x_1 - x_3 \le J$, then **$m < J^3$**. In particular, on a covolume-normalized $C_{\mathrm{norm}} R_{\mathrm{norm}}^{1/2}$ arc centered at $(\sqrt{N}, 0)$ (where $J \le \frac{C_{\mathrm{norm}}^2}{8} m^{1/4}$), there are **at most $2$ points** whenever $m > (C_{\mathrm{norm}}^2/8)^{12}$!

   *Proof of (2).* Put $j_1 = x_1 - x_2 \in [1, J-1]$ and $j_2 = x_1 - x_3 \in [2, J]$, so $0 < j_2 - j_1 = x_2 - x_3 < J$. From $j_k(2x_1 - j_k) = x_1^2 - x_{k+1}^2 = m(y_{k+1}^2 - y_1^2)$, we get $\frac{m}{g_k} \mid (2x_1 - j_k)$ where $g_k = \gcd(m, j_k) \le j_k \le J$. Hence $G := \gcd(m/g_1, m/g_2) = m/\operatorname{lcm}(g_1, g_2) \ge m/(g_1 g_2) > m/J^2$ divides both $2x_1 - j_1$ and $2x_1 - j_2$, and therefore divides $j_2 - j_1 > 0$. Thus $m/J^2 < G \le j_2 - j_1 < J$, i.e. $m < J^3$. $\square$

   This explains our striking empirical finding in Section 8: in **every** non-UFD field tested ($\mathbb{Z}[\sqrt{-5}]$, $\mathcal{O}_{-23}$, $\mathcal{O}_{-47}$), the **non-principal** reduced forms ($2x^2+2xy+3y^2$, $2x^2+xy+3y^2$, $2x^2+xy+6y^2$) produce substantially more short-arc clusters at small $N$ than the principal form, because they are geometrically rounder ($\lambda_2/\lambda_1 \approx 1.2\text{--}1.7$ vs $\sqrt{|D|/4}$) and represent smaller split primes!

---

## 5. Universal 4-Point $O(R^{1/3})$ and 5-Point $o(R^{1/2})$ Lower-Bound Families for Every Arithmetic Lattice

A key test of whether alternative arithmetic lattices could have a strictly smaller uniform bound than $\mathbb{Z}^2$ (recall `docs/cyclotomic_five_row_subendpoint_family.md` proved $M(\mathbb{Z}^2; C) \ge 5$) is whether the cyclotomic Fibonacci construction generalizes to arbitrary imaginary quadratic fields — **including non-UFD rings** where elements lack unique factorization.

### Theorem 5 (Universal Pell-Cyclotomic Lower Bounds)

Let $m \ge 2$ be any non-square integer, let $(t_1, u_1) \in \mathbb{Z}_{>0}^2$ be the fundamental solution of Pell's equation $t_1^2 - m u_1^2 = 1$, and put $\varepsilon = t_1 + u_1 \sqrt{m} > 1$, $x = \varepsilon^2$, and $(t_r, u_r)$ via $\varepsilon^r = t_r + u_r \sqrt{m}$. Define the oriented Pell elements in $\mathbb{Z}[\sqrt{-m}]$ for odd $r \ge 1$:
$$H_r := t_r + u_r \sqrt{-m}, \qquad \widetilde{H}_r := \begin{cases} H_r & \text{if } r \equiv 1 \pmod 4, \\ \overline{H_r} & \text{if } r \equiv 3 \pmod 4. \end{cases}$$
Then:
1. **(Exact Norm & Angle):** $N(H_r) = t_r^2 + m u_r^2 = t_{2r} = \frac{x^r + x^{-r}}{2}$, and
   $$\arg(H_r) = \frac{\pi}{4} - \arctan(x^{-r}) \qquad (\text{exact identity, zero error terms!}).$$
2. **(Universal 4-Point $O(R^{1/3})$ Family):** For every integer $n \ge 1$, the four distinct elements of $\mathbb{Z}[\sqrt{-m}]$
   $$H_n H_{n+1} \overline{H_{n+2}}, \quad H_n \overline{H_{n+1}} H_{n+2}, \quad \overline{H_n} H_{n+1} H_{n+2}, \quad -\overline{H_n}\,\overline{H_{n+1}}\,\overline{H_{n+2}}$$
   have identical norm $N_n = t_{2n} t_{2n+2} t_{2n+4}$ and span an arc of length $L_n$ satisfying
   $$\lim_{n \to \infty} \frac{L_n}{R_n^{1/3}} = x + 1 = \varepsilon^2 + 1.$$
3. **(Exact Element-Level Cyclotomic Integrality — Even When $h(-4m) > 1$!):** For every odd $e \ge 1$, the Möbius-inverted cyclotomic factor $C_e := \prod_{d \mid e} \widetilde{H}_d^{\mu(e/d)}$ is an **actual element of $\mathbb{Z}[\sqrt{-m}]$** (never a non-principal ideal or fraction!), and $\widetilde{H}_r = \prod_{e \mid r} C_e$ holds identically in $\mathbb{Z}[\sqrt{-m}]$.
4. **(Universal 5-Point $o(R^{1/2})$ Lower Bound):** Applying the five-row divisor-closed template of `docs/cyclotomic_five_row_subendpoint_family.md` ($k \ge 19$ odd, $k \equiv 0,1 \pmod 3$, $n_1 = xzw$, $n_2 = y^2 w$, $n_3 = y z^2$, $n_4 = yzw$, $4h - L = k^2 - 15k - 44 > 0$) to the factors $\{C_{e d}\}_{e \in E}$ yields **5 distinct elements $P_1, \dots, P_5 \in \mathbb{Z}[\sqrt{-m}]$** of identical norm $N$ on an arc of length $L \asymp R^{1 - 2h/L_{\mathrm{deg}}} = o(R^{1/2})$ (exponent $0.49952$ at $k=19$, $0.49906$ at $k=21$). By Theorem 3, for **every** arithmetic 2D lattice $\Lambda$ and **every** $C > 0$,
   $$M(\Lambda; C) \ge 5.$$

*Proof.*
**(1)** $t_r^2 + m u_r^2 = \frac{1}{4}[(\varepsilon^r + \varepsilon^{-r})^2 + (\varepsilon^r - \varepsilon^{-r})^2] = \frac{\varepsilon^{2r} + \varepsilon^{-2r}}{2} = t_{2r}$, and $\tan(\arg H_r) = \frac{u_r\sqrt{m}}{t_r} = \frac{1 - x^{-r}}{1 + x^{-r}} = \tan(\frac{\pi}{4} - \arctan(x^{-r}))$.  
**(2)** All four products have limiting angle $\frac{\pi}{4}$ (since $\pi - \frac{3\pi}{4} = \frac{\pi}{4}$), and their angle perturbations $-\arctan(x^{-r})$ span width $2(x^{-n} + x^{-(n+1)}) + O(x^{-3n})$, while $R_n = N_n^{1/2} \sim 2^{-3/2} x^{(3n+3)/2} \implies R_n^{2/3} \sim \frac{1}{2} x^{n+1}$, so $R_n^{2/3} \Delta\theta_n \to x + 1$.  
**(3)** Write $\sigma_r = (-1)^{(r-1)/2} = i^{r-1}$ and formally identify $i \cdot u_r\sqrt{m} = u_r\sqrt{-m}$. Then
$$\widetilde{H}_r = \frac{1 + i\sigma_r}{2} \varepsilon^{-r}(\varepsilon^{2r} - i^r) = \frac{1 + i^r}{2} i^r \varepsilon^{-r} \bigl((-i\varepsilon^2)^r - 1\bigr) = \widetilde{H}_1 \prod_{\substack{e \mid r \\ e \ge 3}} \Bigl( i^{\phi(e)/2} \varepsilon^{-\phi(e)} \Phi_e(-i \varepsilon^2) \Bigr).$$
For any odd $e \ge 3$, $\Phi_e(w) = \sum_{j=0}^{2s} c_j w^j$ ($2s = \phi(e)$) is palindromic ($c_{2s-j} = c_j \in \mathbb{Z}$), so
$$C_e = i^s \varepsilon^{-2s} \Phi_e(-i\varepsilon^2) = c_s + \sum_{k=1}^{s} c_{s+k}\Bigl((-i)^k \varepsilon^{2k} + i^k \varepsilon^{-2k}\Bigr).$$
For even $k = 2\ell$, $(-i)^k \varepsilon^{2k} + i^k \varepsilon^{-2k} = 2(-1)^\ell t_{2k} \in \mathbb{Z}$; for odd $k = 2\ell+1$, it equals $2(-1)^{\ell+1} i(\varepsilon^{2k} - \varepsilon^{-2k}) = 2(-1)^{\ell+1} u_{2k} \sqrt{-m} \in \mathbb{Z}\sqrt{-m}$. Thus $C_e \in \mathbb{Z}[\sqrt{-m}]$ for every odd $e \ge 1$!  
**(4)** Using $v_j(e) = \mathbf{1}_{e \mid n_j}$ ($j \le 4$) and $v_5 = v_1 + v_2 + v_3$, every difference $v_i - v_j$ has zero Möbius transform below $h = n_1$ and even base-layer parity (shifting limiting phase by a multiple of $\pi$, absorbed by $\pm 1 \in \mathbb{Z}[\sqrt{-m}]^\times$ without even needing the $F = 1 + 2i$ prefactor of $\mathbb{Z}[i]$!). Exact layerwise cancellation removes common factors inside $\mathbb{Z}[\sqrt{-m}]$ directly, yielding five distinct equal-norm points with $\Delta\theta \asymp x^{-d h}$ and $R \asymp x^{d L/2}$, hence $L / R^{1/2} \asymp x^{-d(h - L/4)} \to 0$. $\square$

**Bonus — Sharp Eisenstein $\mathbb{Z}[\omega]$ Lucas 4-Point Family:**  
In $\mathbb{Z}[\omega]$ ($\omega = \frac{1+\sqrt{-3}}{2}$, $Q(u,v) = u^2 + uv + v^2$), the Pell-3 recurrence $U_0 = 0, U_1 = 1, U_{n+1} = 4 U_n - U_{n-1}$ gives $E_d := U_{(d+1)/2} - U_{(d-1)/2} \omega \in \mathbb{Z}[\omega]$ with $N(E_d) = \frac{1}{4}[(2+\sqrt{3})^d + (2-\sqrt{3})^d]$ and $\arg(E_d) \to -\frac{\pi}{12}$. Exploiting the **6th root of unity** $\omega^{-1} = 1 - \omega$ (angle $-\pi/3$, aligning $\frac{\pi}{4}$ with $-\frac{\pi}{12}$), the four points
$$E_{2n-1} E_{2n+1} \overline{E_{2n+3}}, \quad E_{2n-1} \overline{E_{2n+1}} E_{2n+3}, \quad \overline{E_{2n-1}} E_{2n+1} E_{2n+3}, \quad \omega^{-1} \overline{E_{2n-1}}\,\overline{E_{2n+1}}\,\overline{E_{2n+3}}$$
achieve $L_n / R_n^{1/3} \to 4 + 2\sqrt{3} \approx 7.4641$ with **constant** minimal triangle areas $2\operatorname{Area}/\det = [14, 12]$ for all $n \ge 2$ (already $L / R^{1/2} = 0.5453 < 1$ at $n = 4$, $N = 4.33 \times 10^{13}$).

---

## 6. Non-Origin-Centered Circles and Higher-Dimensional Lattices

### 6.1 Non-Origin-Centered Circles $(x - \alpha)^2 + (y - \beta)^2 = R^2$ in $\mathbb{Z}^2$

**Proposition 6.1 (Fixed Irrational Center).**  
Let $(\alpha, \beta) \in \mathbb{R}^2 \setminus \mathbb{Q}^2$ be fixed. Set $r_{\mathrm{cen}} := \dim_{\mathbb{Q}} \operatorname{span}_{\mathbb{Q}}\{1, \alpha, \beta\} \in \{2, 3\}$.
- If $r_{\mathrm{cen}} = 3$, then **every** circle centered at $(\alpha, \beta)$ contains **at most $1$ point** of $\mathbb{Z}^2$.
- If $r_{\mathrm{cen}} = 2$, then **every** circle centered at $(\alpha, \beta)$ contains **at most $2$ points** of $\mathbb{Z}^2$. This bound is sharp even on $O(1)$-length arcs (e.g., center $(\sqrt{2}, 0)$, points $(x, \pm 1)$ at distance $2$).

*Proof.* Subtracting $(x_1-\alpha)^2 + (y_1-\beta)^2 = (x_2-\alpha)^2 + (y_2-\beta)^2$ yields $(x_1^2 + y_1^2 - x_2^2 - y_2^2) - 2\alpha(x_1 - x_2) - 2\beta(y_1 - y_2) = 0$. If $r_{\mathrm{cen}} = 3$, then $x_1 = x_2$ and $y_1 = y_2$. If $r_{\mathrm{cen}} = 2$, there is a unique primitive integer line $p \alpha + q \beta = r$ with $(p,q) \ne (0,0)$; eliminating the rational-dependent coordinate forces every lattice point on the circle to satisfy $q x - p y = c_1$ for a fixed integer $c_1$, and a line meets a circle in at most $2$ points. $\square$

**Proposition 6.2 (Fixed Rational Center).**  
For any fixed rational center $(\alpha, \beta) = (p_1/q, p_2/q) \in \mathbb{Q}^2$ ($q \in \mathbb{Z}_{>0}$), multiplying by $q$ sends $(x,y) \mapsto (q x - p_1, q y - p_2) \in \mathbb{Z}^2$ on the origin-centered circle $X^2 + Y^2 = (q R)^2$, yielding
$$M_{\mathbb{Z}^2, (\alpha,\beta)}(C, R) \le M_{\mathbb{Z}^2, (0,0)}\bigl(q^{1/2} C,\, q R\bigr).$$
Thus any uniform bound for origin-centered circles immediately yields a uniform bound (depending on $q, C$) for every fixed rational center.

**Proposition 6.3 (Varying Center $(\alpha,\beta) \in \mathbb{R}^2$).**  
Suppose $M \ge 3$ points of $\mathbb{Z}^2$ lie on a circle of radius $R$ with **arbitrary** center $(\alpha, \beta) \in \mathbb{R}^2$ inside an arc of length $L = C R^{1/2}$. Then:
1. $(\alpha, \beta)$ is automatically rational, with common denominator $q \in \mathbb{Z}_{>0}$ satisfying
   $$q \le \frac{C^3}{4} R^{1/2} \qquad \text{(and in fact } q \le \frac{27 C^3}{4 M^3} R^{1/2} \text{ by subdividing into } \lfloor M/3 \rfloor \text{ subarcs)}.$$
2. Clearing $q$ embeds all $M$ points into an **origin-centered** circle $X^2 + Y^2 = (R')^2$ of radius $R' = q R \le \frac{C^3}{4} R^{3/2}$, inside an arc of length
   $$L' = q L = C q^{1/2} (R')^{1/2} \le \frac{C^{5/2}}{2} (R')^{1/2} R^{1/4} \asymp_C (R')^{2/3}.$$
*Proof.* Translate one point to $(0,0)$; for any other two points $P_2, P_3$ in the arc, the circumcenter solves a $2 \times 2$ integer system of determinant $2(x_2 y_3 - x_3 y_2) = 4 \operatorname{Area}(\triangle P_1 P_2 P_3)$. By Jarník's elementary circular-triangle inequality, $\operatorname{Area}(\triangle P_1 P_2 P_3) \le \frac{L^3}{16 R}$, giving $q \le 4\operatorname{Area} \le \frac{L^3}{4 R} = \frac{C^3}{4} R^{1/2}$ (and replacing $L$ by $3L/M$ on a densest 3-point subarc gives the $M^{-3}$ improvement). $\square$

*Takeaway:* Allowing the center to vary freely pushes the $C R^{1/2}$ problem up to the **super-endpoint scale $(R')^{2/3}$** on origin-centered circles (where uniformity is known to fail above $R^{1/2}$ for general arcs, and where Bombieri–Pila gives $O_\varepsilon(R^{1/4+\varepsilon})$ / Jarník gives $O(R^{1/3})$).

---

### 6.2 Higher-Dimensional Lattices ($\mathbb{Z}^3$, $\mathbb{Z}^4$, Hurwitz Quaternions)

Higher dimensions split cleanly into two opposite regimes:
1. **1D Great-Circle Arcs of Length $C R^{1/2}$:** By Corollary 4.2, the uniform-in-discriminant bound $O((C+1)\log R)$ holds across **all** great circles $\Pi \cap S^{d-1}_R$ in $\mathbb{Z}^d$ for every $d \ge 2$!
2. **$(d-1)$-Dimensional Spherical Caps of Radius $C R^{1/2}$:** The uniform bound **FAILS DRAMATICALLY** for every $d \ge 3$!

### Theorem 6.4 (Failure of Uniformity on $C R^{1/2}$ Spherical Caps for All $d \ge 3$)

Let $d \ge 3$ and let $C \ge \sqrt{2}$. On the sphere $S^{d-1}_R \subset \mathbb{R}^d$, there exist infinitely many radii $R = m \in \mathbb{Z}_{>0}$ such that the spherical cap of Euclidean radius $\sqrt{2} R^{1/2}$ around the north pole $(0, \dots, 0, m)$ contains:
- For **$d = 3$ ($\mathbb{Z}^3$)**: at least $r_2(2m - 1) = \exp\!\left((\log 2 + o(1)) \frac{\log R}{\log\log R}\right)$ lattice points.
- For **$d = 4$ ($\mathbb{Z}^4$ and the Hurwitz quaternion lattice $\mathcal{H} = D_4^* \supset \mathbb{Z}^4$)**: at least $r_3(2m - 1) \gg_\varepsilon R^{1/2 - \varepsilon}$ lattice points (and averaging over $k \le C^2/2$ gives $\asymp C^3 R^{1/2}$).
- For **$d \ge 5$ ($\mathbb{Z}^d$)**: at least $r_{d-1}(2m - 1) \asymp R^{(d-3)/2}$ lattice points.

*Proof.* Set $R = m \in \mathbb{Z}_{>0}$ and take the hyperplane slice $x_d = m - 1$. Every $(x_1, \dots, x_{d-1}) \in \mathbb{Z}^{d-1}$ satisfying $x_1^2 + \dots + x_{d-1}^2 = 2m - 1$ gives a point $x = (x_1, \dots, x_{d-1}, m-1) \in \mathbb{Z}^d \cap S^{d-1}_m$ whose squared distance to $(0, \dots, 0, m)$ is $(2m - 1) + 1 = 2m = 2 R$, i.e. Euclidean distance exactly $\sqrt{2} R^{1/2}$.
- For $d = 3$, choose $2m - 1 = \prod_{j=1}^t p_j$ (product of the first $t$ primes $\equiv 1 \pmod 4$) to obtain $r_2(2m-1) = 4 \cdot 2^t = \exp((\log 2 + o(1))\frac{\log R}{\log\log R})$.
- For $d = 4$, choose $2m - 1 \equiv 1 \text{ or } 3 \pmod 8$ squarefree; Gauss's three-squares theorem and Siegel's bound $h(-4(2m-1)) \gg_\varepsilon (2m-1)^{1/2-\varepsilon}$ give $r_3(2m-1) \gg_\varepsilon R^{1/2-\varepsilon}$. Since $\mathbb{Z}^4 \subset \mathcal{H}$, the same lower bound holds for Hurwitz quaternions.
- For $d \ge 5$, the Hardy–Littlewood / Siegel–Minkowski asymptotic gives $r_{d-1}(2m-1) \asymp m^{(d-3)/2} = R^{(d-3)/2}$. $\square$

*Geometric explanation of why $d = 2$ is critical:* A cap of radius $C R^{1/2}$ has sagitta $s = C^2/2 = O(1)$, so it intersects $O(C^2)$ lattice hyperplanes $x_d = m - k$, each cutting a $(d-2)$-sphere of squared radius $\asymp R$. Only for $d = 2$ is a $0$-sphere finite ($\le 2$ points); for $d = 3$ it is an entire circle of radius $\asymp R^{1/2}$, and for $d \ge 4$ it is a sphere of dimension $\ge 2$!

---

## 7. Bridge Audit for `@theta-transfer`: Lattice Variation, Genus Averaging, and Theta Series

Can varying the imaginary quadratic field $K = \mathbb{Q}(\sqrt{D})$ or averaging across a genus of lattices for the **same** $N = R^2$ supply a new mechanism to bound short-arc clusters in $\mathbb{Z}[i]$?

1. **Varying the imaginary quadratic field $K = \mathbb{Q}(\sqrt{D})$ at fixed $N$: OBSTRUCTED.**  
   For a worst-case radius $N = \prod_{j=1}^{\omega(N)} p_j^{e_j}$ ($p_j \equiv 1 \pmod 4$), $N$ is represented by $\mathcal{O}_K$ for another discriminant $D$ only if $\left(\frac{D}{p_j}\right) = +1$ for all $j$, which has density $2^{-\omega(N)}$ (forcing $|D|$ up to $2^{\omega(N)}$ or $\operatorname{rad}(N)$ in the worst case). Worse, the prime ideal angles $\theta_{\mathfrak{p}_j}^{(K)}$ in $\mathbb{Q}(\sqrt{D})$ are algebraically independent of the Gaussian prime angles $\theta_{\pi_j}^{(\mathbb{Z}[i])}$, so a short-arc cluster on $x^2+y^2=N$ induces **no** angular concentration on $Q_D(x,y) = N$.
2. **Genus-averaging of single-variable spherical-harmonic theta series: OBSTRUCTED (confirms `#7` & `#8`).**  
   For a form $Q$ of discriminant $D_K$, the angular exponential sum $\sum_{Q(x,y)=N} e^{i k \theta_j} = N^{-k/2} a_{Q,k}(N)$ is the $N$-th Fourier coefficient of the weight-$(k+1)$ theta series $\Theta_Q^{(k)}(\tau) \in S_{k+1}(\Gamma_0(|D_K|), \chi_{D_K})$. Detecting an arc of width $\Delta\theta = C N^{-1/4}$ requires harmonics up to $K \asymp N^{1/4}$, where $\dim S_{k+1} \asymp k |D_K|$ and Deligne's sharp bound $|a_f(N)| \le d(N) N^{k/2}$ matches the trivial total count $r_Q(N) \approx d(N)$ when prime phases align coherently. Averaging over the genus $\mathcal{G}$ (Siegel–Weil) kills all $k \ge 1$ cusp forms or averages across distinct ideal classes without preventing concentration in one class.
3. **What DOES survive for `@theta-transfer`:**
   - **Rank-raising over the SAME field $K = \mathbb{Q}(i)$:** Unlike rank-1 $\mathbb{Z}[i]$ (where $h(-4)=1$, trivial genus), definite Hermitian $\mathbb{Z}[i]$-lattices of rank $r \ge 2$ have nontrivial genus mass $\sum_{L' \in \mathrm{gen}(L)} |\operatorname{Aut}(L')|^{-1}$, allowing unitary theta lifts $U(1) \to U(r)$ or higher-degree Siegel/Hermitian theta kernels evaluated on $r$-tuples $(z_{i_1}, \dots, z_{i_r})$ from a single cluster. (Any such proposal must still pass `@devil-advocate`'s Trap #10 worst-case $N$ audit and beat the $K \asymp N^{1/4}$ harmonic wall.)
   - **Non-UFD testbed for arithmetic geometry / Bost-slope routes:** By Theorem 3, any proof of uniformity via Kummer covers / Bost slope / CDT25 holonomy for $\mathbb{Z}[i]$ should either work uniformly for all $K$ (using Lemma 3.1's $\mathrm{Cl}(K)[2]$ half-angle elements $u_{ij}$) or explicitly use $h(-4)=1$ — testing candidate lemmas on $\mathbb{Z}[\omega]$ ($w_K=6$) and $\mathbb{Z}[\sqrt{-5}]$ ($h=2$, non-UFD) is a sharp sanity check for hidden UFD assumptions!

---

## 8. Computational & Empirical Laboratory

All scripts are reproducible and stored in `/Users/cxc/.gemini/antigravity/brain/dcf2d162-29c4-48d0-ad7a-3f1acef766e2/scratch/`:
- `alt_lattices_scan.py` (exhaustive scan $Q(x,y) \le 300{,}000$ across 18 lattices)
- `alt_lattices_deep_analysis.py` (exact ideal-multiplication enumeration for $N = \prod_{j=1}^{11} p_j$ across 13 forms)
- `test_pell_families.py` & `exact_4pt_families.py` (exact integer geometry of 4-point $O(R^{1/3})$ families)
- `verify_5pt_and_records.py` (exact big-integer verification of 5-point $o(R^{1/2})$ Pell-cyclotomic clusters)

### Table 8.1: Exhaustive Scan of $Q(x,y) \le 300{,}000$ Across 18 Arithmetic 2D Lattices

| Lattice / Form | $D$ | $h(D)$ | $\det\Lambda$ | Max ($C=1$ raw) | Max ($C=1$ norm) | Max ($C=2$ raw) | $\#\{\ge 3\}$ raw | First $\ge 3$ raw | $\#\{\ge 3\}$ norm |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\mathbb{Z}^2$ $(1,0,1)$ | $-4$ | $1$ | $1.00$ | $3$ @ $128{,}605$ | $3$ @ $128{,}605$ | $4$ @ $60{,}125$ | $9$ | $128{,}605$ | $9$ |
| $\mathbb{Z}[\omega]$ $(1,1,1)$ | $-3$ | $1$ | $0.87$ | $3$ @ $6{,}097$ | $3$ @ $6{,}097$ | $4$ @ $4{,}921$ | **$38$** | **$6{,}097$** | $29$ |
| $\mathcal{O}_{-7}$ $(1,1,2)$ ($2$ splits!) | $-7$ | $1$ | $1.32$ | $3$ @ $29{,}348$ | $3$ @ $9{,}116$ | $4$ @ $30{,}272$ | $26$ | $29{,}348$ | **$40$** |
| $\mathbb{Z}[\sqrt{-2}]$ $(1,0,2)$ | $-8$ | $1$ | $1.41$ | $2$ @ $19$ | $2$ @ $19$ | $3$ @ $2{,}193$ | $0$ | — | $0$ |
| $\mathcal{O}_{-11}$ $(1,1,3)$ | $-11$ | $1$ | $1.66$ | $3$ @ $85{,}581$ | $3$ @ $7{,}659$ | $3$ @ $75$ | $5$ | $85{,}581$ | $25$ |
| $\mathbb{Z}[\sqrt{-5}]$ princ $(1,0,5)$ | $-20$ | $2$ | $2.24$ | $2$ @ $21$ | $2$ @ $21$ | $3$ @ $1{,}449$ | $0$ | — | $0$ |
| $\mathbb{Z}[\sqrt{-5}]$ **non-princ** $(2,2,3)$ | $-20$ | $2$ | $2.24$ | $2$ @ $23$ | **$3$ @ $208{,}803$** | $3$ @ $567$ | $0$ | — | **$2$** |
| $\mathcal{O}_{-23}$ princ $(1,1,6)$ | $-23$ | $3$ | $2.40$ | $2$ @ $6$ | $3$ @ $40{,}608$ | $3$ @ $312$ | $0$ | — | $5$ |
| $\mathcal{O}_{-23}$ **non-princ** $(2,1,3)$ | $-23$ | $3$ | $2.40$ | $2$ @ $12$ | **$3$ @ $33{,}408$** | $3$ @ $156$ | $0$ | — | **$14$** |
| $\mathcal{O}_{-47}$ princ $(1,1,12)$ | $-47$ | $5$ | $3.43$ | $2$ @ $12$ | $3$ @ $31{,}164$ | $3$ @ $1{,}272$ | $0$ | — | $4$ |
| $\mathcal{O}_{-47}$ **non-princ** $(2,1,6)$ | $-47$ | $5$ | $3.43$ | $2$ @ $24$ | **$3$ @ $30{,}528$** | $3$ @ $636$ | $0$ | — | **$10$** |
| $\mathbb{Z}[\sqrt{-14}]$ $(1,0,14)$, $(2,0,7)$, $(3,2,5)$ | $-56$ | $4$ ($C_4$) | $3.74$ | $2$ | $2$ | $3$ | $0$ | — | $0$ |
| $\mathcal{O}_{-84}$ $(1,0,21)$, $(3,0,7)$ | $-84$ | $4$ ($C_2^2$) | $4.58$ | $2$ | $2$ | $3$ | $0$ | — | $0$ |
| $\mathbb{Z}[2i]$ non-max $(1,0,4)$ | $-16$ | $1$ ($f=2$) | $2.00$ | $2$ @ $17$ | $2$ @ $17$ | $3$ @ $13{,}325$ | $0$ | — | $0$ |
| $\mathbb{Z}[3i]$ non-max $(1,0,9)$ | $-36$ | $2$ ($f=3$) | $3.00$ | $2$ @ $37$ | $3$ @ $281{,}125$ | $3$ @ $4{,}633$ | $0$ | — | $1$ |

### Table 8.2: High-Multiplicity Squarefree Circles ($N = \prod_{j=1}^{11} p_j$, First 11 Split Primes)

| Lattice / Form | $N$ (11 split primes) | Total Pts | raw $C=1$ | norm $C=1$ | norm $C=2$ | $\min\delta_{ij}$ | $\overline{\delta}_{ij}$ | $H_\Sigma$ | $H_\Sigma/W$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\mathbb{Z}^2$ $(1,0,1)$ | $9.90 \times 10^{16}$ | $8{,}192$ | $2$ | $2$ | $3$ | $0.35$ | $3.04$ | $2.64$ | $0.067$ |
| $\mathbb{Z}[\omega]$ $(1,1,1)$ | $1.95 \times 10^{17}$ | $12{,}288$ | **$3$** | **$3$** | $3$ | $1.36$ | $6.64$ | $6.58$ | $0.165$ |
| $\mathbb{Z}[\sqrt{-5}]$ princ $(1,0,5)$ | $3.50 \times 10^{16}$ | $0$ (wrong genus) | $0$ | $0$ | $0$ | — | — | — | — |
| $\mathbb{Z}[\sqrt{-5}]$ non-princ $(2,2,3)$ | $3.50 \times 10^{16}$ | $4{,}096$ | $2$ | **$3$** | $3$ | $1.98$ | $6.35$ | $5.89$ | $0.155$ |
| $\mathcal{O}_{-23}$ princ / non-princ | $4.17 \times 10^{15}$ | $1{,}360$ / $1{,}368$ | $1$ / $1$ | $2$ / $2$ | $2$ / $2$ | — | — | — | — |
| $\mathbb{Z}[\sqrt{-14}]$ princ $(1,0,14)$ | $1.44 \times 10^{16}$ | $2{,}048$ | $2$ | $2$ | $3$ | **$0.07$** | **$5.47$** | **$5.19$** | **$0.140$** |
| $\mathbb{Z}[\sqrt{-14}]$ ord-2 $(2,0,7)$ | $1.44 \times 10^{16}$ | $2{,}048$ | $2$ | $2$ | $3$ | **$0.07$** | **$5.47$** | **$5.19$** | **$0.140$** |
| $\mathbb{Z}[\sqrt{-14}]$ ord-4 $(3,2,5)$ | $1.44 \times 10^{16}$ | $0$ (wrong genus) | $0$ | $0$ | $0$ | — | — | — | — |
| $\mathcal{O}_{-84}$ gen-2 $(3,0,7)$ | $1.23 \times 10^{16}$ | $4{,}096$ | $2$ | $2$ | $3$ | $-0.26$ | $3.18$ | $4.01$ | $0.108$ |

*(Note the exact isometric match between $\mathbb{Z}[\sqrt{-14}]$ principal $(1,0,14)$ and order-2 $(2,0,7)$ in Table 8.2 — both sit in $\mathrm{Cl}(K)^2$, and swapping a single order-4 split prime rigidly maps the extremal cluster across classes!)*

### Table 8.3: Exact Big-Integer Verification of 4-Point $O(R^{1/3})$ and 5-Point $o(R^{1/2})$ Families

| Family & Lattice | Size $m$ | $\log_{10} N$ | Asymptotic Law | $L / R^{1/2}$ (raw) | $L_{\mathrm{norm}} / R^{1/2}$ | $2\operatorname{Area}/\det$ (exact) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $\mathbb{Z}^2$ CG-Fib $n=7$ (repo benchmark) | $4$ | $8.75$ | $O(R^{1/3})$ | $0.8188$ | $0.8188$ | $[6, 2]$ |
| $\mathbb{Z}[\omega]$ Lucas-Eisenstein $n=4$ ($\omega$-aligned) | $4$ | $13.64$ | $L/R^{1/3} \to 4+2\sqrt{3}$ | $0.5453$ | $0.5652$ | $[14, 12]$ |
| $\mathbb{Z}[\sqrt{-2}]$ Pell $n=4$ | $4$ | $22.06$ | $L/R^{1/3} \to 18+12\sqrt{2}$ | $0.5071$ | $0.4650$ | $[384, 408]$ |
| $\mathbb{Z}[\sqrt{-3}]$ Pell $n=4$ | $4$ | $16.26$ | $L/R^{1/3} \to 8+4\sqrt{3}$ | $0.6598$ | $0.5751$ | $[48, 56]$ |
| $\mathbb{Z}[\sqrt{-5}]$ Pell $n=4$ (non-UFD, $h=2$) | $4$ | $36.71$ | $L/R^{1/3} \to 162+72\sqrt{5}$ | $0.2816$ | $0.2303$ | $[23040, 23184]$ |
| $\mathbb{Z}[\sqrt{-14}]$ Pell $n=4$ (non-UFD, $h=4$) | $4$ | $43.40$ | $L/R^{1/3} \to 450+120\sqrt{14}$ | $0.2175$ | $0.1564$ | $[107520, 107760]$ |
| **$\mathbb{Z}[\sqrt{-2}]$ Pell-Cyclotomic $k=19$** | **$5$** | $50238.0$ | $L \asymp R^{0.499518}$ | **$7.97 \times 10^{-13}$** | — | exact 5 distinct pts |
| **$\mathbb{Z}[\sqrt{-3}]$ Pell-Cyclotomic $k=19$** | **$5$** | $37532.8$ | $L \asymp R^{0.499520}$ | **$9.96 \times 10^{-10}$** | — | exact 5 distinct pts |
| **$\mathbb{Z}[\sqrt{-5}]$ Pell-Cyclotomic $k=19$ (non-UFD!)** | **$5$** | $82287.0$ | $L \asymp R^{0.499516}$ | **$1.22 \times 10^{-20}$** | — | exact 5 distinct pts |


---

## 9. Round 2 Addendum: Uniform-in-$D_K$ Sublogarithmic Bounds (Bounded-Exponent $N$ and Unrestricted General $N$)

Combining Theorem 4 with `@fresh-analyst`'s all-prime cofactor refinement (`docs/fresh_audit_and_new_routes.md`, Proposition 1.1) and analyzing all four prime splitting types in arbitrary imaginary quadratic orders yields **two new unconditional uniform-in-$D_K$ sublogarithmic theorems**:
1. For **squarefree $N$** (or $\max_p e_p \le E$), the exact uniform-in-$D_K$ leading constant is $c_E = \frac{E+1}{2}$ ($c_1 = 1$ for squarefree $N$, vs. $\frac{E+1}{E+2} = \frac{2}{3}$ for any fixed $K$), proved sharp via CRT + Linnik.
2. For **unrestricted general $N$**, varying $D_K$ adversarially does **NOT** collapse the single-prime bound to $O(\log R)$: the **ramified-prime 2-bucket boost** ($\frac{1}{2} E(M,2)\log|D_K|$) pairs with exact matching coefficient against the **unconditional Hadamard positivity bound** $-\frac{L'}{L}(\sigma, \chi_{D_K}) < \frac{1}{2}\log|D_K|$ to prove an unconditional uniform-in-$D_K$ (and uniform all-great-circles in $\mathbb{Z}^d$) sublogarithmic bound $(\kappa + 1 + \varepsilon)\frac{\log R}{\log\log R}$ with $\kappa + 1 \approx 2.678347$!

---

### Theorem 6 (Master All-Prime Cofactor Inequality for Arbitrary Discriminant $D = f^2 D_K < 0$)

Let $Q(x,y) = A x^2 + B x y + C y^2$ be any primitive positive-definite integral binary quadratic form of discriminant $D = f^2 D_K < 0$ (arbitrary conductor $f \ge 1$, arbitrary ideal class $[\mathfrak{a}] \in \mathrm{Cl}(\mathcal{O}_f)$). Let $z_1, \dots, z_M \in \Lambda_Q$ lie on $Q(x,y) = N = R^2$ inside an arc of length $C R^{1/2}$. After embedding $\Lambda_Q \subseteq \frac{1}{\sqrt{A}}(\mathfrak{a}\mathcal{O}_K)$ (via an $\mathrm{SL}_2(\mathbb{Z})$-equivalent representative with $\gcd(A, f) = 1$) and dividing out the common ideal gcd $\mathfrak{g}_0 = \gcd_j(\mathfrak{b}_j)$ in $\mathcal{O}_K$, let $N' = (R')^2 = N/N(\mathfrak{g}_0) \mid N$ be the reduced norm (supported solely on split primes of $K$), and put $e'_p := v_p(N') \ge 0$ (so $e'_p \le e_p := v_p(N)$ for split $p$, and $e'_p = 0$ for inert and ramified $p$). Define the pairwise collision floor $E(M, q) := \min_{\sum_{r=1}^q n_r = M}\sum_{r=1}^q \binom{n_r}{2}$. Then:
$$\begin{aligned}
F_K(M; N') &:= \sum_{\left(\frac{D_K}{p}\right) = -1} \sum_{k \ge 1} E\bigl(M, (p+1)p^{k-1}\bigr) \log p \\
&\quad + \sum_{\left(\frac{D_K}{p}\right) = +1} \sum_{k \ge 1} E\bigl(M, (e'_p+1)(p-1)p^{k-1}\bigr) \log p \\
&\quad + \sum_{\substack{p \mid D_K \\ p \ge 3}} \left(\frac{1}{2} E(M, 2) + \sum_{k \ge 1} E(M, 2 p^k)\right) \log p \\
&\le b_M \log R' + \binom{M}{2} \log C \;\le\; \frac{M}{4} \log R + \binom{M}{2} \log C,
\end{aligned}$$
where $b_M = \lfloor M^2/4 \rfloor - M(M-1)/4 \le M/4$.

*Proof.*
**Step 1 (Ideal-norm upper bound — zero $D_K$ or $h(K)$ loss):** Write $(z_j) = \mathfrak{a}' \mathfrak{b}'_j$ with $\mathfrak{a}' = (\mathfrak{a}\mathcal{O}_K)\mathfrak{g}_0$ of norm $A' = A N(\mathfrak{g}_0)$ and $N(\mathfrak{b}'_j) = N'$. For $i < j$, set $\mathfrak{d}_{ij} = \gcd(\mathfrak{b}'_i, \mathfrak{b}'_j)$, $d_{ij} = N(\mathfrak{d}_{ij})$, and $\mathfrak{g}_{ij} = \mathfrak{a}'\mathfrak{d}_{ij}$. Since $z_i - z_j \in \mathfrak{g}_{ij} \setminus \{0\}$, the ideal quotient $\mathfrak{c}_{ij} := (z_i - z_j)\mathfrak{g}_{ij}^{-1}$ is a nonzero integral $\mathcal{O}_K$-ideal of norm
$$N(\mathfrak{c}_{ij}) = \frac{|z_i - z_j|^2 / A'}{d_{ij}} \le \frac{C^2 R'}{d_{ij}} = \frac{C^2}{R'} \cdot \frac{N'}{d_{ij}}.$$
Taking $\frac{1}{2}\log$ and summing over all $1 \le i < j \le M$ using $\log(N'/d_{ij}) = \sum_{p \mid N'} |a_i(p) - a_j(p)|\log p$ and the layer-cake bound $\sum_{i<j}\log(N'/d_{ij}) \le \lfloor M^2/4 \rfloor \log N' = 2\lfloor M^2/4 \rfloor \log R'$ gives
$$\frac{1}{2}\sum_{1 \le i < j \le M} \log N(\mathfrak{c}_{ij}) \le b_M \log R' + \binom{M}{2}\log C \le \frac{M}{4}\log R + \binom{M}{2}\log C.$$

**Step 2 (Exact local bucket counts at every prime $p$ via localization):** Fix any rational prime $p$. Because $\mathcal{O}_{K,(p)} := \mathcal{O}_K \otimes_{\mathbb{Z}} \mathbb{Z}_{(p)}$ is a semi-local PID (at most two maximal ideals above $p$), the localized ideal $\mathfrak{a}'_{(p)} = \alpha_p \mathcal{O}_{K,(p)}$ is **principal**, with $v_p(N(\alpha_p)) = v_p(A')$. Put $y_j := z_j/\alpha_p \in \mathcal{O}_{K,(p)}$ and $u_0 := A'/N(\alpha_p) \in \mathbb{Z}_{(p)}^\times$. Then every $y_j$ satisfies $N(y_j) = u_0 N'$ in $\mathbb{Z}_{(p)}$, and $v_p(N(\mathfrak{c}_{ij})) = v_p(N(y_i - y_j)) - v_p(d_{ij})$. This removes non-UFDness, non-principality of $\mathfrak{a}'$, and any $p \mid A'$ simultaneously. Now check the three splitting types:
- **Inert $p$ ($\left(\frac{D_K}{p}\right) = -1$, incl. $p=2$ when $D_K \equiv 5 \pmod 8$):** Here $e'_p = 0$, $v_p(d_{ij}) = 0$, and $N(y_j) = u_0 N' \in \mathbb{Z}_{(p)}^\times$. Since $\mathcal{O}_K/p\mathcal{O}_K \cong \mathbb{F}_{p^2}$ has norm-kernel size $p + 1$ and the norm map is smooth at units (even at $p=2$: for $D_K \equiv 5 \pmod 8$, $\operatorname{Tr}(y\bar w) \equiv b x + a y \pmod 2$ is nonzero for $(a,b)\not\equiv(0,0)\pmod 2$), Hensel lifting gives $(p+1)p^{k-1}$ buckets mod $p^k$. Whenever $y_i \equiv y_j \pmod{p^k}$, we have $p^{2k} \mid N(y_i - y_j)$, contributing $k\log p$ to $\frac{1}{2}\log N(\mathfrak{c}_{ij})$ (i.e. $+\log p$ per depth $k \ge 1$).
- **Split $p$ ($\left(\frac{D_K}{p}\right) = +1$, incl. $p=2$ when $D_K \equiv 1 \pmod 8$, covering both $e'_p = 0$ and $e'_p \ge 1$):** In the semi-local PID $\mathcal{O}_{K,(p)}$, $(p) = (\pi_p)(\bar\pi_p)$. Partition $\{1,\dots,M\}$ into $e'_p + 1$ strata by $s = v_{\mathfrak{p}_p}(y_j) \in \{0,\dots,e'_p\}$; within stratum $s$, write $y_j = \pi_p^s \bar\pi_p^{e'_p - s} \tilde y_j$ with $\tilde y_j \in \mathcal{O}_{K,(p)}^\times$ of fixed unit norm $u_1 \in \mathbb{Z}_{(p)}^\times$. For $i, j$ in the same stratum, $v_p(d_{ij}) = e'_p$, so $v_p(N(\mathfrak{c}_{ij})) = v_p(N(\tilde y_i - \tilde y_j))$. In $\mathcal{O}_{K,(p)}/(p^k) \cong (\mathbb{Z}/p^k\mathbb{Z})^2$, the norm equation $r t \equiv u_1 \pmod{p^k}$ has $\phi(p^k) = (p-1)p^{k-1}$ solutions (each $r \in (\mathbb{Z}/p^k\mathbb{Z})^\times$ uniquely determines $t$). Across $e'_p + 1$ strata there are $(e'_p+1)(p-1)p^{k-1}$ buckets at depth $k \ge 1$, each collision giving $p^{2k} \mid N(\tilde y_i - \tilde y_j)$ (weight $+\log p$ per depth $k \ge 1$).
- **Odd ramified $p \mid D_K$ ($p \ge 3$):** Here $e'_p = 0$, $v_p(d_{ij}) = 0$, $\mathcal{O}_{K,(p)} = \mathbb{Z}_{(p)}[\pi]$ with $\pi = \sqrt{D_K}$, $\pi^2 = p u_D$ ($p \nmid u_D$), and $\mathfrak{p}_p = (\pi)$. Write $y_j = a_j + b_j \pi$; then $a_j^2 - p u_D b_j^2 = u_0 N' \in \mathbb{Z}_{(p)}^\times$.
  - *Depth $0$ (mod $\mathfrak{p}_p$):* $a_j^2 \equiv u_0 N' \pmod p$ has **exactly $2$ solutions** $a_j \equiv \pm a_0 \pmod p$ ($2$ buckets!). Any collision $a_i \equiv a_j \pmod p$ forces $\mathfrak{p}_p \mid (y_i - y_j)$, hence $p \mid N(y_i - y_j)$, contributing $\frac{1}{2}\log p$ to $\frac{1}{2}\log N(\mathfrak{c}_{ij})$.
  - *Depth $k \ge 1$ (mod $\mathfrak{p}_p^{2k+1}$):* Binning by $(a_j \bmod p, \, b_j \bmod p^k)$ gives **$2 p^k$ buckets**. Whenever $a_i \equiv a_j \pmod p$ and $b_i \equiv b_j \pmod{p^k}$, we have $b_i^2 - b_j^2 \equiv 0 \pmod{p^k}$, so $a_i^2 - a_j^2 = p u_D(b_i^2 - b_j^2) \equiv 0 \pmod{p^{k+1}}$. Because $a_i + a_j \equiv 2 a_0 \not\equiv 0 \pmod p$ (as $p \ge 3$), this forces $a_i \equiv a_j \pmod{p^{k+1}}$ automatically! Thus $y_i - y_j \in p^{k+1}\mathbb{Z}_{(p)} + p^k\pi\mathbb{Z}_{(p)} = \mathfrak{p}_p^{2k+1}$, giving $p^{2k+1} \mid N(y_i - y_j)$ — an additional $+2$ in $v_p(N(\mathfrak{c}_{ij}))$, i.e. **$+\log p$** in $\frac{1}{2}\log N(\mathfrak{c}_{ij})$ for each $k \ge 1$!

Summing over all primes $p$ yields $F_K(M; N') \le \frac{1}{2}\sum_{i<j}\log N(\mathfrak{c}_{ij}) \le b_M\log R' + \binom{M}{2}\log C$. $\square$

*(Verified numerically in `scratch/verify_uniform_sublog.py` on non-principal ideals of $\mathbb{Z}[\sqrt{-5}]$, $\mathcal{O}_{-23}$, and $\mathbb{Z}[\sqrt{-14}]$, hitting exact equality at ramified primes: $156.0 = 156.0$ at $p=5$ in $\mathbb{Z}[\sqrt{-5}]$, and $142.0 = 142.0$ at $p=7$ in $\mathbb{Z}[\sqrt{-14}]$.)*

---

### Corollary 6.1 (Uniform-in-$D_K$ Sublogarithmic Bound for Squarefree / Bounded-Exponent $N$)

1. **(Fixed field $K$):** For any fixed imaginary quadratic field $K = \mathbb{Q}(\sqrt{D_K})$, any $E \ge 1$, $C > 0$, $\varepsilon > 0$, and all $R \ge R_0(K, E, C, \varepsilon)$, every form $Q$ of field $K$ and every circle $N = R^2$ with $\max_p v_p(N) \le E$ satisfies
   $$M(\Lambda_Q; C, R) \le \left(\frac{E+1}{E+2} + \varepsilon\right)\frac{\log R}{\log\log R} \qquad \left(\text{squarefree } E = 1: \; \frac{2}{3} + \varepsilon\right).$$
2. **(Uniform over ALL $D = f^2 D_K < 0$, ALL $h(D)$, ALL $f$, and ALL great circles in $\mathbb{Z}^d$):** For every $E \ge 1$, $C > 0$, $\varepsilon > 0$, there exists $R_0(E, C, \varepsilon)$ (**independent of $D_K, f, h(D), d, \Pi$**) such that for every primitive positive-definite binary quadratic form $Q$ of ANY discriminant $D < 0$ and every $R \ge R_0(E, C, \varepsilon)$ with $\max_p v_p(R^2) \le E$,
   $$M(\Lambda_Q; C, R) \le \left(\frac{E+1}{2} + \varepsilon\right)\frac{\log R}{\log\log R} \qquad \left(\text{squarefree } E = 1: \; c_1 = 1\right).$$
3. **(Role of $c_E = \frac{E+1}{2}$ vs. Ramified-Prime Hadamard Tightening):** If one uses **only** the split and inert terms of $F_K$ (ignoring odd ramified primes $p \mid D_K$), the constant $c_E = \frac{E+1}{2}$ ($c_1 = 1$ for squarefree $N$) is sharp across varying $D_K$: by CRT + Linnik's theorem, there exist discriminants $D_K < 0$ splitting every prime $p \le M + 1$, and taking $e_p = E$ for all $p \le M/(E+1)$ costs only $E\vartheta(M/(E+1)) \sim \frac{E}{E+1}M \ll 2M\log M$ of the $\log N$ budget while reducing the split+inert sum to $(\frac{1}{2(E+1)} + o(1))M^2\log M$. However, as Theorem 7 and Corollary 7.2 show below, forcing all small primes to split inevitably forces $\log|D_K| \gtrsim \frac{2}{\kappa+1}\log M$, activating the ramified-prime 2-bucket boost and sharpening the uniform constant strictly below $\frac{E+1}{2}$ (to $0.8427$ at $E=1$)!

*Proof.* (1) follows from Chebotarev/Dirichlet density $1/2$ for inert and split primes in $K$, identically to `@fresh-analyst`'s Proposition 1.1.  
(2) For **every** odd prime $p \ge 3$, $E \ge 1$, and $M \ge 1$, the $p$-term of $F_K(M; N')$ is pointwise $\ge E(M, (E+1)(p-1))\log p$:
- If $p$ is split ($e'_p \le E$): $(e'_p+1)(p-1) \le (E+1)(p-1)$, and $q \mapsto E(M, q)$ is non-increasing.
- If $p$ is inert: $p + 1 \le 2(p-1) \le (E+1)(p-1)$ for all $p \ge 3$, $E \ge 1$.
- If $p$ is odd ramified ($p \mid D_K$): $(E+1)(p-1) \ge 4$, and writing $M = 4a + r$ ($0 \le r \le 3$),
  $$\frac{1}{2}E(M, 2) - E(M, 4) = \frac{2M + \mathbf{1}_{2\nmid M} - r(4-r)}{8} \ge \frac{2M - 4}{8} \ge 0 \quad (\forall M \ge 2),$$
  so $\frac{1}{2}E(M,2) \ge E(M,4) \ge E(M, (E+1)(p-1))$ identically.

Summing $E(M, (E+1)(p-1))\log p \ge (\frac{M^2}{2(E+1)(p-1)} - \frac{M}{2})\log p$ over **all** odd primes $3 \le p \le Y := M/(E+1)$ via Mertens' theorem ($\sum_{p \le Y}\frac{\log p}{p-1} = \log Y + O(1)$) and Chebyshev's theorem ($\sum_{p \le Y}\log p \sim Y$) gives
$$\frac{M^2}{2(E+1)}\log M - O_E(M^2) \le F_K(M; N') \le \frac{M}{4}\log R + \binom{M}{2}\log C \implies M \le \left(\frac{E+1}{2} + \varepsilon\right)\frac{\log R}{\log\log R},$$
with zero dependence on $D_K, f$, or $h(D)$. $\square$

---

### Theorem 7 (Unconditional Uniform-in-$D_K$ Sublogarithmic Bound for Unrestricted General $N$)

Let $\kappa = 1.67834699\dots$ be the unique positive root of $2(\kappa + 1)e^{-\kappa} = 1$, and put
$$c_{\mathrm{unif}} := \kappa + 1 = 2.67834699\dots.$$
Then for every $C > 0$ and $\varepsilon > 0$, there exists $R_0(C, \varepsilon)$ (**completely independent of $D, f, h(D), d, \Pi$**) such that:
1. For **every** primitive positive-definite integral binary quadratic form $Q(x,y) = A x^2 + B x y + C y^2$ of **any** discriminant $D = f^2 D_K < 0$ (any conductor $f \ge 1$, any class number $h(D)$) and **every** $R \ge R_0(C, \varepsilon)$ (**unrestricted $N = R^2$**, arbitrary prime exponents $e_p$):
   $$M(\Lambda_Q; C, R) \le \bigl(c_{\mathrm{unif}} + \varepsilon\bigr)\frac{\log R}{\log\log R}.$$
2. **(Uniform All-Great-Circles Sublogarithmic Theorem in $\mathbb{Z}^d$):** For **every** dimension $d \ge 2$, **every** origin-centered 2-plane $\Pi \subset \mathbb{R}^d$, and **every** $R \ge R_0(C, \varepsilon)$ (unrestricted $R^2$):
   $$\max_{\substack{\Gamma \subset \Pi \cap S^{d-1}_R \\ |\Gamma| = C R^{1/2}}} |\mathbb{Z}^d \cap \Gamma| \;\le\; \bigl(c_{\mathrm{unif}} + \varepsilon\bigr)\frac{\log R}{\log\log R}.$$

*Proof.*
**Lemma 7.1 (Unconditional Hadamard Positivity Bound for Odd Real Characters).**  
For every negative fundamental discriminant $D_K < 0$ ($q = |D_K|$) and every real $\sigma \in (1, 2]$,
$$-\frac{L'}{L}(\sigma, \chi_{D_K}) = \sum_{n=1}^\infty \frac{\Lambda(n)\chi_{D_K}(n)}{n^\sigma} < \frac{1}{2}\log |D_K|.$$

*Proof of Lemma 7.1.* Since $\chi = \chi_{D_K}$ is a real primitive odd Dirichlet character ($\chi(-1) = -1$), the completed $L$-function $\xi(s, \chi) = (q/\pi)^{(s+1)/2}\Gamma((s+1)/2)L(s,\chi)$ is entire of order $1$ with functional equation $\xi(s,\chi) = \xi(1-s,\chi)$ and Hadamard product $\frac{\xi'}{\xi}(s,\chi) = B(\chi) + \sum_\rho(\frac{1}{s-\rho} + \frac{1}{\rho})$, where $\operatorname{Re}(B(\chi)) = -\sum_\rho\operatorname{Re}(\frac{1}{\rho})$ (from $\frac{\xi'}{\xi}(1/2) = 0$ and pairing $\rho \leftrightarrow 1-\bar\rho$). Hence for real $\sigma > 1$,
$$\frac{1}{2}\log\frac{q}{\pi} + \frac{1}{2}\frac{\Gamma'}{\Gamma}\!\left(\frac{\sigma+1}{2}\right) + \frac{L'}{L}(\sigma, \chi) = \frac{\xi'}{\xi}(\sigma, \chi) = \sum_\rho \operatorname{Re}\!\left(\frac{1}{\sigma - \rho}\right) > 0,$$
because every nontrivial zero $\rho = \beta + i\gamma$ satisfies $0 < \beta < 1 < \sigma$, so $\operatorname{Re}(\frac{1}{\sigma-\rho}) = \frac{\sigma-\beta}{(\sigma-\beta)^2+\gamma^2} > 0$ **unconditionally** (no GRH, no Siegel-zero exception!). Rearranging and noting that for $\sigma \in (1, 2]$, $\frac{1}{2}\frac{\Gamma'}{\Gamma}(\frac{\sigma+1}{2}) - \frac{1}{2}\log\pi \le \frac{1}{2}(2-\gamma-2\log 2) - \frac{1}{2}\log\pi < -0.55 < 0$, we obtain $-\frac{L'}{L}(\sigma, \chi) < \frac{1}{2}\log q$. $\square$

**Combining Lemma 7.1 with Theorem 6:**  
Drop the nonnegative split-prime term in Theorem 6 and retain the inert ($3 \le p \le M$) and odd ramified ($p \mid D_K, p \ge 3$) terms:
$$F_{\mathrm{inert+ram}}(M; K) := \sum_{\substack{3 \le p \le M \\ \chi(p) = -1}} E(M, p+1)\log p + \sum_{\substack{p \mid D_K \\ p \ge 3}} \left(\frac{1}{2}E(M, 2) + E(M, 2p)\right)\log p \le \frac{M}{4}\log R + \binom{M}{2}\log C.$$
Using $E(M, p+1) \ge \frac{M^2}{2p} - \frac{M^2}{2p(p+1)} - \frac{M}{2}$, $\frac{1}{2}E(M,2) \ge \frac{M^2}{8}(1 - \frac{2}{M}) = \frac{M^2}{4}(\frac{1}{2} - \frac{1}{M})$, and $E(M, 2p) \ge \frac{M^2}{4p} - \frac{M}{2}$ (for $3 \le p \le M/2$, and $0$ for $p > M/2$), we obtain (with all $O(M^2)$ constants **completely absolute and independent of $D_K$**):
$$F_{\mathrm{inert+ram}}(M; K) \ge \frac{M^2}{4}\left(1 - \frac{2}{M}\right)\left[2\sum_{\substack{3 \le p \le M \\ \chi(p) = -1}} \frac{\log p}{p} + \sum_{\substack{3 \le p \le M/2 \\ p \mid D_K}} \frac{\log p}{p} + \frac{1}{2}\sum_{\substack{p \mid D_K \\ p \ge 3}} \log p\right] - O(M^2). \tag{9.1}$$
Meanwhile, fix $\kappa > 0$ and take $\sigma = 1 + \frac{\kappa}{\log M}$ (so $\sigma \in (1, 2]$ for $M > e^\kappa$). Adding $-\frac{\zeta'}{\zeta}(\sigma) = \frac{1}{\sigma - 1} + O(1)$ and $\frac{L'}{L}(\sigma, \chi) > -\frac{1}{2}\log|D_K|$ (Lemma 7.1), and removing the prime-power tail $\sum_{p}\sum_{m \ge 2}\frac{2\log p}{p^{m\sigma}} = O(1)$ (absolute) and the $p=2$ term ($\le \log 2$), yields
$$\sum_{p \ge 3} \frac{(1 - \chi(p))\log p}{p^\sigma} + \frac{1}{2}\log|D_K| \ge \frac{\log M}{\kappa} - O(1).$$
For $p > M$, $1 - \chi(p) \le 2$, and by the Prime Number Theorem ($\vartheta(x) = x + o(x)$, independent of $D_K$),
$$\sum_{p > M} \frac{(1 - \chi(p))\log p}{p^\sigma} \le 2\sum_{p > M}\frac{\log p}{p^\sigma} = 2\left(-\frac{\vartheta(M)}{M^\sigma} + \sigma\int_M^\infty \frac{\vartheta(x)}{x^{\sigma+1}}\,dx\right) = \left(\frac{2 e^{-\kappa}}{\kappa} + o_\kappa(1)\right)\log M.$$
Since $1 - \chi(p) = 2\mathbf{1}_{\chi(p)=-1} + \mathbf{1}_{p \mid D_K}$, $p^{-\sigma} \le p^{-1}$, $\sum_{M/2 < p \le M}\frac{\log p}{p} = \log 2 + o(1)$, and $\log|D_K| \le \sum_{p \ge 3, p \mid D_K}\log p + \log 8$ (as $D_K$ is a fundamental discriminant), subtracting the $p > M$ tail gives
$$2\sum_{\substack{3 \le p \le M \\ \chi(p) = -1}} \frac{\log p}{p} + \sum_{\substack{3 \le p \le M/2 \\ p \mid D_K}} \frac{\log p}{p} + \frac{1}{2}\sum_{\substack{p \mid D_K \\ p \ge 3}} \log p \ge \left(\frac{1 - 2e^{-\kappa}}{\kappa} - o_\kappa(1)\right)\log M. \tag{9.2}$$
Every error term in (9.1)–(9.2) is **100% independent of $D_K$, $f$, and $h(D)$**! Substituting (9.2) into (9.1) and comparing with $\frac{M}{4}\log R + \binom{M}{2}\log C$ gives
$$\frac{M^2}{4}\left(\frac{1 - 2e^{-\kappa}}{\kappa} - o_\kappa(1)\right)\log M - O_C(M^2) \le \frac{M}{4}\log R \implies M \le \left(\frac{\kappa}{1 - 2e^{-\kappa}} + \varepsilon\right)\frac{\log R}{\log\log R}$$
for all $R \ge R_0(C, \varepsilon)$. Maximizing $\frac{1 - 2e^{-\kappa}}{\kappa}$ over $\kappa > 0$ gives the unique critical point $2(\kappa + 1)e^{-\kappa} = 1$, where $\kappa = 1.67834699\dots$ and $\frac{\kappa}{1 - 2e^{-\kappa}} = \kappa + 1 = 2.67834699\dots$. Part (2) follows identically to Corollary 4.2 by restricting $\|\cdot\|^2$ to $\mathbb{Z}^d \cap \Pi$. $\square$

### Corollary 7.2 (Sharpened Uniform-in-$D_K$ Bounded-Exponent Constant — Beating $1$ for Squarefree $N$)

For every integer $E \ge 1$, every $C > 0$, and every $\varepsilon > 0$, there exists $R_0(E, C, \varepsilon)$ (**independent of $D, f, h(D), d, \Pi$**) such that for every primitive positive-definite binary quadratic form $Q$ of any discriminant $D < 0$ and every $R \ge R_0(E, C, \varepsilon)$ with $\max_p v_p(R^2) \le E$,
$$M(\Lambda_Q; C, R) \le \left(c_E^{\mathrm{unif}} + \varepsilon\right)\frac{\log R}{\log\log R}, \qquad c_E^{\mathrm{unif}} := \frac{(E+1)(\kappa+1)}{2\kappa + E + 2}.$$
In particular:
- For **squarefree $N$ ($E = 1$):** $c_1^{\mathrm{unif}} = \frac{2(\kappa+1)}{2\kappa+3} = \mathbf{0.842685\dots} < 1$ uniformly over **all** $D < 0$ (strictly beating $c_1 = 1$ from Corollary 6.1(2) and approaching fixed-$K$'s $2/3$)!
- As $E \to \infty$: $c_E^{\mathrm{unif}} \to \kappa + 1 = 2.678347\dots$, recovering Theorem 7 smoothly.

*Proof.* Set $Y := M/(E+1)$ ($\log Y = \log M - O_E(1)$), $S_+(Y) := \sum_{3 \le p \le Y, \chi(p)=+1}\frac{\log p}{p}$, $S_-(Y) := \sum_{3 \le p \le Y, \chi(p)=-1}\frac{\log p}{p}$, $S_{\mathrm{ram}}(Y) := \sum_{3 \le p \le Y, p \mid D_K}\frac{\log p}{p}$, and $\log D_{\mathrm{odd}} := \sum_{p \ge 3, p \mid D_K}\log p$. Retaining the split ($3 \le p \le Y$), inert ($3 \le p \le Y$), and odd ramified terms of Theorem 6 gives $F_K(M; N') \ge \frac{M^2}{4}(1 - \frac{2}{M}) T_E - O_E(M^2)$, where
$$T_E := \frac{2}{E+1} S_+(Y) + 2 S_-(Y) + S_{\mathrm{ram}}(Y) + \frac{1}{2}\log D_{\mathrm{odd}}.$$
Since $S_{\mathrm{all}}(Y) := S_+(Y) + S_-(Y) + S_{\mathrm{ram}}(Y) = \log Y + O(1)$, we rewrite
$$T_E = \frac{2}{E+1} S_{\mathrm{all}}(Y) + \frac{2E}{E+1} S_-(Y) + \frac{E-1}{E+1} S_{\mathrm{ram}}(Y) + \frac{1}{2}\log D_{\mathrm{odd}}.$$
Because every odd ramified prime satisfies $p \ge 3$, we have $S_{\mathrm{ram}}(Y) \le \frac{1}{3}\log D_{\mathrm{odd}}$, so
$$\frac{1}{2}\log D_{\mathrm{odd}} - \frac{E}{2(E+1)}\log D_{\mathrm{odd}} = \frac{1}{2(E+1)}\log D_{\mathrm{odd}} \ge \frac{1}{E+1} S_{\mathrm{ram}}(Y).$$
Therefore, applying (9.2) at cutoff $Y$ (multiplied by $\frac{E}{E+1}$) yields
$$T_E \ge \frac{2}{E+1} S_{\mathrm{all}}(Y) + \frac{E}{E+1}\!\left(2 S_-(Y) + S_{\mathrm{ram}}(Y) + \frac{1}{2}\log D_{\mathrm{odd}}\right) \ge \left(\frac{2}{E+1} + \frac{E}{(E+1)(\kappa+1)} - o(1)\right)\log M.$$
Since $\frac{2}{E+1} + \frac{E}{(E+1)(\kappa+1)} = \frac{2\kappa + E + 2}{(E+1)(\kappa+1)}$, comparing $\frac{M^2}{4}(1 - \frac{2}{M})T_E - O_E(M^2)$ with $\frac{M}{4}\log R + \binom{M}{2}\log C$ completes the proof. $\square$
