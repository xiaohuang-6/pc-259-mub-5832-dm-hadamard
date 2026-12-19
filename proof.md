# Eleven Mutually Unbiased Bases in Dimension $5832$ and a General Hadamard–Difference-Matrix Construction (PC-259)

## Status and Scope

This note gives a **partial result** for **PC-259** (determining the maximum number $M(d)$ of mutually unbiased bases in $\mathbb{C}^d$ for non-prime-power dimensions $d$). Following the notation of Cárdenes Wuttig and Tindall (`arXiv:2609.40311v1`), we write $N(d)$ interchangeably with $M(d)$ for this maximum, and for any integer $n \ge 2$ with prime-power factorization $n = \prod_{i=1}^s p_i^{a_i}$ we define
$$\lambda(n) := \min_{1 \le i \le s} p_i^{a_i}, \qquad T(n) := \lambda(n) + 1.$$
By tensoring complete sets of mutually unbiased bases (MUBs) in prime-power dimensions, $N(d) \ge T(d)$ for all $d \ge 2$. The exact values of $M(d)$ for non-prime-power $d \ge 10$ remain open.

Our contributions are:

1. **Theorem 1 (General Abelian Hadamard–Difference-Matrix MUB Construction).** Let $A$ be any finite abelian group of even order $h = 2g$, let $H$ be any real Hadamard matrix of order $h$, and let $D$ be an $(A, k; 1)$-difference matrix (a $k \times h$ array with entries in $A$ such that for every pair of distinct rows, the entrywise differences hit every element of $A$ exactly once). Then there exist **$k + 1$ mutually unbiased bases in dimension $d = h^2 / 2$**, i.e.,
   $$N\!\left(\frac{h^2}{2}\right) \ge k + 1.$$
   No elementary-abelian hypothesis on the Sylow $2$-subgroup of $A$ is required: splitting off any cyclic direct summand $\mathbb{Z}_{2^r}$ ($r \ge 1$) of $A$ and lifting the $\mathbb{Z}_{2^r}$-coordinate to $2^{r+1}$-st roots of unity ensures the required $\pm\mathrm{i}$ phase orthogonality. When $A \cong \mathbb{Z}_2^2 \times \mathbb{Z}_3^2$ ($h = 36$, $r = 1$, $k = 9$), this specializes to the $10$-MUB construction in $d = 648$ of `arXiv:2609.40311v1` (Sec. II.2.1 and App. I.4, Table S1).

2. **Theorem 2 (Exact Lower Bound $N(5832) \ge 11$).** Combining Theorem 1 with Paley's Type I real Hadamard matrix $H_{108}$ ($q = 107$, prime, $107 \equiv 3 \pmod 4$) and the explicit $(108, 10; 1)$-difference matrix over $\mathrm{GF}(4)^+ \times \mathrm{GF}(27)^+ \cong \mathbb{Z}_2^2 \times \mathbb{Z}_3^3$ constructed by Abel, Janiszczak, and Staszewski (`arXiv:2412.00480v1`, *Des. Codes Cryptogr.* **93**(9), 3565–3573, 2025, `doi:10.1007/s10623-025-01629-5`), we obtain an exact family of **$11$ mutually unbiased bases in dimension $d = 5832 = 2^3 \cdot 3^6 = 8 \cdot 3^6$**:
   $$M(5832) = N(5832) \ge 11.$$
   This strictly improves the tensor-product bound $T(5832) = 9$ by $+2$ and strictly improves the bound $N(8 \cdot 3^n) \ge 10$ ($n = 4$ or $n \ge 6$) of `arXiv:2609.40311v1` (Eq. (16)) by $+1$.

3. **Corollary 2.1 (Infinite Families).** For every integer $m \ge 1$ such that either $m = 1$ or $\lambda(m) \ge 11$,
   $$M(5832 m) \ge 11.$$
   In particular, for every $n \in \{6\} \cup \{9, 10, 11, \dots\}$,
   $$M(8 \cdot 3^n) \ge 11 = T(8 \cdot 3^n) + 2,$$
   strictly improving the $N(8 \cdot 3^n) \ge 10$ bound of `arXiv:2609.40311v1` on $n = 6$ and all $n \ge 9$. (Explicitly, $n = 7, 8$ are *not* raised to $11$ by this tensor product, and cofactors $m$ divisible by certain prime powers $q \equiv 7 \pmod 8$ can already admit larger bounds via Paley's $q(q+1)$ construction; see Section 4.)

4. **Proposition 3 (Non-Extendibility Diagnostic for the AJS $(108, 10; 1)$-DM).** Within the $\langle V, W \rangle$-orbit ansatz $F = [F_1 \mid F_2 \mid F_3]$ with $w_{11} = x v_{11}$, no $11$-th row extends the AJS $(108, 10; 1)$-DM to a $(108, 11; 1)$-DM (exhaustively checked across both valid $\mathrm{GF}(4)$ projections and all $17$ remaining $v_{11} \in \mathrm{GF}(27)$).

All claims are verified by the self-contained script `verify.py` (using exact integer arithmetic, exact cyclotomic arithmetic in $\mathbb{Z}[\mathrm{i}, \omega]$, $\mathbb{Z}[\zeta_8]$, and $\mathbb{Z}[\zeta_{16}]$, and independent 256-bit `flint.acb` ball arithmetic), with the AJS base array stored in `dm_108_10_1.json` (SHA-256 `537606a65189464e7a3f0d8ad0aaa7241302983f108873a59fa7878665897447`).

---

## 1. Theorem 1: General Abelian Hadamard–Difference-Matrix Construction

### Definition
Let $(A, +)$ be a finite abelian group of order $h$. An **$(A, k; 1)$-difference matrix** is a $k \times h$ matrix $D = (D_{a, c})$ ($a \in \{1, \dots, k\}$, $c \in \{0, \dots, h-1\}$) with entries in $A$ such that for every ordered pair of distinct rows $(a, b)$ ($a \neq b$), the map
$$c \longmapsto D_{b, c} - D_{a, c}$$
is a bijection from $\{0, \dots, h-1\}$ onto $A$.

### Statement
**Theorem 1.** *Let $A$ be a finite abelian group of even order $h = 2g$, let $H = (H_{c, j}) \in \{\pm 1\}^{h \times h}$ be a real Hadamard matrix ($H H^\top = h I_h$), and let $D$ be an $(A, k; 1)$-difference matrix. Then there exists a set of $k + 1$ mutually unbiased bases in $\mathbb{C}^{h^2 / 2}$ (i.e., $N(h^2/2) \ge k + 1$).*

### Proof
Since $|A| = h = 2g$ is even, the Sylow $2$-subgroup of $A$ is nontrivial. By the structure theorem for finite abelian groups, $A$ admits a direct-product decomposition
$$A \cong \mathbb{Z}_{2^r} \times K$$
for some integer $r \ge 1$ and finite abelian group $K \cong \bigoplus_{s=1}^m \mathbb{Z}_{n_s}$ (with empty sum if $K$ is trivial, in which case $g = 2^{r-1}$). Identify $A$ with $\mathbb{Z}_{2^r} \times K$ and write each entry of $D$ as $D_{a, c} = (e_{a, c}, x_{a, c})$ where $e_{a, c} \in \{0, 1, \dots, 2^r - 1\}$ is the canonical integer representative of the $\mathbb{Z}_{2^r}$-coordinate and $x_{a, c} \in K$.

Define the quotient group of order $g = 2^{r-1} |K| = h/2$ by
$$G := \mathbb{Z}_{2^{r-1}} \times K,$$
and let $\pi : A \to G$ be the canonical surjective group homomorphism
$$\pi(e, x) := (e \bmod 2^{r-1},\; x).$$
(When $r = 1$, $\mathbb{Z}_{2^0} = \mathbb{Z}_1 = \{0\}$ is trivial, so $G \cong K$ and $\pi(e, x) = x$.) The kernel of $\pi$ is $\ker(\pi) = \{(0, 0), (2^{r-1}, 0)\} \cong \mathbb{Z}_2$, so every element $\gamma = (\gamma_0, \gamma_K) \in G$ (with $\gamma_0 \in \{0, \dots, 2^{r-1}-1\}$) has preimage of size exactly $2$:
$$\pi^{-1}(\gamma) = \bigl\{(\gamma_0, \gamma_K),\; (\gamma_0 + 2^{r-1}, \gamma_K)\bigr\}.$$

Equip $G$ with its symmetric character pairing: for $\alpha = (\alpha_0, \alpha_1, \dots, \alpha_m)$ and $y = (y_0, y_1, \dots, y_m)$ in $G$, set
$$\chi_\alpha(y) := \exp\!\left(\frac{2\pi\mathrm{i}\,\alpha_0 y_0}{2^{r-1}}\right) \prod_{s=1}^m \exp\!\left(\frac{2\pi\mathrm{i}\,\alpha_s y_s}{n_s}\right).$$
(If $r = 1$, the first factor is identically $1$; if $m = 0$, the product is identically $1$.) Then $|\chi_\alpha(y)| = 1$, $\chi_{\alpha + \beta}(y) = \chi_\alpha(y)\chi_\beta(y)$, $\overline{\chi_\alpha(y)} = \chi_{-\alpha}(y)$, and character orthogonality yields
$$\sum_{y \in G} \chi_\gamma(y) = g\,\delta_{\gamma, 0} \qquad (\gamma \in G).$$
Consequently, the $g \times g$ matrix $F_G$ with entries $(F_G)_{y, \alpha} := g^{-1/2} \chi_\alpha(y)$ is unitary.

Set $d := h g = h^2 / 2$, and define the $d \times d$ unitary matrix
$$U_d := \frac{H}{\sqrt{h}} \otimes F_G,$$
with rows indexed by $(c, y) \in \{0, \dots, h-1\} \times G$ and columns indexed by $(j, \alpha) \in \{0, \dots, h-1\} \times G$. Note that $H H^\top = h I_h$ implies $H^\top H = h I_h$ since $H$ is a finite square matrix, and $H$ is real, so $H/\sqrt{h}$ is unitary; hence $U_d$ is unitary.

Let $\zeta := \exp\!\bigl(2\pi\mathrm{i} / 2^{r+1}\bigr)$. For each $a \in \{1, \dots, k\}$, define the phase vector $\mathbf{w}_a \in \mathbb{C}^d$ by
$$(\mathbf{w}_a)_{(c, y)} := \zeta^{e_{a, c}} \, \chi_{\pi(D_{a, c})}(y),$$
and set $A_a := \operatorname{diag}(\mathbf{w}_a) U_d$, together with $A_0 := I_d$. We verify all MUB conditions for $\{A_0, A_1, \dots, A_k\}$:

1. **Orthonormal bases.** Every entry of $\mathbf{w}_a$ has unit modulus, so $\operatorname{diag}(\mathbf{w}_a)$ is unitary, and therefore $A_a$ is unitary for all $a \in \{0, 1, \dots, k\}$.

2. **Unbiasedness with $A_0 = I_d$.** For every $a \in \{1, \dots, k\}$ and all indices $(c, y), (j, \alpha)$,
   $$\bigl|(A_0^\dagger A_a)_{(c, y), (j, \alpha)}\bigr|^2 = \bigl|(\mathbf{w}_a)_{(c, y)}\bigr|^2 \cdot \frac{|H_{c, j}|^2}{h} \cdot \frac{|\chi_\alpha(y)|^2}{g} = 1 \cdot \frac{1}{h} \cdot \frac{1}{g} = \frac{1}{d}.$$

3. **Pairwise unbiasedness among $A_1, \dots, A_k$.** Fix $1 \le a < b \le k$ and any $(j, \alpha), (j', \alpha') \in \{0, \dots, h-1\} \times G$. Using $\overline{\zeta^{e_{a, c}}}\,\zeta^{e_{b, c}} = \zeta^{e_{b, c} - e_{a, c}}$ (with the integer difference $e_{b, c} - e_{a, c} \in \mathbb{Z}$), $H_{c, j} \in \mathbb{R}$, and the fact that $\pi$ is a group homomorphism,
   $$\begin{aligned}
   (A_a^\dagger A_b)_{(j, \alpha), (j', \alpha')}
   &= \frac{1}{h g} \sum_{c=0}^{h-1} H_{c, j} H_{c, j'} \,\zeta^{e_{b, c} - e_{a, c}} \sum_{y \in G} \overline{\chi_{\pi(D_{a, c}) + \alpha}(y)}\,\chi_{\pi(D_{b, c}) + \alpha'}(y) \\
   &= \frac{1}{h g} \sum_{c=0}^{h-1} H_{c, j} H_{c, j'} \,\zeta^{e_{b, c} - e_{a, c}} \sum_{y \in G} \chi_{\pi(D_{b, c} - D_{a, c}) + \alpha' - \alpha}(y).
   \end{aligned}$$
   By character orthogonality, the inner sum equals $g$ if $\pi(D_{b, c} - D_{a, c}) = \gamma$, where $\gamma := \alpha - \alpha' \in G$, and $0$ otherwise. Thus
   $$(A_a^\dagger A_b)_{(j, \alpha), (j', \alpha')} = \frac{1}{h} \sum_{\substack{c \in \{0, \dots, h-1\} \\ \pi(D_{b, c} - D_{a, c}) = \gamma}} H_{c, j} H_{c, j'} \,\zeta^{e_{b, c} - e_{a, c}}.$$
   Because $D$ is an $(A, k; 1)$-difference matrix, $D_{b, c} - D_{a, c}$ takes each value in $A$ exactly once as $c$ ranges over $\{0, \dots, h-1\}$. Writing $\gamma = (\gamma_0, \gamma_K)$, there are therefore **exactly two** columns $c_0, c_1 \in \{0, \dots, h-1\}$ with $\pi(D_{b, c_t} - D_{a, c_t}) = \gamma$, indexed so that
   $$D_{b, c_0} - D_{a, c_0} = (\gamma_0, \gamma_K), \qquad D_{b, c_1} - D_{a, c_1} = (\gamma_0 + 2^{r-1}, \gamma_K).$$
   Let $\Delta_t := e_{b, c_t} - e_{a, c_t} \in \mathbb{Z}$ for $t \in \{0, 1\}$. Then $\Delta_0 \equiv \gamma_0 \pmod{2^r}$ and $\Delta_1 \equiv \gamma_0 + 2^{r-1} \pmod{2^r}$, so $\Delta_1 - \Delta_0 \equiv 2^{r-1} \pmod{2^r}$. Hence there exists an integer $q \in \mathbb{Z}$ such that
   $$\Delta_1 - \Delta_0 = 2^{r-1}(2q + 1).$$
   Consequently,
   $$\zeta^{\Delta_1} = \zeta^{\Delta_0} \exp\!\left(\frac{2\pi\mathrm{i}\cdot 2^{r-1}(2q + 1)}{2^{r+1}}\right) = \zeta^{\Delta_0} \exp\!\left(\frac{\mathrm{i}\pi(2q + 1)}{2}\right) = (-1)^q \mathrm{i}\,\zeta^{\Delta_0}.$$
   Substituting this back gives
   $$(A_a^\dagger A_b)_{(j, \alpha), (j', \alpha')} = \frac{\zeta^{\Delta_0}}{h} \Bigl(H_{c_0, j} H_{c_0, j'} + \mathrm{i}\,(-1)^q H_{c_1, j} H_{c_1, j'}\Bigr).$$
   Since $|\zeta^{\Delta_0}| = 1$ and both $s_0 := H_{c_0, j} H_{c_0, j'}$ and $s_1 := (-1)^q H_{c_1, j} H_{c_1, j'}$ lie in $\{\pm 1\} \subset \mathbb{R}$,
   $$\bigl|(A_a^\dagger A_b)_{(j, \alpha), (j', \alpha')}\bigr|^2 = \frac{s_0^2 + s_1^2}{h^2} = \frac{2}{h^2} = \frac{1}{h^2 / 2} = \frac{1}{d}.$$

Thus $\{I_d, A_1, \dots, A_k\}$ is a set of $k + 1$ mutually unbiased bases in $\mathbb{C}^{h^2 / 2}$. $\square$

### Remarks on Theorem 1
- **Special case $r = 1$.** Here $\zeta = \mathrm{i}$, $G = K$, and for $e_{a, c}, e_{b, c} \in \{0, 1\}$, we have $\overline{\mathrm{i}^{e_{a, c}}}\,\mathrm{i}^{e_{b, c}} = \mathrm{i}^{e_{b, c} - e_{a, c}}$, which equals $+1$ when $e_{b, c} = e_{a, c}$ (so $\Delta_0 = 0$) and $(-1)^{e_{a, c}}\mathrm{i}$ when $e_{b, c} \neq e_{a, c}$ (so $\Delta_1 = 1 - 2e_{a, c} = (-1)^{e_{a, c}}$ and $q = -e_{a, c}$). Note the exact sign $(-1)^{e_{a, c}}$ matters if one reduces exponents: one must use integer differences $e_{b, c} - e_{a, c}$, not $(e_{b, c} - e_{a, c}) \bmod 2$ in the exponent of $\mathrm{i}$.
- **Boundary and $r \ge 2$ checks.** For $h = 2$, $A = \mathbb{Z}_2$ ($r = 1$, $K = \{0\}$, $g = 1$), $H_2 = \bigl(\begin{smallmatrix} 1 & 1 \\ 1 & -1 \end{smallmatrix}\bigr)$, and $D = \bigl(\begin{smallmatrix} 0 & 0 \\ 0 & 1 \end{smallmatrix}\bigr)$ ($k = 2$), Theorem 1 gives $3$ MUBs in $\mathbb{C}^2$ (complete qubit set). For $r = 2$, `verify.py` verifies exact $\mathbb{Z}[\zeta_8]$ unbiasedness of $4$ MUBs in $\mathbb{C}^{32}$ from $A = \mathbb{Z}_4 \times \mathbb{Z}_2$ ($h = 8$, $k = 3$, Sylvester $H_8$); for $r = 3$, `verify.py` verifies exact $\mathbb{Z}[\zeta_{16}]$ unbiasedness of $3$ MUBs in $\mathbb{C}^{32}$ from $A = \mathbb{Z}_8$ ($h = 8$, $k = 2$, Sylvester $H_8$). (Since $32 = 2^5$ is a prime power, those two checks illustrate the non-elementary $r \ge 2$ mechanism rather than improving bounds.)
- **Relation to Wocjan–Beth (2005) and `arXiv:2609.40311v1`.** An $(A, k; 1)$-difference matrix develops into an orthogonal array $\mathrm{OA}(h^2, k + 1, h)$ (setting row $k+1$ equal to the column index $c$ and rows $1, \dots, k$ equal to $D_{a, c} + u$ as $(u, c)$ ranges over $A \times \{0, \dots, h-1\}$), which is equivalent to $k - 1$ mutually orthogonal Latin squares (MOLS) of order $h$. By Wocjan and Beth (2005) (cited as Ref. [30] in `arXiv:2609.40311v1`), $w$ MOLS of order $h$ yield $w + 2$ MUBs in $\mathbb{C}^{h^2}$, giving $k + 1$ MUBs in $\mathbb{C}^{h^2}$. Whenever $H$ is a real Hadamard matrix of even order $h$ and $A$ is abelian, Theorem 1 produces the *same* count $k + 1$ in **half the dimension**, $\mathbb{C}^{h^2 / 2}$. In particular, for $h = 36$, $A = \mathbb{Z}_2^2 \times \mathbb{Z}_3^2$, and the $(36, 9; 1)$-difference matrix of Abel, Colbourn, and Wojtas (2004) (Table S1 of `arXiv:2609.40311v1`), Theorem 1 reproduces the $10$ MUBs in $d = 648 = 36^2 / 2$ of `arXiv:2609.40311v1` (using $\overline{F_3}^{\otimes 2}$ is equivalent to replacing $\chi_\alpha$ by $\overline{\chi_\alpha}$ on $\mathbb{Z}_3^2$).

*(Note: A real Hadamard matrix of order $h$ exists only for $h \in \{1, 2\}$ or $4 \mid h$. Writing $h = 2^a m$ with $m$ odd and $a \ge 2$ gives $d = h^2/2 = 2^{2a-1} m^2$, whose tensor-product bound is $T(d) = \min(2^{2a-1}, m^2) + 1$. Thus $a = 2$ yields $T(8m^2) = 9$ for all odd $m \ge 3$, making $h = 4m$ the most favorable regime for exceeding $T(d)$.)*

---

## 2. Theorem 2: Eleven Mutually Unbiased Bases in Dimension $5832$

**Theorem 2.** *$M(5832) = N(5832) \ge 11$.*

### Proof
Apply Theorem 1 with $h = 108$, $g = 54$, $d = 108 \cdot 54 = 108^2 / 2 = 5832 = 2^3 \cdot 3^6$, and $k = 10$:

1. **Finite abelian group.** Take $A = \mathrm{GF}(4)^+ \times \mathrm{GF}(27)^+$, where $\mathrm{GF}(4) = \mathbb{F}_2[z]/(z^2 - z - 1)$ (elements $(e_1, e_2) \in \mathbb{Z}_2^2$ representing $e_1 + e_2 z$) and $\mathrm{GF}(27) = \mathbb{F}_3[x]/(x^3 - x - 2)$ (elements $(t_1, t_2, t_3) \in \mathbb{Z}_3^3$ representing $t_1 + t_2 x + t_3 x^2$). The polynomial $x^3 - x - 2$ has no roots in $\mathbb{F}_3$ ($-2, -2, 4 \equiv 1 \pmod 3$, all nonzero), so it is irreducible of degree $3$ over $\mathbb{F}_3$, and $x$ is a primitive element of order $26$ in $\mathrm{GF}(27)^\times$. Thus $A \cong \mathbb{Z}_2 \times K$ with $r = 1$ and $G = K = \mathbb{Z}_2 \times \mathbb{Z}_3^3$ of order $g = 54$.

2. **Explicit $(108, 10; 1)$-difference matrix.** Take the $10 \times 12$ base array $F = [F_1 \mid F_2 \mid F_3]$ and vectors $V, W$ over $\mathrm{GF}(4)^+ \times \mathrm{GF}(27)^+$ from Abel, Janiszczak, and Staszewski (`arXiv:2412.00480v1`, Sec. 2, Theorem 3; published in *Des. Codes Cryptogr.* **93**(9), 3565–3573, 2025, `doi:10.1007/s10623-025-01629-5`), where
   $$v = (0, 1, x, x^2, x^3, x^4, x^5, x^9, x^{25}, x^{20}), \qquad w = x\,v,$$
   $V_a = (0, v_a)$, $W_a = (0, w_a)$ ($a = 1, \dots, 10$), and the $108$ columns of $D$ are formed by adding $a' V + b' W$ ($a', b' \in \mathbb{Z}_3$) to each of the $12$ columns of $F$. The exact data are recorded in `dm_108_10_1.json` (SHA-256 `537606a65189464e7a3f0d8ad0aaa7241302983f108873a59fa7878665897447`). As verified in `verify.py`, for every one of the $\binom{10}{2} = 45$ pairs of distinct rows, the $108$ entrywise differences in $\mathbb{Z}_2^2 \times \mathbb{Z}_3^3$ are all distinct (i.e., $0$ bad pairs out of $45$).

3. **Real Hadamard matrix $H_{108}$.** Since $q = 107$ is prime and $107 \equiv 3 \pmod 4$, Paley's Type I construction gives a real Hadamard matrix $H_{108} \in \{\pm 1\}^{108 \times 108}$ defined by
   $$H_{108} = \begin{pmatrix} 1 & \mathbf{1}^\top \\ \mathbf{1} & Q - I_{107} \end{pmatrix}, \qquad Q_{i, j} := \begin{cases} 0, & i = j, \\ \left(\frac{j - i}{107}\right), & i \neq j, \end{cases}$$
   for $i, j \in \{0, \dots, 106\}$, where $\bigl(\frac{\cdot}{107}\bigr)$ is the Legendre symbol. Because $\bigl(\frac{-1}{107}\bigr) = -1$, we have $Q^\top = -Q$ and $Q Q^\top = 107 I_{107} - J_{107}$, so $H_{108} H_{108}^\top = H_{108}^\top H_{108} = 108 I_{108}$. This identity is also verified directly over exact integers in `verify.py`.

4. **Conclusion.** Theorem 1 applied to $(A, D, H_{108})$ with $U_{5832} = (H_{108}/\sqrt{108}) \otimes F_2 \otimes F_3^{\otimes 3}$ and
   $$(\mathbf{w}_a)_{(c, y_0, y_1, y_2, y_3)} = \mathrm{i}^{e_1(a, c)} \, (-1)^{e_2(a, c) y_0} \, \omega^{t_1(a, c) y_1 + t_2(a, c) y_2 + t_3(a, c) y_3}$$
   ($\omega = \mathrm{e}^{2\pi\mathrm{i}/3}$, $a = 1, \dots, 10$) produces $11$ exact mutually unbiased bases $\{I_{5832}, A_1, \dots, A_{10}\}$ in $\mathbb{C}^{5832}$. $\square$

### Independent Machine Verification (`verify.py`)
In addition to the algebraic proof of Theorem 1 and the exact checks of $D$ and $H_{108}$, `verify.py` performs:
- Exact $\mathbb{Z}[\mathrm{i}, \omega]$ verification of $F_G^\dagger F_G = 54 I_{54}$ (all $2916$ entries).
- Exhaustive exact integer check of the reduced Theorem 1 formula across all $45$ pairs $(a, b)$, all $54$ group elements $\gamma \in G$, and all $108^2 = 11{,}664$ pairs $(j, j')$ ($28{,}343{,}520$ exact integer checks, certifying all $45 \times 5832^2 = 1{,}530{,}550{,}080$ cross-basis overlaps).
- Direct full $5832$-term inner-product evaluation (without using the Theorem 1 reduction) on deterministic sample basis vectors (one primary and one secondary vector per basis, checking unitarity, unbiasedness to $I_{5832}$, intra-basis orthogonality, and all $45$ cross-basis pairs) both in exact $\mathbb{Z}[\mathrm{i}, \omega]$ (zero error) and independently in $256$-bit `flint.acb` complex ball arithmetic (every squared-modulus ball strictly contains $1/5832$ with certified maximum ball radius $\le 1.638690 \times 10^{-77}$, formatted with `Decimal` `ROUND_CEILING`).
- Four mutation self-tests confirming that perturbing $D$, $H_{108}$, a basis-vector phase, or an $e_1$-parity bit is caught by the verifier.

---

## 3. Corollary 2.1: Infinite Families

**Corollary 2.1.**
1. *For every integer $m \ge 1$ such that either $m = 1$ or $\lambda(m) \ge 11$, we have*
   $$M(5832 m) \ge 11.$$
2. *In particular, for every $n \in \{6\} \cup \{n \in \mathbb{Z} : n \ge 9\}$,*
   $$M(8 \cdot 3^n) \ge 11 = T(8 \cdot 3^n) + 2.$$
3. *More generally, for every integer $m = 3^r m'$ with $r \in \{0\} \cup \{3, 4, 5, \dots\}$, $\gcd(m', 6) = 1$, and either $m' = 1$ or $\lambda(m') \ge 11$, we have $T(5832 m) = 9$ and $M(5832 m) \ge 11 = T(5832 m) + 2$.*

### Proof
If $m = 1$, (1) is Theorem 2. If $m \ge 2$ and $\lambda(m) \ge 11$, then every prime-power factor $p_i^{a_i}$ of $m$ satisfies $p_i^{a_i} \ge 11$, so tensoring complete sets of $p_i^{a_i} + 1 \ge 12$ MUBs gives $N(m) \ge \lambda(m) + 1 \ge 12 > 11$. Tensoring the $11$ MUBs in $\mathbb{C}^{5832}$ with $11$ MUBs in $\mathbb{C}^m$ yields $N(5832 m) \ge \min(11, N(m)) = 11$.

For (2), take $m = 3^{n-6}$: when $n = 6$, $m = 1$; when $n \ge 9$, $m = 3^{n-6}$ is a prime power with $\lambda(m) = 3^{n-6} \ge 27 \ge 11$. Moreover, $3^n \ge 729 > 8$, so $T(8 \cdot 3^n) = \min(2^3, 3^n) + 1 = 9$.

For (3), $5832 m = 2^3 \cdot 3^{6+r} \cdot m'$ has smallest prime-power factor $\min(8, 3^{6+r}, \lambda(m')) = 8$ (interpreting $\lambda(1) = \infty$), so $T(5832 m) = 9$, and either $m = 1$ (if $r = 0, m' = 1$) or $\lambda(m) = \min(3^r, \lambda(m')) \ge 11$ (if $r \ge 3$ or $m' > 1$), so (1) gives $M(5832 m) \ge 11$. $\square$

---

## 4. Comparison with Prior Bounds and Explicit Caveats

### Dimension $d = 5832 = 2^3 \cdot 3^6$
- **Prime-power bound:** $5832$ is not a prime power.
- **Tensor-product bound:** $T(5832) = \min(8, 729) + 1 = 9$. Our bound improves this by $+2$.
- **Wocjan–Beth square construction (2005):** $76^2 = 5776 < 5832 < 5929 = 77^2$, so $5832$ is not a square.
- **Hadamard-to-MUB construction (`arXiv:2609.40311v1`, Sec. II.2):** $75 \cdot 76 = 5700 < 5832 < 5852 = 76 \cdot 77$, so $5832$ is not of the form $h(h-1)$.
- **Phased Fourier / tensor extensions (`arXiv:2609.40311v1`, Eq. (16)):** yields $N(8 \cdot 3^n) \ge 10$ for $n = 4$ and $n \ge 6$ (via $N(648) \ge 10$ tensored with $9$ for $n = 6$). Our bound improves this to $11$ (+1).
- **All $13$ nontrivial factorizations $5832 = d_1 d_2$ ($1 < d_1 \le d_2$):**

| $d_1$ | $d_2$ | Known lower bounds $(d_1, d_2)$ | $\min$ | Source / note |
|---:|---:|---|---:|---|
| 2 | 2916 | $(3, 10)$ | 3 | $N(2) = 3$; $N(54^2) \ge 8 + 2 = 10$ via AJS 2025 + Wocjan–Beth |
| 3 | 1944 | $(4, 9)$ | 4 | $N(3) = 4$; $T(1944) = 9$ |
| 4 | 1458 | $(5, 3)$ | 3 | $N(4) = 5$; $T(1458) = 3$ |
| 6 | 972 | $(3, 7)$ | 3 | $N(6) = 3$; $N(4 \cdot 3^5) \ge 7$ (`arXiv:2609.40311v1`) |
| 8 | 729 | $(9, 730)$ | 9 | Prime powers: $T(5832) = 9$ |
| 9 | 648 | $(10, 10)$ | 10 | $N(9) = 10$; $N(648) \ge 10$ (`arXiv:2609.40311v1`) |
| 12 | 486 | $(5, 3)$ | 3 | $N(12) \ge 5$ (`arXiv:2609.40311v1`); $T(486) = 3$ |
| 18 | 324 | $(3, 7)$ | 3 | $T(18) = 3$; $N(324) \ge 7$ (`arXiv:2609.40311v1`) |
| 24 | 243 | $(4, 244)$ | 4 | $T(24) = 4$; $N(243) = 244$ |
| 27 | 216 | $(28, 9)$ | 9 | $N(27) = 28$; $T(216) = 9$ |
| 36 | 162 | $(7, 3)$ | 3 | $N(36) \ge 7$ (`arXiv:2609.40311v1`); $T(162) = 3$ |
| 54 | 108 | $(3, 7)$ | 3 | $T(54) = 3$; $N(108) \ge 7$ (`arXiv:2609.40311v1`) |
| 72 | 81 | $(9, 82)$ | 9 | $T(72) = 9$; $N(81) = 82$ |

In addition, for every $d_1 \in \{2, 3, 4, 6, 8, 9\}$ the universal upper bound $N(d_1) \le d_1 + 1 \le 10$ already prevents any tensor factorization from reaching $11$. For $d_1 \in \{12, 18, 24, 27, 36, 54, 72\}$, the limiting factor in each pair (namely $d_2 \in \{486, 324, 216, 162, 108\}$ or $d_1 \in \{12, 18, 24, 36, 54, 72\}$, since $243 = 3^5$ and $81 = 3^4$ are prime powers paired with $d_1 = 24, 72$) has no known construction reaching $11$. (In particular, $216 = 2^3 \cdot 3^3$ is neither a square nor of the form $h(h-1)$ nor of the form $h^2/2$; $72 = 2^3 \cdot 3^2 = 9 \cdot 8 = 12^2/2$ admits no real Hadamard matrix of order $9$, and reaching $11$ from $H_{12}$ via Theorem 1 would require a $(12, 10; 1)$-difference matrix, implying $9$ MOLS of order $12$ whereas only $5$ are known.)

### Family $d = 8 \cdot 3^n$ ($n \in \{6\} \cup \{9, 10, \dots\}$)
- **Not a square:** the $2$-adic valuation $v_2(8 \cdot 3^n) = 3$ is odd.
- **Not of the form $h(h-1)$:** for $n \ge 3$, $\gcd(h, h-1) = 1$ forces $\{h, h-1\} \in \{\{8 \cdot 3^n, 1\}, \{3^n, 8\}\}$, both impossible since $3^n \ge 27$.
- **No Paley $q(q+1)$ tensor improvement:** if $q \equiv 3 \pmod 4$ is a prime power dividing $8 \cdot 3^n$, then $q = 3^{2j+1}$ for some $j \ge 0$, so $q \equiv 3 \pmod 8$ and $q + 1 \equiv 4 \pmod 8$, i.e. $v_2(q + 1) = 2$. Hence the cofactor $d_2 = 8 \cdot 3^n / (q(q+1))$ has $v_2(d_2) = 1$ ($2^1 \parallel d_2$), giving only $T(d_2) = 3$.
- **No Wocjan–Beth square factor improvement:** any square factor $s^2 \mid 8 \cdot 3^n$ has $v_2(s) \in \{0, 1\}$. If $v_2(s) = 1$, then $v_2(8 \cdot 3^n / s^2) = 1$, leaving $T = 3$. If $v_2(s) = 0$, the cofactor is $8 \cdot 3^{n - 2b}$ (a smaller member of the same family).
- **Explicit gap caveat for $n = 7, 8$:** tensoring $N(5832) \ge 11$ with $m = 3$ or $m = 9$ yields only $\min(11, 4) = 4$ and $\min(11, 10) = 10$, respectively. Thus this tensor product leaves $n = 7$ and $n = 8$ at $N(8 \cdot 3^n) \ge 10$ via `arXiv:2609.40311v1` ($648 \cdot 27$ and $648 \cdot 81$).
- **Explicit cofactor caveat for Corollary 2.1(3):** although $M(5832 m) \ge 11$ holds unconditionally for every $m$ in Corollary 2.1(1), it does *not* beat `arXiv:2609.40311v1` for every such $m$. For example, when $m = 23$ (prime, $23 \equiv 7 \pmod 8$), we have $5832 \cdot 23 = 552 \cdot 243$ with $552 = 23 \cdot 24$ and $243 = 3^5$, so Paley's construction in `arXiv:2609.40311v1` gives $N(552) \ge 24$ and $N(243) = 244$, hence $M(5832 \cdot 23) \ge 24 > 11$.

---

## 5. Proposition 3: Non-Extendibility Diagnostic for the AJS $(108, 10; 1)$-DM

**Proposition 3.** *Let $F = [F_1 \mid F_2 \mid F_3]$ and $V, W$ ($w_r = x v_r$) be the $10 \times 12$ base array and shift vectors from `arXiv:2412.00480v1` generating $D$. There is no $11$-th row $f_{11} \in (\mathrm{GF}(4) \times \mathrm{GF}(27))^{12}$ and element $v_{11} \in \mathrm{GF}(27)$ (with $w_{11} = x v_{11}$) such that adding $a' V' + b' W'$ ($a', b' \in \mathbb{Z}_3$) to $[F^\top \mid f_{11}^\top]^\top$ produces a $(108, 11; 1)$-difference matrix.*

### Proof
Suppose such $(f_{11}, v_{11})$ existed. Adding a constant element of $\mathrm{GF}(4) \times \mathrm{GF}(27)$ to every entry of $f_{11}$ shifts all differences with rows $1, \dots, 10$ by that constant, preserving bijectivity; hence we may assume column $0$ of $f_{11}$ is $((0,0), (0,0,0))$.

1. If $v_{11} = v_r$ for some $r \in \{1, \dots, 10\}$, then $a'(v_{11} - v_r) + b'(w_{11} - w_r) = 0$ for all $a', b' \in \mathbb{Z}_3$, so the differences between rows $11$ and $r$ assume at most $12 < 108$ distinct values, contradiction. Thus $v_{11} \in \mathrm{GF}(27) \setminus \{v_1, \dots, v_{10}\}$ ($17$ candidates).
2. Projecting to $\mathrm{GF}(4)$ (which is unchanged by $a' V' + b' W'$), for each $r \in \{1, \dots, 10\}$ the $12$ differences in $\mathrm{GF}(4)$ between $f_{11}$ and row $r$ must hit each of the $4$ elements of $\mathrm{GF}(4)$ exactly $3$ times (since each $\mathrm{GF}(4)$ value has $27$ preimages in $\mathrm{GF}(4) \times \mathrm{GF}(27)$ and the $9$ shifts preserve the $\mathrm{GF}(4)$ coordinate). Exhaustive backtracking in `verify.py` (with no self-balance assumption on $f_{11}$) finds **exactly two** such length-$12$ $\mathrm{GF}(4)$ vectors starting with $0$:
   $$(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0) \quad \text{and} \quad (0, 1, 2, 3, 1, 2, 3, 2, 0, 0, 3, 1)$$
   (encoding $(e_1, e_2) \mapsto 2 e_1 + e_2$).
3. For each $r \in \{1, \dots, 10\}$, since $v_{11} - v_r \neq 0$, the $\mathbb{F}_3$-linear functional $L_r : \mathrm{GF}(27) \to \mathbb{F}_3$ mapping $u$ to the $x^2$-coefficient of $(v_{11} - v_r)^{-1} u$ is surjective with kernel $\mathrm{span}_{\mathbb{F}_3}\{v_{11} - v_r,\, x(v_{11} - v_r)\}$. Thus, for each fixed $r$ and each $g_4 \in \mathrm{GF}(4)$, the $3$ columns whose $\mathrm{GF}(4)$ difference with row $r$ equals $g_4$ must have distinct values of $L_r(f_{11, c}^{(27)} - F_{r, c}^{(27)}) \in \mathbb{F}_3$. Exhaustive forward-checking backtracking in `verify.py` finds **$0$ solutions** across all $2 \times 17 = 34$ pairs of (valid $\mathrm{GF}(4)$ row, candidate $v_{11}$). $\square$

*(This excludes only extensions inside the fixed $\langle V, W \rangle$-orbit ansatz with $w_{11} = x v_{11}$; it does not rule out $(108, 11; 1)$-difference matrices of other forms or $M(5832) \ge 12$.)*

---

## 6. References (Directly Opened)

1. R. J. R. Abel, I. Janiszczak, and R. Staszewski, *Improvements for lower bounds of mutually orthogonal Latin squares of sizes $54$, $96$ and $108$*, arXiv:2412.00480v1 (30 Nov 2024); published in *Designs, Codes and Cryptography* **93**(9), 3565–3573 (2025), `https://doi.org/10.1007/s10623-025-01629-5` (HTML of `arXiv:2412.00480v1` opened directly for the Abstract, Theorem 2, Theorem 3, and arrays $F_1, F_2, F_3, V, W$; bibliographic metadata verified via Crossref API).
2. M. Cárdenes Wuttig and J. Tindall, *More mutually unbiased bases*, arXiv:2609.40311v1 (30 Sep 2026) (HTML opened directly for Abstract, Secs. I–II, Eq. (16), App. I.4 Table S1, and references to Paley 1933, Abel–Colbourn–Wojtas 2004, and Wocjan–Beth 2005).
3. C. Li, C. Riera, and P. Stănică, *Compatible permutations by Schur-complement extensions and their applications to NOMA codebooks and MUBs*, arXiv:2611.40762v1 (30 Nov 2026) (abstract opened directly; concerns even dimensions $2^n$, distinct from non-prime-power dimensions).
4. Physics Commons entry `PC-000259` (`problem.json`), GitHub issue `#568` (challenge upholding the role of `arXiv:2611.06917`), and related issue `#4057` (`PC-6341`, bipartite tensor-product extendibility for $D = 12, 15, 20$).
5. Secondary citations referenced inside [2] (not individually opened): R. E. A. C. Paley (1933), *J. Math. Phys.* **12**, 311–320 (Ref. [23] of [2]); R. J. R. Abel, C. J. Colbourn, and M. Wojtas (2004), *J. Combin. Des.* **12**(2), 123–131 (Ref. [24] of [2]); P. Wocjan and T. Beth (2005), *Quantum Inf. Comput.* **5**, 93–101 (Ref. [30] of [2], and confirmed via arXiv abstract summary in search).
