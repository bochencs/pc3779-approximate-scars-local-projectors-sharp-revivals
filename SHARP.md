# Exact order of local return on arbitrary graphs

We determine the largest possible error at a marked site, up to uniform factors, for **every spatial leakage profile and every reference revival time**. The answer is a finite convex optimization on the graph. It includes the optimal exponents in [PROOF, §7](PROOF.md) and gives a simple obstruction above two dimensions. The stronger translation-invariant obstruction, with simultaneous failure at every site, is in [THRESHOLD](THRESHOLD.md).

## 1. Statement

Use a finite graph $G=(S,E)$ of degree at most $D$, a marked vertex $o$ and numbers $0\le e_i\le1$ for $i\in S$. Orient the edges arbitrarily, write $(\nabla f)_{ij}=f_i-f_j$ and put
\[
 \kappa=\min_{f_o=1}
       \left(\|\nabla f\|_2+\sum_{i\in S}e_i |f_i|\right) .            \tag{1}
\]
Truncating to $[0,1]$ does not increase the objective, so a minimum exists.

Assume a local Hermitian $H$ of bounded interaction strength and range, a tower isometry $V$ with nominal ladder $D_0$, and a decomposition
\[
 H=Z+\sum_{i\in S} A_i,\qquad
 A_i=\sum_a B_{ia}P_{ia},\qquad
 \|ZV-VD_0\|\le r,\qquad Z=Z^* .
\]
Terms at $i$ are supported in the radius-$a_0$ neighborhood of $i$. Assume $\sum_a\|B_{ia}\|\le J$ and $\|P_{ia} V\|\le e_i$ for nonzero orthogonal projectors $P_{ia}$. One-sided products and the matrices $A_i$ can be non-Hermitian. We only need $\|A_i\|\le J,\ \|A_iV\|\le J e_i$ in the upper bound.

**Theorem.** For a Hermitian contraction $O$ at $o$, any normalized tower superposition $\eta=V\psi$ and any reference revival time $t\ge0$,
\[
  |\langle\eta,(e^{itH}Oe^{-itH}-O)\eta\rangle|
             \ \le\ \min\{2,\,2tr+C t\kappa\}.                         \tag{2}
\]
Here $C$ depends only on the stated uniform local bounds. Conversely on the very same graph for any profile and any chosen $t>0$ there are examples with the given leakage caps, $r=0$ and change at the marked site relative to its ideal expectation at least
\[
                    c \min(1,t\kappa).                                \tag{3}
\]
These have fixed site dimension bounded in terms of $D$, on-site $H,Z$, ladder spacing $2$ (so take $t$ a multiple of $\pi$), radius-one patches, at most three products per center and coefficient sum bounded in terms of $D$. For $t\kappa\le1$ the same example meets (3) throughout the interval $[0,t]$ when comparing with the ideal evolution of the observable. The lower bound works for every tower superposition at once. The constants in (2) do not grow with graph diameter, time, the leakage profile or tower dimension. The example for a particular $t$ can be tuned to that time. No single periodic example is claimed to fail at all late times.

In particular at exact reference action the worst local return error tends to zero along a sequence of graphs, times and profiles precisely when $t\kappa\to0$ in this class. The residual contribution can also be achieved up to constants by a single ancillary spin with $H=Z$ acting on it by $\min(r,1/(4t))\sigma_z$, the spin initially pointing along $x$, and testing $\sigma_y$. This last observation assumes $r$ bounded so that interaction strengths stay bounded.

## 2. The upper bound

For any real weights $h_i\in[0,1]$ write $A_h=\sum_i h_i A_i$ and
$N(h)=\|\nabla h\|_2+\sum_i e_i h_i$.
In any ideal ray $Ve^{-isD_0}\psi$, for any Hermitian contraction $B$ one has
\[
                   |\langle[A_h,B]\rangle|\le C N(h).                \tag{4}
\]
Indeed the centered right action has norm at most $J\sum_i h_i e_i$. In (9)–(10) of PROOF, $E_h\le C\|\nabla h\|_2^2$ by summing on paths of length at most $2a_0$ between incident centers. Each edge is used by boundedly many paths. For $R_h$, by symmetry retain only the terms with factor $e_i$ and use
\[
 e_i |h_i^2-h_j^2|
 \le 2e_i h_i |h_i-h_j|+|h_i-h_j|^2 .
\]
The maximum difference is at most $C\|\nabla h\|_2$ on incident pairs, again by the paths. Thus $E_h+R_h\le C N(h)^2$. The proof of the weighted commutator estimate applies directly to $[A_h,B]$ regardless of the support of $B$.

Take a minimizing truncated $f$ and $h_i=\min(2f_i,1)$. Then $N(h)\le2\kappa$ and along a shortest path
\[
              1-f_i\le\sqrt{\operatorname{dist}(o,i)}\,\kappa .
\]
Consequently $h=1$ on the ball of radius $1/(4\kappa^2)$. For $\kappa=0$ the entire component of $o$ has zero leakage and terms in other components commute with the evolved observable. Assume now $\kappa>0$ and $t\kappa\le1$, since otherwise (2) is trivial after increasing $C$. The chain estimate of PROOF §6 with $\mu>\log(D+2)$ gives, for $0\le u\le t$,
\[
 \begin{aligned}
   \|[A-A_h,\tau_u(O)]\|
    &\le C\sum_{n>1/(4\kappa^2)}(D+1)^n e^{vu-\mu n}\\
    &\le C'\exp(v/\kappa-c'/\kappa^2)\le C''\kappa,\qquad A=H-Z .
 \end{aligned}
\]
The patch radius adds only the fixed factor $e^{\mu(a_0+1)}$ and one may use the elementary norm bound for overlapping supports. The last inequality holds on the entire positive half-line by boundedness of $x^{-1}\exp(v/x-c'/x^2)$. Applying (4) to $\tau_u(O)$ and differentiating along the ideal ray as in PROOF §6 gives (2).

## 3. A flow encoded by single qubits

Let $\delta_o$ be the unit coordinate vector. The following dual formula holds,
\[
 \kappa=\max\{\lambda:\ \lambda\delta_o=\nabla^*g+s,\
                         \|g\|_2\le1,\quad |s_i|\le e_i\}.           \tag{5}
\]
The compact convex set of right sides has support function $N(f)$, using absolute values in the second sum for signed $f$. Thus $\lambda\delta_o$ belongs to that set exactly when $\lambda f_o\le N(f)$ for all $f$, proving (5). Scale a maximizing pair by
$\alpha=\frac14\min(1,1/(t\kappa))$, with $\alpha=1/4$ if $\kappa=0$. Keep the symbols $g,s$ for the scaled pair and write $\lambda=\alpha\kappa$. In particular $|g_e|\le1/4$ and $\sum_e g_e^2\le1/16$.

Use a marked spin at $o$, a qubit at the tail of every edge, and one auxiliary flag per vertex. Pad sites with idle qubits if necessary. For an edge $e$ put
\[
        T_e=\begin{pmatrix}0&1\\g_e^2&0\end{pmatrix},\qquad
        w_e^\pm=\frac{(1,\pm g_e)^\top}{\sqrt{1+g_e^2}} .
\]
These non-Hermitian contractions satisfy $T_e w_e^\pm=\pm g_e w_e^\pm$. On the marked and edge spins take the unit vector
\[
       \Omega=2^{-1/2}
        \left(|0\rangle\bigotimes_e w_e^+
                  +|1\rangle\bigotimes_e w_e^-\right)
\]
and put every flag in $|0\rangle$. With $\sigma_z$ the marked Pauli matrix, define
\[
       A_i=\lambda\delta_{io}\sigma_z-(\nabla^*T)_i .
\]

These operators are supported in radius one, $\|A_i\|\le D+\lambda$ and $\sum A_i=\lambda\sigma_z$. Here $\lambda\le(1+\sqrt D)/4$ by testing the indicator of $o$ in (1). On the two branches their actions are multiplication by $\pm s_i$ by (5). Thus $\|A_i\Omega\|=|s_i|\le e_i$.

The decomposition uses three products with the prescribed **individual** leakage caps. In the flag basis of vertex $i$ write $L_\pm=(A_i,\pm I)$ as rectangular row operators. Set
\[
    P_\pm=L_\pm^*(I+A_i A_i^*)^{-1}L_\pm,\qquad
    B_\pm=\tfrac12 \binom{I}{0} L_\pm,\qquad
    P_1=|1\rangle\langle1|\otimes I,\quad B_1=|1\rangle\langle1|\otimes A_i .
\]
Since $L_\pm L_\pm^*=I+A_i A_i^*$, these are nonzero orthogonal projections and $B_\pm P_\pm=B_\pm$. Summing the three products gives $I_{\rm flag}\otimes A_i$. The flag-zero state has zero $P_1$ leakage and squared $P_\pm$ leakage
$\langle A_i\Omega,(I+A_i A_i^*)^{-1}A_i\Omega\rangle\le e_i^2$.
The sum of coefficient norms is at most $\sqrt{1+\|A_i\|^2}+\|A_i\|$. Each projection is orthogonal in its own right. Distinct projections need not commute or project onto mutually orthogonal subspaces.

Add one independent ladder qubit per vertex, $Z$ equal to twice their excitation count, and use the uniform Dicke tower on these qubits tensored with the fixed state just defined. Thus $Z$ acts exactly and all the computed leakages are full operator norms on the tower. Take $H=Z+\lambda\sigma_z$. The two environment states have overlap
\[
 \beta=\prod_e\frac{1-g_e^2}{1+g_e^2}
    \ \ge\ 1-2\sum_e g_e^2\ \ge\ 7/8 .
\]
The marked spin initially has $\sigma_y$ expectation zero. The absolute change at time $t$ is $\beta|\sin(2t\lambda)|$, which is at least $c\min(1,t\kappa)$ because $2t\lambda=\min(1,t\kappa)/2$. This proves (3) with, for example, $c=1/4$. Any ladder spacing bounded above by a fixed constant may replace $2$ if the revival times are adjusted accordingly.

## 4. Sharp exponents on finite cubic boxes

Let $S=\{0,\ldots,L-1\}^{d_s}$ with nearest-neighbor edges and $o$ a corner. Take $e_i=\varepsilon\in(0,1/2]$. Then, uniformly in $L$,
\[
 \kappa\asymp_{d_s}
 \begin{cases}
  \min(\varepsilon L,\varepsilon^{1/3}), & d_s=1,\\
  \min(\varepsilon L^2,(\log(2/\varepsilon))^{-1/2}), & d_s=2,\\
  \min(\varepsilon L^{d_s},1), & d_s\ge3 .
 \end{cases}                                                         \tag{6}
\]
The same orders hold on periodic boxes. Upper bounds follow by the constant test, a linear ramp of length $\lceil\varepsilon^{-2/3}\rceil$ in dimension one, the logarithmic test of PROOF §7 of radius $2\varepsilon^{-1/4}$ in dimension two, and the indicator of $o$ in higher dimensions.

For the lower bounds write $d=d_s$, choose $1\le R\le L$ and use the simplex $\{x:\sum_j x_j<R\}$. A unit flow from $o$ to uniform sinks on this simplex can be built by a random path. From $x$ at level $n$ take a step in direction $j$ with probability $(x_j+1)/(n+d)$. Inductively the path is uniform on the $h_n=\binom{n+d-1}{d-1}$ sites at level $n$. Indeed the incoming probabilities at $y$ of level $n+1$ sum to $(n+1)/(h_n(n+d))$. Stop independently at a random level $0\le n<R$ with probabilities proportional to $h_n$. The flow of edge traversal probabilities has squared norm at most
\[
    \sum_{0\le n<R} 1/h_n\ \lesssim_d\
    \begin{cases}R,&d=1,\\ \log(2R),&d=2,\\ 1,&d\ge3.\end{cases}
\]
Each sink receives $O_d(R^{-d})$. Scale by a small fixed multiple of the minimum of $\varepsilon R^d$ and the reciprocal square root of the displayed bound, then use (5). Taking $R=\min(L,\lceil\varepsilon^{-2/3}\rceil)$ in dimension one and $R=\min(L,\lceil\varepsilon^{-1/d}\rceil)$ otherwise gives (6). The path stays in the box. Extra wraparound edges do not reduce the dual value, and the upper tests can use periodic graph distance.

Thus both the cube root and the inverse square root of the logarithm in PROOF §7 give the correct worst-case order, including the corresponding time windows. The construction deliberately singles out a site. It places no translation symmetry on the decomposition or the tower state.

