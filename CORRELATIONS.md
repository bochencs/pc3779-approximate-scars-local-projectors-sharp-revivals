# Optimal returns for prescribed spatial correlation bounds

We solve the following minimax version of [PC-3779](https://openrsi.foundation/openrsi-physics/#commons/p/PC-003779). Specify every local leakage cap and an upper bound on the magnitude of each spatial error correlation. What is the largest possible loss of a local observable at a marked site? What is the largest loss of the fidelity of a specified tower superposition? For either question, at any chosen revival time the answer up to uniform factors is a semidefinite program. The lower constructions work simultaneously for all superpositions. The two programs are different even for strictly uncorrelated defects.

Use the graph and local hypotheses of [SHARP](SHARP.md). In particular the graph has bounded degree $D$, the local Hamiltonian has bounded strength and range, and products $BP$ may be one-sided, with $P$ a nonzero orthogonal projector. Aggregate the terms at a center $i$ as $A_i$. Use $\sum_a\|B_{ia}\|\le1$, $\|P_{ia}V\|\le e_i\le1$. The factor one is a choice of energy units. Take exact reference action first. Write $\xi_s=Ve^{-isD_0}\psi$ for the prescribed ideal orbit and
\[
 v_i(s)=(A_i-\langle A_i\rangle_s)\xi_s,\qquad
 \Gamma_{ij}(s)=\langle v_i(s),v_j(s)\rangle .
\]
Fix a real symmetric array $c_{ij}\in[0,1]$, $c_{ii}=1$. Throughout the ideal orbit up to the return time impose
\[
              |\Gamma_{ij}(s)|\le c_{ij}e_i e_j .                 \tag{1}
\]
All the conclusions also hold when this is strengthened to
$|\Gamma_{ij}(s)|\le c_{ij}\|v_i(s)\|\|v_j(s)\|$. In particular an entry zero means exact cancellation of the connected correlation. No positivity or decay property of the **cap array** is assumed.

## 1. Two graph quantities

For real positive semidefinite matrices define
\[
 \mathcal G=\{G\succeq0: G_{ii}=e_i^2,\ |G_{ij}|\le c_{ij}e_i e_j\},
 \quad L(f)=\max_{G\in\mathcal G}\sqrt{f^tGf},
\]
\[
    a_o=\min_{f_o=1}\{\|\nabla f\|_2+L(f)\},\qquad
    a_{\rm all}=L(\mathbf1).
 \tag{2}
\]
The gradient is the difference along each edge once. The minimax local error, taking the supremum over admissible systems and single-site Hermitian contractions at $o$, is
\[
             \asymp\min(1,t a_o).
 \tag{3}
\]
The minimax loss $1-|\langle V\psi,e^{-itH}V\psi\rangle|^2$ is
\[
             \asymp\min(1,t^2 a_{\rm all}^2).
 \tag{4}
\]
The constants depend only on the uniform locality bounds. As in SHARP the admissible class for the matching examples includes radius-one terms with at most three products per center, local dimension bounded in terms of degree, and a separate ladder qubit at each site. The two worst cases need not coincide. Times in (3)–(4) are multiples of the reference period. At arbitrary times the same statements hold for comparison with the ideal state at that time. The constructions do not require changing the reference spacing to fit a chosen time.

For $c_{ij}=1$, one has $L(f)=\sum e_i|f_i|$ and recovers SHARP. For zero off-diagonal caps one gets $L(f)=(\sum_i e_i^2 f_i^2)^{1/2}$. In general $a_o$ has the explicit dual
\[
  \max_{\alpha,g,s,G}\left\{\alpha:
  \ \nabla^*g+s=\alpha\delta_o,\ \|g\|_2\le1,\ G\in\mathcal G,\ 
  \begin{pmatrix}1&s^t\\ s&G\end{pmatrix}\succeq0\right\}.
 \tag{5}
\]
This is an ordinary semidefinite program with one Euclidean norm bound. Indeed for fixed $G$ the constraint on $s$ is $s s^t\preceq G$, so the support function of the allowed $s$ is $\sqrt{f^tGf}$ on $f$ even when $G$ is singular. Taking the compact convex joint projection and adding the ball image of $\nabla^*$ gives the support function in (2). Separation gives (5). The global square is already a linear semidefinite optimum.

In the lower examples the independent ladder can equally well be **any** given exact local reference and tower $(Z_0,V_0,D_0)$ on the graph. Enlarge each site by bounded ancillary dimension, set $Z=Z_0\otimes I$ and tensor every column of $V_0$ with the same ancilla state. This preserves the tower dimension, spacing, any original ladder action and the specified superposition. The examples vary the physical system and isometry in the allowed class. They do not assert simultaneous attainability for every already fixed $H,V$ without enlargement.

## 2. Upper bounds

For any real $f$ the variance of $\sum_i f_i A_i$ on the right is at most $L(f)^2$. Indeed take the real part of $\Gamma$ and add a nonnegative diagonal to reach $e_i^2$. Also $L(f)$ is invariant under arbitrary sign changes and monotone in the absolute coordinates. To contract one coordinate use convexity and the sign symmetry. Consequently a minimizing $f$ in (2) can be taken in $[0,1]$ and $L(f)\ge\|e f\|_2$ by the diagonal test.

The global upper estimate follows from [PROOF (12)](PROOF.md). For the local estimate take $h_i=\min(2 f_i,1)$, so that $\|\nabla h\|_2+L(h)\le2a_o$. In PROOF (10) use
\[
   R_h\le C\left(\|e h\|_2\|\nabla h\|_2+\|\nabla h\|_2^2\right).
\]
Indeed each $e_i|h_i^2-h_j^2|$ is at most $2e_i h_i|h_i-h_j|+|h_i-h_j|^2$. Sum over boundedly overlapping nearby pairs by Cauchy–Schwarz and use bounded-length paths for their differences. Likewise $E_h\le C\|\nabla h\|_2^2$. Thus the weighted commutator with a Hermitian contraction is bounded by $C a_o$. The weights equal one within distance $1/(4a_o^2)$, by summing gradients from $o$. The localization proof of SHARP §2 applies verbatim, including $a_o=0$ and $t a_o>1$. A reference residual $r$ adds at most $2tr$ to the observable bound and $tr$ to the square root of the fidelity-loss bound.

## 3. A bounded correlated realization with one shared sign

We need bounded local random variables while preserving every correlation cap and a prescribed projection of the Gram vectors. Let $G\in\mathcal G$ and $s s^t\preceq G$. With $d_i=e_i$, realize the block matrix in (5) by vectors $u_0,d_i u_i$, all $u$ unit. When $d_i=0$ choose any direction. Set $x_i=u_0^t u_i$ so $d_i x_i=s_i$.

For a common standard normal vector $g'$ let $Z_j=\operatorname{sgn}(u_j^t g')$. Then $\mathbf E Z_i Z_j=h(u_i^tu_j)$ for $h(x)=(2/\pi)\arcsin x$, since a random line of projection separates the two signs with probability $\arccos(u_i^t u_j)/\pi$. This is the classical random-hyperplane identity used in [Goemans and Williamson](https://math.mit.edu/~goemans/PAPERS/maxcut-jacm.pdf). Put
\[
  b_i=\frac{x_i}{h(x_i)},\quad b_i=\pi/2\ \text{at } x_i=0,\qquad
  Y_i=d_i b_i Z_i,\qquad R_i=Y_i-s_i Z_0 .
\]
We have $1\le b_i\le\pi/2$, and
\[
 \mathbf E Y_i Z_0=s_i,\quad
 \mathbf E R_i R_j=\mathbf E Y_iY_j-s_i s_j,\quad
 |\mathbf E Y_iY_j|\le c_{ij}d_i b_i d_j b_j .                       \tag{6}
\]
All variables have mean zero. The last inequality uses $|h(x)|\le|x|$. The middle identity is what permits the local flow construction without violating even a single zero correlation constraint.

A pure state on two qubits per vertex realizes these classical records exactly. Use the superposition of record strings $((Z_i,Z_0))_i$ with coefficients the square roots of their joint probabilities. Equal strings are merged. The variables above act by diagonal matrices on the corresponding site's two qubits. The Gaussian is only a device defining a probability distribution on a finite set. No continuous local degrees of freedom are used. Denote the record state by $\Theta$.

## 4. Attaining the local estimate

Take optimizers $(a_o,g,s,G)$ of (5) and the associated records. On separate spins use the marked vector $\Omega$ and edge matrices of SHARP §3 for flow $g'_{\rm edge}=\beta g$ and $\lambda=\beta a_o$, where
$\beta=\tfrac14\min(1,1/(t a_o))$ for $a_o>0$. Zero lower bounds need no construction. The overlap of the two edge states is at least $7/8$. With $Z_*$ the marked Pauli matrix, put
\[
   C_i=\lambda\delta_{io} Z_*-(\nabla^*T)_i+\beta R_i .
\]
The norm is at most $K_D$ depending only on degree since $a_o\le1+\sqrt D$. The sum is the Hermitian on-site Hamiltonian
$\lambda Z_*+\beta\sum_i R_i$, and on $\Omega\otimes\Theta$ the action of $C_i$ agrees with that of $\beta(s_i Z_*+ R_i)$. Thus all means vanish and the Gram matrix is **exactly**
\[
                       \beta^2(\mathbf E Y_iY_j)_{ij}.
\]
In particular $\|C_i V\|=\beta b_i e_i\le e_i$ after tensoring with an independent tower. The residual variables $R_i$ are carried on a tensor factor independent of the marked spin. Storing a copy of the marked spin itself at every site would have destroyed its coherence.

For explicit projector budgets, attach a flag qubit in state zero at each vertex and apply the three-row construction of SHARP §3 to $C_i$. It yields three nonzero orthogonal projections, each with leakage at most $e_i$, and total coefficient norm at most
$\sqrt{1+K_D^2}+K_D$. Multiply the coefficients by the same fixed $\gamma\le(\sqrt{1+K_D^2}+K_D)^{-1}$ at all sites. The aggregate becomes $A_i=\gamma C_i$ on both flag blocks, meets the coefficient budget one, and still satisfies both correlation conventions in §1 by (6). The two active flag rows have identical right actions equal to half the aggregate right action. The third vanishes on the ideal tower. Thus the normalized intersite correlation caps hold also between individual active rows.

Use independent on-site ladder qubits and the corresponding Dicke tower tensored with the three fixed states. The reference is their excitation count times a fixed spacing. The marked $\sigma_y$ changes in expectation by at least $(7/8)|\sin(2\gamma\lambda t)|$, since the other parts of the Hamiltonian act on independent spins. This is at least a degree-dependent constant times $\min(1,t a_o)$. This proves the lower estimate in (3).

## 5. Attaining the global estimate

Take an optimizer $G$ for $a=a_{\rm all}>0$ and $u_0=\sum_i d_i u_i/a$ in §3. Then $Y=\sum_i Y_i$ has symmetric law,
\[
          \mathbf E|Y|\ge\mathbf E(Y Z_0)=a,\qquad
          \mathbf E Y^2\le K^2 a^2,\qquad K=\pi/2.
\]
For the second inequality the covariance of $Y_i/K$ is feasible after adding a nonnegative diagonal. Consequently the event $a/4\le |Y|\le4K^2a$ has probability at least $1/(8K^2)$, since the discarded portions cost at most $a/4$ each in mean absolute value.

Use $C_i=Y_i/4$, with the flags of §4, and choose a further common coefficient factor $\gamma'\in(0,1/4]$ to ensure $A_i=\gamma' Y_i/4$ satisfies the budgets and
\[
                  \gamma't/4=c_0\min(t,1/a)
\]
with an absolute $c_0>0$ small enough that $4K^2 c_0\le1$ and $c_0\le1/16$. Such a choice meets the coefficient sum since $\|C_i\|\le K/4$. The comparison amplitude up to the reference phase is $\mathbf E\cos(\gamma't Y/4)$. It is positive by the second moment bound, and its deficit from one is at least a constant times $\min(1,t^2 a^2)$ by the displayed event and $1-\cos x\ge x^2/4$ on $[-1,1]$. Squaring proves (4). Unlike a variance-only lower estimate, this argument excludes a tail of vanishing probability carrying the entire fluctuation.

## 6. An explicit scale for every monotone spatial profile

Let the graph be a side-$L$ box or torus in dimension $d$ with nearest-neighbor edges, with a common $0<\varepsilon\le1/2$ at all sites. Fix **any** nonincreasing cap $c(r)\in[0,1]$ on integer graph distances, $c(0)=1$. It need not define a positive semidefinite kernel. Define
\[
    M_d(R)=\sum_{r=0}^{R-1}(1+r)^{d-1} c(r),\qquad
    H_d(R)=\sqrt{R^d M_d(R)},\qquad R\ge1 .
\]
In dimension one let $R_*$ be the first positive integer satisfying
$\varepsilon \sqrt{R_*}\,H_1(R_*)\ge1$. Extend the profile by zero beyond the diameter if needed. Then uniformly in the profile, size and position of the marked site,
\[
 \begin{split}
   a_{\rm all}&\asymp_d \varepsilon H_d(L),\\
   a_o&\asymp_d\min\{\varepsilon H_d(L),\ b_d\},\\
   b_1&=R_*^{-1/2},\qquad b_2=(\log(2/\varepsilon))^{-1/2},
             \qquad b_d=1\quad(d\ge3).
 \end{split}                                                        \tag{7}
\]
If only the first $L$ values of the profile in one dimension are fixed, any monotone extension gives the same orders, since the first term in the minimum then controls the case $R_*>L$.

**Proof of the covariance estimates.** On a box $Q$ of side $R\le L$, absolute row sums give
$L(f)\le C_d\varepsilon H_d(R)$ for $f$ supported on $Q$ with $|f|\le1$. Indeed each distance shell contains at most $C_d(1+r)^{d-1}$ points and $M_d(dR)\le C_d M_d(R)$ by monotonicity. These estimates also apply to a translated short box wrapping around the torus.

For a converse valid for all $f\ge0$ we construct a feasible covariance. Use ordinary coordinates on an unwrapped copy of $Q$. Let
\[
 K_r(i,j)=\prod_{\ell=1}^d
       (1-|i_\ell-j_\ell|/m_r)_+,\qquad
                m_r=1+\lfloor r/d\rfloor .
\]
This is positive semidefinite as a normalized Gram matrix of translated cube indicators. It vanishes for graph distances greater than $r$. It has diagonal one and every row sum on $Q$ is between $c_d(1+r)^d$ and $C_d(1+r)^d$ for $0\le r<R$. For the lower bound keep the points at coordinate distances at most $\lfloor m_r/2\rfloor$ inside $Q$. Mix these matrices with weights $c(r)-c(r+1)$ for $r<R-1$ and $c(R-1)$ for the last one. The weights sum to one and each entry is at most the cap by support. Multiplying by $\varepsilon^2$ and completing with independent diagonal entries outside $Q$ gives a feasible $G$. By summation by parts the row sums inside $Q$ are comparable to $\varepsilon^2 M_d(R)$. Testing against the box sum in the $G$ inner product yields
\[
           L(f)\ge c_d\varepsilon H_d(R)
                         R^{-d}\sum_{i\in Q} f_i .                    \tag{8}
\]
In particular the assertion for $a_{\rm all}$ follows by choosing the whole box. This step explains why an indefinite cap matrix causes no change of order.

**Proof for the marked point.** For any $1\le R\le L$ there is an inward simplex of side at least $R/2$ and at most $R$ with tip $o$ contained in a box $Q$ of side $R$. Choose the longer direction of each coordinate. The unit flow from $o$ to uniform sinks on the simplex in SHARP §4 has norm at most $C_d W_d(R)$ with
\[
  W_1(R)=\sqrt R,\qquad W_2(R)=\sqrt{\log(2R)},\qquad W_d(R)=1
       \quad(d\ge3).
\]
If $\|\nabla f\|_2\le1/(2C_d W_d(R))$ then $f_o=1$ implies the simplex average of $f$ is at least $1/2$, by flow summation by parts. For nonnegative $f$ the box average is then bounded below by a positive dimensional constant. By (8)
\[
          a_o\ge c_d\min\{\varepsilon H_d(R),1/W_d(R)\}.
\]
Choose $R=\min(L,R_*)$ in one dimension and $R=\min(L,\lceil\varepsilon^{-2/d}\rceil)$ otherwise. Since $H_d(R)\ge R^{d/2}$ these choices give the lower side of (7).

For upper bounds the constant test always gives $a_o\le a_{\rm all}$. On a line take a linear ramp from one to zero over distance $R_*$, using graph distance on a ring. The gradient cost is $O(1/\sqrt{R_*})$ and the covariance cost at most $C\varepsilon H_1(R_*)$ by the box estimate or the constant test. Consecutive ratios of $H_1$ are bounded so the defining inequality for $R_*$ gives the needed upper bound on that term as well. In two dimensions the logarithmic test in SHARP §4 only needs the worst cap $c=1$. In higher dimensions use the indicator of $o$. This proves (7).

For $c(r)=(1+r)^{-\alpha}$, $\alpha\ge0$, the global scale is
\[
 a_{\rm all}\asymp_{d,\alpha}\varepsilon
 \begin{cases}
      L^{d-\alpha/2},&\alpha<d,\\
      L^{d/2}\sqrt{\log(2L)},&\alpha=d,\\
      L^{d/2},&\alpha>d .
 \end{cases}
\]
The one-dimensional local cutoff $b_1$ is of order $\varepsilon^{1/(3-\alpha)}$ below $\alpha=1$, of order $\sqrt\varepsilon\,[\log(2/\varepsilon)]^{1/4}$ at $\alpha=1$, and of order $\sqrt\varepsilon$ above it. These follow by comparing the sums with integrals and using the defining crossing at $R_*$. In two dimensions the local logarithmic cutoff survives even with exact pairwise decorrelation. In three and more dimensions there exist order-one local failures at fixed time under zero off-diagonal caps when $\varepsilon L^{d/2}$ stays bounded below. This last conclusion concerns a marked site, distinct from the simultaneous failure in [THRESHOLD](THRESHOLD.md).

## 7. Imposing a total tower residual as well

The original tower may also have a prescribed cap $\|(HV-VD_0)\|\le\delta$. Simply using Duhamel gives an additional upper bound. Whether it is sharp together with every local and pairwise condition needs a different lower argument. In fact **one just takes the minimum**. With an allowed bounded reference error $r\ge0$, replace $a_o$ and $a_{\rm all}$ in (3) and (4) by
\[
                \min(\delta,r+a_o),\qquad
                \min(\delta,r+a_{\rm all})
 \tag{9}
\]
respectively. As before this is up to constant factors, and the same construction applies under either convention for the correlation caps. The constants may depend on a fixed upper bound for $r$. The assertion for the $r$ term allows varying the reference within the local class. For fixed exact reference action set $r=0$.

The global example with $r=0$ needs only a smaller common factor. For $a=a_{\rm all}>0$ and $a'=\min(a,\delta)>0$ choose
$\gamma't/4=c_0\min(t a'/a,1/a)$. The residual norm on the entire tower is at most $c_0 K a'\le\delta$, and the event from §5 yields the corresponding lower bound. Scaling the local example naively could fail because the total fluctuation in all of its records may greatly exceed $a_o$. We give a localization argument for this difficulty.

**Localization of the dual.** Let $\mathcal G_\delta$ consist of positive semidefinite matrices with
\[
   G_{ii}\le e_i^2,\qquad
   |G_{ij}|\le c_{ij}\sqrt{G_{ii}G_{jj}},\qquad
   \sup_{\epsilon_i=\pm1}\epsilon^t G\epsilon\le\delta^2 .
\]
These constraints define a compact convex set, using two-by-two positive semidefinite constraints for the middle ones (equality to zero when $c_{ij}=0$). It is invariant under independent sign changes on the coordinates. Let $L_\delta$ and $a_o^\delta$ be the corresponding quantities in (2). Formula (5) applies unchanged with this new set. We claim
\[
             a_o^\delta\ge\tfrac14\min(\delta,a_o).                  \tag{10}
\]
Take any truncated $f$ with $f_o=1$. If $\|\nabla f\|_2\ge a_o/4$ the bound holds. Otherwise put $h=(2f-1)_+$ and $U=\{i:f_i>1/2\}$. Then $L(\mathbf1_U)\ge L(h)\ge a_o/2$. Take an optimizer of the original covariance on $\mathbf1_U$ and zero its rows and columns off $U$. Its signed total quadratic forms are all bounded by $L(\mathbf1_U)^2$ by sign invariance of the original set. Rescale it by $\min(1,\delta^2/L(\mathbf1_U)^2)$ to give an admissible matrix in $\mathcal G_\delta$, taking the case $a_o=0$ separately. Hence
\[
       L_\delta(f)\ge\tfrac12 L_\delta(\mathbf1_U)
           \ge\tfrac12\min(\delta,L(\mathbf1_U)).
\]
Here the first step is coordinate monotonicity for the new support norm. This proves (10).

**Controlling the records.** In the new optimizer take $d_i=\sqrt{G_{ii}}$ in §3. Then $\mathbf E Y^2\le K^3\delta^2$, $K=\pi/2$. We include the rounding argument. For every correlation matrix $Q$ one has
\[
              \operatorname{Tr}(GQ)\le K\max_{\epsilon_i=\pm1}\epsilon^tG\epsilon.
 \tag{11}
\]
In fact hyperplane signs with Gram $Q$ have covariance $h[Q]$, where brackets mean entrywise evaluation. The positive coefficients of the arcsine series and the Schur product theorem give $h[Q]\succeq Q/K$. Taking the trace against $G$ proves (11). This is the positive semidefinite Grothendieck bound of Nesterov, also discussed by [Briet, de Oliveira Filho and Vallentin](https://arxiv.org/abs/0910.5765). Define $P$ to be the Gram matrix of the unit directions $u_i$ and $w(x)=h(x)/x$ with $w(0)=1/K$. Once again $w[P]$ is a correlation matrix, by its nonnegative power series and $w(1)=1$. Thus
\[
   \mathbf E Y^2=\operatorname{Tr}(G\,\operatorname{diag}(b)\,w[P]\,
                                      \operatorname{diag}(b))
       \le K^3\delta^2 ,
\]
since the second matrix divided by $K^2$ can be completed to have diagonal one by adding a nonnegative diagonal. This proof uses no estimate by absolute row sums.

Apply §4 with the new optimum $a_o^\delta$. The total residual is exactly $\gamma\beta(\mathbf E Y^2)^{1/2}$ by the Gram identity on every ideal orbit. This is at most $\delta$ since $\beta\le1/4$, and (10) gives the needed local signal. The signed constraints were used only to prove the lower bound. The formula to evaluate remains the ordinary program (5) and the minimum in (9).

Finally, for the separate reference contribution, add a single spin at $o$ in the positive $x$ direction, and let both $H,Z$ equal the ideal ladder generator plus $\min(\delta,r,1/(4t))\sigma_z$ there. This meets all caps and realizes the $r$ contribution to either bound. Taking the better of the two constructions costs at most a constant in (9). Neither a residual-only estimate nor the sum of all possible pair magnitudes would yield this simultaneous conclusion.

## 8. Testing the caps on an actual input

The minimax statement needs neither a decay law nor a random-state model for the tower. For a *particular* $H,V$ one may check the hypotheses of (1) exactly, even jointly with a search over decompositions. We state the data requirement because imposing a constraint only at the initial time can give an erroneous inference.

Let $D_0=E_0 I+\omega\operatorname{diag}(0,\ldots,d_T-1)$ with $d_T$ tower levels. For a prescribed unit vector $\psi$ put $w(z)_n=z^n\psi_n$ and form
\[
  T_i=V^*A_i V,\quad T_{ij}=V^*A_i^*A_j V,\qquad
  q_{ij}(z)=w^*T_{ij}w-\overline{(w^*T_iw)}(w^*T_jw).
\]
These matrices use only the one- and two-patch transition reductions of PROOF, with the same locality convention for aggregates. For $z=e^{-i\omega s}$ one has $q_{ij}=\Gamma_{ij}(s)$, a Laurent polynomial of degree at most $2(d_T-1)$ in either direction. At a positive revival the circle has been traversed in full. Therefore the exact requirements are nonnegativity on the unit circle of
\[
 c_{ij}^2 e_i^2 e_j^2-|q_{ij}|^2\qquad\text{or}\qquad
 c_{ij}^2 q_{ii}q_{jj}-|q_{ij}|^2
\]
as appropriate, each of degree at most $4(d_T-1)$. For fixed matrices and algebraic inputs one can use $z=(1+ix)/(1-ix)$, clear a positive denominator and check a real univariate polynomial on the real line, together with the omitted point $z=-1$. For all superpositions one can instead impose the inequalities at $z=1$ for every real and imaginary part of $\psi$ on the unit sphere. If each column has small diagonal defect but the phases conspire on superpositions this latter test still detects it.

For unknown decompositions these are finite semialgebraic conditions, including the indicated universal quantifier. Combine them with the exact budgets of PROOF §4. If an additional local raising operator is sought, introduce its local coefficients as variables and require the given ladder action on $V$ and any prescribed commutator relation with the reference. For example $QV=VS^+$ and $[Z,Q]=\omega Q$ are polynomial in the coefficients. When $Z,Q$ are both unknown this exact test need not be convex. A local commutator uses only overlapping terms, so a product can be expanded on the bounded union of their patches. An on-tower norm of the commutator uses pairs of these enlarged patches. The total tower residual itself can be tested with the same information by expanding $(HV-VD_0)^*(HV-VD_0)$. These assertions are finite criteria, without a running-time bound on quantifier elimination or on obtaining transition reductions from an arbitrary many-body input.

Some joint information is essential. For example use two ancillary qubits and tensor a common exact ladder with either $(|00\rangle+|11\rangle)/\sqrt2$ or $(|01\rangle+|10\rangle)/\sqrt2$. Every one-site transition reduction agrees. Add the same difference of the two Pauli $z$ operators to the reference. It has residual zero in the first tower and residual two in the second. With ladder spacing eight the first revival time is $\pi/4$ and the two fidelities are respectively one and zero.

