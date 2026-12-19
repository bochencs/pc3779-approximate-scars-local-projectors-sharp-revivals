# Inverting local scar defects on arbitrary towers

## 1. Results and conventions

Let $H$ be a bounded-range Hamiltonian on a finite lattice of bounded degree with bounded site dimensions. Write $V:\mathbb C^d\to\mathcal H$ for any isometry, $D=\mathrm{diag}(E_0+n\omega)_{0\le n<d}$, $\omega>0$, and $\mathcal X$ for a list of allowed patches. Set $p=\max_{X\in\mathcal X}\dim\mathcal H_X$. Diameter, incidence and $p$ stay bounded as the system grows. One may include all subsets of a fixed range. Multiple boundedly many terms on one patch are allowed. Each named projector is orthogonal and nonzero. As in the question the product $B P$ is one-sided. It need not be Hermitian even though the total and the reference are Hermitian.

We give a **necessary and sufficient size-uniform test on arbitrary towers**, with a constructive conversion from semidefinite feasibility and constants depending only on $p$. The test jointly selects a local reference, assigns the remaining interaction to patches, and controls both the maximum leakage $\|P V\|$ and any desired monotone norm of the incident costs $\sum \|B\|\|PV\|$. It uses the response of the tower to one- and two-patch operators. No symmetry, product-state approximation, lower bound on entanglement eigenvalues, or gap of $H$ is needed. A local convex-body version resolves sharp finite budgets as well.

We also derive a local-observable revival bound for these one-sided terms. In one and two dimensions the bound tends to zero with the maximum leakage and reference residual, **uniformly in volume and with no correlation decay assumption**. The quantitative estimate in general dimension includes a weighted spatial-correlation test and a second test involving only neighbors in the interaction graph. At fixed time the latter can be optimized by a discrete capacity. The non-Hermitian factors require care because a small right action on the tower need not give a small left action.

[Omiya](https://arxiv.org/abs/2601.11806) obtained the exact ferromagnetic decomposition. [Titov, #2522](https://github.com/OpenRSI-Foundation/physics-commons/issues/2522), including [his proof](https://github.com/DTitovAI/physics-commons-research/blob/d18774e8e5b97712428374a658d85816f25f5491/pc-3779-local-towers/proof.md) and [review #2535](https://github.com/OpenRSI-Foundation/physics-commons/issues/2535), gives a stability theorem for symmetric towers and certain deformations, sharp sparse Dicke tests, and a general connected-correlation bound on global fidelity. His Bell-pair obstruction explains why the residual $\|HV-VD\|$ alone cannot imply such an inverse. Our tests use additional local tower data and apply also to towers that have no identified parent family. [Mao, Sun and You](https://arxiv.org/abs/2602.21962) address local thermalization for perturbations of exact towers.

**References.** Specify an admissible class $\mathcal Z$ of local Hermitian generators and require
\[
             Z\in\mathcal Z,\qquad \|ZV-VD\|\le r .                   \tag{1}
\]
For example take all on-site fields with bounded coefficients, plus a scalar, or sums from a specified local operator library. A specified reference is a singleton. If a prescribed ladder $Q^+$ is required, one may also impose $[Z,Q^+]=\omega Q^+$, on the full space or on the tower, or a norm tolerance for that relation. All these are convex constraints. If a ladder has to satisfy $Q^+V=VS^+$, this identity is checked separately. Any allowed local $Z$ subject to (1) gives approximate spectrum generation in the sense of the question,
$\|e^{-itZ}V-Ve^{-itD}\|\le |t|r$.
If $Z=H$ and an empty correction are allowed, this choice trivially handles any tower with residual at most $r$. To exclude it one may restrict the reference library or use a stricter tolerance. We give the criterion for every such choice, without requiring the user to supply a correct approximate generator.

## 2. The local data and the convex test

Use implicit identities on complements. The unital positive map
\[
             \Phi_X(T)=V^*(T_X\otimes I)V
\]
is obtained entirely from the transition reductions $\operatorname{Tr}_{X^c}|Vj\rangle\langle Vi|$. It records responses to **all** tower superpositions. Fix per-patch budgets $J_X\ge0$, $0\le e_X\le1$ and $b_X\ge0$. The intended bounds are respectively
\[
   \sum_{a\in X}\|B_a\|\le J_X,\qquad
   \max_{a\in X}\|P_aV\|\le e_X,\qquad
   \sum_{a\in X}\|B_a\|\|P_aV\|\le b_X,                              \tag{2}
\]
where $a\in X$ means a term assigned to patch $X$.

First compute one scalar on each patch by a small semidefinite program
\[
    \tau_X^2=\min_{\sigma\ge0,\ \operatorname{Tr}\sigma=1}
                  \lambda_{\max}(\Phi_X(\sigma)).
\]
Discard every patch with $\tau_X>e_X$. On the surviving patches solve for arbitrary complex local matrices $A_X$ and a reference as in (1) subject to
\[
  \boxed{\quad H=Z+\sum_X A_X,\qquad
        \|A_X\|\le J_X,\qquad \|A_X V\|\le\min(b_X,e_X J_X).\quad}     \tag{3}
\]
Zeros are allowed on any patch. No projector variables occur. These norm constraints are semidefinite with affine matrix entries. For example use
$\left(\begin{smallmatrix}t I&A_XV\\V^*A_X^*&t I\end{smallmatrix}\right)\ge0$.
One need only represent the range of $A_X V$ in the span of all local matrix units on $X$ acting on the $d$ tower columns. An orthonormal coordinate representation follows by factoring the Gram matrix, with entries computed by $\Phi_X$. Likewise (1) for local linear libraries needs products on at most two patches. The first equality of (3) can be checked by expansion in tensor products of a fixed on-site basis containing the identity. Only strings supported in listed patches or reference and Hamiltonian supports can occur.

**Theorem 1.** Any decomposition with (1)–(2) passes (3). Conversely (3) gives the same reference and at most $2p$ rank-one projectors per patch, with budgets
\[
        3p J_X,\quad (1+\sqrt p)e_X,\quad p(1+2\sqrt p)b_X .          \tag{4}
\]
All factors remain on their original patch. Thus, up to constants independent of volume, tower length and all error scales including zero, this is an equivalence. For example with fixed $J_X,e_X$ one may minimize in (3) the norm
\[
              \left\|\left(\sum_{X\ni i} b_X\right)_i\right\|_{\ell^a}
                   \quad(1\le a\le\infty)
\]
or impose arbitrary convex monotone incident budgets. The conclusion for these costs uses only the last factor of (4). Taking the infimum of a common $e_X=e$ by bisection also works. For a family of growing lattices existence with bounded coefficients, bounded incidence, and leakages tending uniformly to zero is therefore equivalent to feasibility with uniformly bounded $J_X$ and $e_X\to0$ on some fixed range. If one insists on a fixed multiplicity per patch smaller than $2p$, see §4.

**Proof.** Define the seminorm
\[
 \ell_X(u)=\|(\langle u|\otimes I)V\|=\|\Phi_X(uu^*)\|^{1/2}.
\]
A unit vector in the range of any nonzero projector $P$ on $X$ has $\ell_X(u)\le\|PV\|$. Thus no term is lost by discarding patches in the first step. Summing $B_aP_a$ on each patch gives (3) immediately. In the other direction, a top unit eigenvector $u$ of a minimizing $\sigma$ has
\[
               \ell_X(u)\le\sqrt p\,\tau_X                         \tag{5}
\]
since $uu^*\le p\sigma$. The surviving patch therefore supplies one controlled direction. It need not supply a subspace of the rank of $A_X$.

Work row by row in an orthonormal output basis. A nonzero row $\langle w|$ has $a=\|w\|\le J_X$ and $l=\ell_X(w)\le\min(b_X,e_XJ_X)$. For a row with $l=0$ take the rank-one projector along $w$ and coefficient norm $a$ for zero leakage. Otherwise $e_X>0$. Choose the better direction between (5) and $w/a$ and multiply it by a phase so that $\Re\langle u,w\rangle\ge0$. Write
\[
 t=\max(a,l/e_X)\le J_X,\qquad
 \langle w|=\langle w+t u|-\langle t u|.
\]
Both row lengths are at least $t$ and their sum is at most $3t$. For either resulting signed row $\pm\langle z|$ take the rank-one orthogonal projector along $z$ and $B=\pm |i\rangle\langle z|$ with $i$ the row index. The product is exactly the prescribed row and $\|B\|\|PV\|=\ell_X(z)$. Each leakage is at most $l/t+\ell_X(u)\le(1+\sqrt p)e_X$. The two costs sum to at most $l+2t\ell_X(u)$. When $t=a$ the second direction gives $t\ell_X(u)\le l$, and when $t=l/e_X$ the first gives $t\ell_X(u)\le\sqrt p\,l$. Summing over rows proves (4). In particular using an unrelated large coefficient to offset a tiny row has not damaged the weighted cost.

This rotation of rows is important. An arbitrarily small singular value of $A_X$ may multiply a right vector with order-one leakage. Projecting directly onto the row space would lose the individual error control.

## 3. Exactly when does a residual control the inverse?

There is a second test that depends only on the tower and the patch list. It explains why some towers have a residual theorem. Fix a reference and a real linear space $\mathcal S$ of allowed Hermitian differences $A=H-Z$ lying in the sum of patch spaces. Write
\[
 \mathcal N_X=\{C_X:C_X V=0\},\qquad
 L(A)=\min_{\sum C_X=A}\Big(\sum_X\|C_XV\|^2\Big)^{1/2}.
\]
The minimum exists by taking the distance to a finite-dimensional linear subspace of the product of the response spaces. Then for this finite system
\[
 \exists \Gamma<\infty\ \ \forall A\in\mathcal S:\ L(A)\le\Gamma\|AV\|
 \quad\Longleftrightarrow\quad
 \ker(A\mapsto AV)|_{\mathcal S}\ \subseteq\ \sum_X\mathcal N_X .     \tag{6}
\]
The right side is just a rank test. Indeed $\ker L=\sum\mathcal N_X$ on the patch sum. After dividing out the common kernel on $\mathcal S$, both $L$ and $\|AV\|$ are norms, which proves (6). The optimal constant is the maximum of $L$ on the response unit sphere of this quotient, taken as zero in dimension zero. In particular finite-system exact rigidity and uniform quantitative rigidity are distinct. For a uniform test one must bound the constants across volumes.

For the weighted cost with no separate coefficient or leakage cap, the infimum of the root sum of squared patch costs over decompositions is between $L(A)$ and $pL(A)$. The lower bound follows by aggregation. The upper follows by factoring the rows of each $C_X$ directly, since each row costs at most $\|C_XV\|$. Bounded nonempty patch sizes and bounded incidence transfer this comparison to the root sum of squared incident costs by expanding the squares. Local null spaces are simple to compute. If $\rho_X=\operatorname{Tr}_{X^c}(VV^*/d)$, then $\mathcal N_X$ consists precisely of the matrices killing $\operatorname{ran}\rho_X$, by the squared Hilbert–Schmidt norm of $C_X V$. For fixed coefficient and leakage tolerances use (3) directly, since (6) alone makes no assertion about the sizes of local coefficients.

## 4. Fixed constants, exact budgets and dual certificates

Here are two exact versions. They can be slower than (3). Fix $X$, write $m=\dim\mathcal H_X$ and set
\[
 \mathcal U_X(e)=\{(BP,l): \ \|B\|\le1,\ P=P^*=P^2,\ 
       \operatorname{Tr}P\ge1,\ \Phi_X(P)\le l^2 I,\quad 0\le l\le e\}.
\]
Use the convex hull of this compact set and $(0,0)$, in $2m^2+1$ real coordinates. The **exact** replacement for the local inequalities in (3) is
\[
       (A_X,c_X)\in J_X\,\operatorname{conv}(\{(0,0)\}\cup
          \mathcal U_X(e_X)),\qquad 0\le c_X\le b_X .                 \tag{7}
\]
Indeed every legal decomposition gives the convex combination with weights $\|B_a\|/J_X$ and $l=\|P_aV\|$, using zero for slack. Conversely multiply each unit coefficient by its convex weight times $J_X$. The costs meet (2), and at most $2m^2+2$ atoms suffice by Carathéodory. When $J_X=0$ the local matrix vanishes. The support function at a matrix $T$ and scalar $\eta$ equals the maximum of zero and
\[
  \max_{P,l}\{\|T P\|_*+\eta l:
      P=P^*=P^2,\ \operatorname{Tr}P\ge1,\ 
           \Phi_X(P)\le l^2 I,\quad 0\le l\le e\},
\]
where $\|\cdot\|_*$ is the trace norm, by duality against $\Re\operatorname{Tr}T^* BP$. An empty maximum contributes nothing. This formulation needs no unknown coefficients even for sharp budgets.

If precisely one term per active patch is permitted, put $P(A)$ equal to the support projection of $A^* A$ for $A\ne0$. The exact local test for a nonzero $A$ then reads
\[
 \|A\|\le J_X,\quad \|P(A)V\|\le e_X,\quad
                 \|A\|\|P(A)V\|\le b_X.
\]
Every factorization has $P\ge P(A)$ and $\|B\|\ge\|A\|$, and $B=A,P=P(A)$ attains both minima. For any specified smaller multiplicity split into that many matrices and apply this test separately with summed budgets. These exact tests are finite semialgebraic conditions for algebraic data, since positivity, matrix norms and support projections can be encoded by polynomial constraints. All unknowns in the local test have dimensions bounded in terms of $p$, even when the input transition reductions are large.

For a separating certificate in the convex case, project the compact local sets (7) to their first coordinate to obtain $\mathcal C_X$, and let $\mathcal Z_r$ denote the allowed generators passing (1), assumed compact convex and nonempty here. For any global real linear functional $T$ on the span of local strings write $T_X$ for its restriction to patch $X$. There is a solution exactly if
\[
      T(H)\le \max_{Z\in\mathcal Z_r}T(Z)+
                      \sum_X \max_{A\in\mathcal C_X}T_X(A)
                              \quad\text{for every }T.              \tag{8}
\]
This is finite-dimensional separation of the Minkowski sum. It includes cancellations between overlapping patches and allows complex summands of a real Hermitian total. The analogous test for the simpler convex sets in (3) gives inexpensive obstruction certificates.

## 5. A local commutator bound with spatial correlations

Index the actual terms by $i$. Write $A_i=B_iP_i$, $J_i=\|B_i\|$, $b_i=J_i\|P_iV\|$, $A=\sum_i A_i=H-Z$. Locality also permits the aggregated matrices from (3) with $J_i=\|A_i\|$, $b_i=\|A_iV\|$. In the ideal state $\xi=Ve^{-isD}\psi$ define
\[
 v_i=(A_i-\langle A_i\rangle)\xi,\quad
 \Gamma_{ij}=\langle v_i,v_j\rangle,\quad
 C_{ij}=\langle [A_i,A_j^*]\rangle.
\]
Here brackets for expectations refer to $\xi$. We have $\|v_i\|\le b_i$. The matrix $C$ is Hermitian and vanishes between disjoint patches. Write $i\sim j$ for intersecting supports. Let $O$ be Hermitian, supported in $Y$. Choose any real weights $f_i=1$ on the patches meeting $Y$. Set
\[
    X_f^2=f^\top\Gamma f,\qquad
    E_f=\sum_{i\sim j} J_iJ_j(f_i-f_j)^2,\qquad
    R_f=\tfrac12\sum_{i\sim j}|f_i^2-f_j^2|(J_i b_j+J_j b_i),         \tag{9}
\]
using ordered pairs. Then
\[
 \boxed{\quad |\langle[A,O]\rangle|
   \le \|O\|\big(X_f+\sqrt{X_f^2+f^\top C f}\big)
   \le \|O\|\big(2X_f+\sqrt{E_f+R_f}\big).\quad}                     \tag{10}
\]
These bounds have no contribution from disjoint pairs outside the weighted correlation test. The simple bound $X_f\le\sum |f_i|b_i$ can be used without any joint data. With $|\Gamma_{ij}|\le b_i b_j c_{ij}$ and symmetric $c_{ij}\ge0$ of maximum row sum $\mathcal K$, one may use $X_f^2\le\mathcal K\sum f_i^2 b_i^2$. One may also retain the signed quadratic form, e.g. for anticorrelated errors. The bounds can be minimized over $f$ for each observable support and time.

**Proof.** Let $A_f=\sum f_i(A_i-\langle A_i\rangle)$. By support $[A,O]=[A_f,O]$. The two actions have squared norms
$\|A_f\xi\|^2=X_f^2$ and $\|A_f^*\xi\|^2=X_f^2+f^\top C f$. Cauchy gives the first inequality of (10). Since $A$ is Hermitian,
\[
 \sum_j C_{ij}=\langle[A_i,A]\rangle=\sum_j\langle[A_i,A_j]\rangle .
\]
The last array is antisymmetric, supported on intersecting pairs and bounded in modulus by $J_i b_j+J_j b_i$ using the right action on $\xi$. Consequently
\[
 f^\top C f=
 \tfrac12\sum_{i,j}(f_i^2-f_j^2)\Re\langle[A_i,A_j]\rangle
      -\tfrac12\sum_{i,j}(f_i-f_j)^2\Re C_{ij}.
\]
Use $|C_{ij}|\le2J_iJ_j$ to obtain $f^\top C f\le R_f+E_f$, proving (10). The estimate of the left action is essential. A single $A_i^*\xi$ may have order-one norm even when $A_i\xi=0$.

Taking $f=1$ on every patch recovers a global covariance bound. Taking nonconstant weights replaces its dependence on all pairs by an optimizable local estimate. If every $A_i$ happens to be Hermitian the entire correction $f^\top C f$ is zero, and one can simply take the incident indicator. For general one-sided factors the quadratic gradient term in (9) controls the cost of localizing inside a finite buffer.

## 6. From (10) to revival envelopes

Write $\tau_u(O)=e^{iuH}Oe^{-iuH}$ and $O(t)=\tau_t(O)$ for an observable supported in a finite set $Y$. Take a local interaction representation $H=\sum h_X$ with Hermitian terms of diameter at most $a\ge1$, size at most $k$, and $\sup_x\sum_{X\ni x}\|h_X\|\le g$. Hermitian parts of a local representation of a Hermitian sum suffice. For $\mu>0$, put $v=2kg e^{\mu a}$. There is a decomposition
\[
 \tau_u(O)=\sum_{j\ge0} O_j(u),\qquad
 \operatorname{supp}O_j\subseteq Y_j=\{x:\operatorname{dist}(x,Y)\le j\},
 \quad \|O_j(u)\|\le \|O\|\,d_j(u),
\]
where $d_0=1$ and $d_j(u)=\min(2,4|Y|\exp(v|u|-\mu(j-1)))$ for $j\ge1$. All terms can be taken Hermitian.

For completeness, for a unitary $U$ outside $Y_j$ let $D_U(X,t)$ be the supremum of $\|[\tau_t(B),U]\|$ over norm-one operators on $X$. Differentiating the commutator, only $h_Z$ meeting $X$ enter. By Jacobi the homogeneous term is commutation with the evolved sum of those $h_Z$ and preserves norm. Integrating the rest yields
\[
 D_U(X,t)\le 2\mathbf1_{X\cap\operatorname{supp}U\ne\varnothing}
        +2\sum_{Z\cap X\ne\varnothing}\|h_Z\|\int_0^t D_U(Z,s)\,ds
\]
for $t\ge0$, with the same estimate for reversed time. Iteration starting at $Y$ counts intersecting chains of length $n$ with norm weight at most $|Y|g(kg)^{n-1}$. Any reaching the exterior has $na>j$. Thus the commutator is at most $2|Y|e^{v|t|-\mu j}$ by the exponential series. Averaging over exterior unitaries gives the same bound for truncation by normalized partial trace onto $Y_j$. Taking the first truncation and successive differences gives the shell bounds.

Define $M_j(s)$ to be the infimum of either bracketed estimate in (10) with $f=1$ on patches meeting $Y_j$. One can substitute the explicit upper estimates from §5, so $M_j$ can depend only on geometry, norms and leakage caps. At each revival $t=2\pi m/\omega$, $m$ a nonnegative integer, one has
\[
 \boxed{\quad
 \left|\langle V\psi,O(t)V\psi\rangle-\langle V\psi,O V\psi\rangle\right|
 \le \|O\|\min\left(2,\ 2tr+
                   \int_0^t\sum_{j\ge0} d_j(t-s)M_j(s)\,ds\right).\quad}  \tag{11}
\]
Indeed differentiate $\langle\xi_s,\tau_{t-s}(O)\xi_s\rangle$, with $\xi_s=Ve^{-isD}\psi$. Inserting the reference splits its derivative into a commutator with $A$ and a term bounded by $2r\|O\|$ from (1). The ideal final ray equals the initial ray. Integrate (10) on the local shells. The proof applies at every time if the last expectation is replaced by its ideal value at that time. No uniform propagation assumption on the ideal reference is needed.

For readers interested in global fidelity as well, the connected estimate of [Titov §6](https://github.com/DTitovAI/physics-commons-research/blob/d18774e8e5b97712428374a658d85816f25f5491/pc-3779-local-towers/proof.md) gives
\[
  1-|\langle V\psi,e^{-itH}V\psi\rangle|^2
      \le \min\{1,(tr+\int_0^t X_{\mathbf1}(s)\,ds)^2\}.              \tag{12}
\]
For example remove the instantaneous phase from the unit-vector curve $e^{isH}\xi_s$. Its speed is then at most $r+X_{\mathbf1}(s)$. The endpoint chord bounds the norm of projection off the starting ray. The new estimate (11) concerns a different question, since global orthogonality can coexist with local return.

## 7. Consequences independent of volume

Suppose the lattice is a finite subgraph of a cubic lattice, or a periodic cubic box, in dimension $d_s=1$ or $2$. We only need the number of patch centers at radial graph distance $n$ from a fixed support to be $O((n+1)^{d_s-1})$. In a subgraph one can use the ambient distance for this purpose and for all buffers. Assume uniform interaction bounds, patch diameter and incidence, fixed-size $Y$, and $\|P_i V\|\le\varepsilon\le1/2$. Implicit constants may depend on these fixed bounds. With $J_i\le J$ and $\|A_iV\|\le J_i\varepsilon$, the following estimates hold uniformly for every $\psi$. They apply also to the aggregates in (3) with $e_X\le\varepsilon$ by taking $J_i=J_X$ to be the budget bounding the matrix norm and $b_i=\|A_XV\|$. In particular the estimate uses $b_i\le J_X\varepsilon$ and does not require $b_i\le\|A_X\|\varepsilon$.

In dimension one use a weight one up to distance $a_0=j+O(1)$ from $Y$, falling linearly to zero over width $L\ge1$. Choose one center in each patch and add its maximum diameter to $j$ so that the incident condition is met. Then
\[
 X_f\lesssim\varepsilon(1+j+L),\quad E_f\lesssim 1/L,\quad
 R_f\lesssim\varepsilon .
\]
Indeed differences of weights between intersecting patches are $O(1/L)$ and occur on $O(L)$ centers with bounded incidence. This remains true if the ramp is cut by the outer edge of the box. Take $L=\lceil\varepsilon^{-2/3}\rceil$. We obtain
\[
             M_j\lesssim\varepsilon^{1/3}+(1+j)\varepsilon .          \tag{13}
\]
With a uniform normalized covariance row bound $\mathcal K\ge1$ as in §5, $X_f\lesssim\sqrt{\mathcal K}\varepsilon\sqrt{1+j+L}$. At $\sqrt{\mathcal K}\varepsilon\le1$, taking $L=\lceil1/(\sqrt{\mathcal K}\varepsilon)\rceil$ improves this to
\[
             M_j\lesssim \mathcal K^{1/4}\sqrt\varepsilon+
                            \sqrt{\mathcal K}\varepsilon\sqrt{1+j}.
\]

In dimension two take $a_0=j+1+$ twice the maximum diameter. For a center at distance $n$ use weight
\[
        f(n)=\left(1-\frac{\log\max(1,n/a_0)}{\log L}\right)_+,
          \qquad L=2\varepsilon^{-1/4}.
\]
This gives $X_f\lesssim\varepsilon a_0^2 L^2$. Neighbor differences are bounded by $C/((1+n)\log L)$ in the varying part and its fixed-width boundary. Summing the squares gives
$E_f\lesssim1/\log L$. The first powers give $R_f\lesssim\varepsilon a_0 L$.
Thus
\[
     M_j\lesssim (\log(2/\varepsilon))^{-1/2}
             +(1+j)^2\varepsilon^{1/2}+(1+j)^{1/2}\varepsilon^{3/8}.   \tag{14}
\]
This is the familiar logarithmic capacity effect of the planar lattice. The estimate does not require a short spatial correlation length.

In (11) truncate first at $j_0=\lceil v t/\mu\rceil$ instead of zero, using norm $\|O\|$ for that first truncation. The successive differences at $j_0+n$ have norms $O(e^{-\mu n})\|O\|$ for $n\ge1$. Consequently in (13)–(14) it suffices to replace $1+j$ by $1+t$ and multiply the bound by $C_Y t\|O\|$, in addition to the reference cost $2tr\|O\|$. In particular, with $tr\to0$ the observable returns with error tending to zero uniformly in system size at all revivals satisfying
\[
    t=o(\varepsilon^{-1/3})\quad(d_s=1),\qquad
    t=o(\sqrt{\log(2/\varepsilon)})\quad(d_s=2).
\]
When $\varepsilon=0$ all right actions on the tower vanish and only the reference contribution remains. The elementary capacity argument gives no such vanishing, correlation-free bound in general dimensions above two. Equations (9)–(12) apply there without a change.

## 8. A test with large left actions and small leakage

Use a ring of flag qubits and any independent exact tower on a second layer. Take the reference generator on the latter layer alone. Tensor every tower vector with
$|\phi\rangle^{\otimes N}$, $\phi=\sqrt{1-\varepsilon^2}|0\rangle+\varepsilon|1\rangle$. Write $S=|0\rangle\langle1|$, $n=|1\rangle\langle1|$ and take
\[
         A_i=S_i-S_{i+1}+b n_i,\qquad
         P_i=I-|00\rangle\langle00|_{i,i+1}.
\]
Then $A_i=A_iP_i$, $\|A_i\|\le2+|b|$ and
$\|P_iV\|=\varepsilon\sqrt{2-\varepsilon^2}$. For fixed real $b$, each left action has norm tending to $\sqrt2$ as $\varepsilon\to0$, since $A_i^*|00\rangle=|10\rangle-|01\rangle$. The total is Hermitian. Equation (10) retains the exact cancellation of the unweighted left actions while controlling a localized sum. In this specific example one can also simplify the Hamiltonian directly to the flag field $b\sum n_i$.

At revivals of the independent tower the global fidelity is
$(1-4\varepsilon^2(1-\varepsilon^2)\sin^2(bt/2))^N$, while the flag Pauli $X$ changes in expectation by $2\varepsilon\sqrt{1-\varepsilon^2}(\cos(bt)-1)$. Thus local accuracy can coexist with vanishing global fidelity. The example illustrates the need to control the adjoint when using a given one-sided decomposition. It makes no optimality claim for the time exponents in §7.

