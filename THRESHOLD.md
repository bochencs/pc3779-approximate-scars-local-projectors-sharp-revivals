# The dimension threshold for one-sided local revival

We prove sharpness of PROOF §§5–7 in spatial dimension. It concerns the local revival inference from the one-sided decomposition, independently of the inverse criterion of PROOF §§2–4.

## 1. Statement

For every spatial dimension $d\ge3$ and every $0<\delta<1$ there are cubic tori with $V=L^d$ sites, fixed finite local dimension, fixed translation-invariant on-site Hermitian $H,Z$ and fixed translation-invariant nearest-neighbor terms
\[
       H=Z+A,\qquad A=\sum_e A_e,\qquad A_e=B_eP_e,\quad
       P_e=P_e^*=P_e^2\ne0
\]
with uniformly bounded coefficients. For all sufficiently large $L$ there is a tower isometry $W$ of length $V+1$, invariant under translations, satisfying
\[
 ZW=WD,\qquad D_{nn}=2n,\qquad
 \max_e\|P_e W\|\le C/V .                                             \tag{1}
\]
An exact on-site raising sum generates the tower under $Z$. For **every** normalized tower superposition and **every** site, one fixed translated Hermitian on-site contraction has expectation at $t=\pi$ under $H$ differing from its initial expectation by at least $2-\delta$. This is a nearly maximal local failure at the first reference revival. All constants may depend on $d,\delta$.

Equation (1) controls the reference residual and one-sided local leaks. The **total** residual of $H$ on this tower stays of order one. Requiring it to go to zero separately would already imply uniform return by Duhamel. The scale $1/V$ is optimal here, because $o(1/V)$ leakage with bounded incidence and coefficients would imply that stronger residual condition. In particular every incident cost norm $\ell^q$ with $q>1$ may tend to zero without controlling local return in $d\ge3$.

The construction uses the path method of [Benjamini, Pemantle and Peres](https://www2.math.upenn.edu/~pemantle/papers/EIT.pdf) and [Abbe, Massoulié, Montanari, Sly and Srivastava, §6](https://doi.org/10.4171/MSL/6). We include a finite-volume argument, since the state must use a fixed finite number of Fourier modes and the same local constraints in every box.

## 2. A finite angular inference estimate

Give torus sites independent uniform angles $\theta_i$. Orient the edges once. Observe
\[
      y_{ij}=\theta_i-\theta_j+\xi_{ij}\pmod{2\pi}
\]
with independent noises of even, strictly positive density $Q$ relative to normalized Haar measure. Write $\rho=\int e^{it}Q(t)\,dt/(2\pi)>0$. The claim is that for every $\epsilon>0$, if $\rho$ is sufficiently close to 1, each unit phase $U_{ij}=\exp(i(\theta_i-\theta_j))$ has a function of the observations estimating it with mean-square error at most $\epsilon$, uniformly over pairs and side lengths $L\ge8$.

**Paths.** We construct a random walk $S$ with increments in $\{-1,1\}$ whose $k$-step conditional atom probabilities given its full past are at most $Ck^{-3/4}$. Index increments by nonnegative integers. Give each dyadic block $I=[j2^a,(j+1)2^a)$ an independent uniform $u_I\in[0,1]$. Given the block variables, choose increments independently, positive with probabilities
\[
   p_i=\tfrac12+c\sum_{a\ge0}2^{-a/4}(u_{I_a(i)}-\tfrac12).
\]
Here $I_a(i)$ is the length-$2^a$ block containing $i$, and $c>0$ is small enough to keep all probabilities in $[1/4,3/4]$.

Inside the next $k$ increments take a whole dyadic block of length $m\ge k/4$. Condition further on the other block variables and increments outside this block. Its variable $u$ remains uniform. All $m$ success probabilities have slope $b=cm^{-1/4}$ in $u$. For the number $N$ of successes in that block,
\[
  \partial_u\Pr_u(N\ge r)= b\sum_{i\in I}\Pr_u(N_{-i}=r-1)
            \ge br\Pr_u(N=r),
\]
where $N_{-i}$ omits trial $i$. The derivative of $\Pr_u(N\ge r+1)$ similarly dominates $b(m-r)\Pr_u(N=r)$ by counting failures. Integrating the larger bound gives $2/(bm)$ for any atom, proving the claim.

For two independent such walks $S,T$ starting at zero let $Z_j=(S_j,T_j)$. For any deterministic transverse sequence $z_j$ the conditional probability given the history to time $j$ that $\|Z_{j+k}-z_{j+k}\|_\infty\le2$ is at most $C'k^{-3/2}$. The number of these close visits, including time zero, has a uniformly bounded exponential moment. Indeed choose $k_0$ so the sum over $k\ge k_0$ is at most $1/2$. From the first visit, successively wait at least $k_0$ steps for another visit. Conditional continuation probabilities are at most $1/2$, and each selected visit accounts for at most $k_0$ ordinary visits. This applies to an independent copy $z$ by conditioning on it.

For an axial displacement $2n\le L/2$, use two other axes and on the outward half go from $(j,Z_j)$ to $(j+1,Z_{j+1})$, first stepping longitudinally and then in the two transverse axes in order. Reflect this first half in the plane of longitudinal coordinate $n$ and traverse the reflection backwards. This gives a simple nearest-neighbor path after the following convention at the midpoint.
Omit the last two transverse steps on the outward half before reflecting. Hence only one vertex lies in the reflecting plane. There is no wraparound ambiguity, since all transverse coordinates stay within $n\le L/4$ of the starting ones. Two independent paths of this kind can share longitudinal or transverse edges only in steps indexed by $j$ with $\|Z_j-Z'_j\|_\infty\le2$, in either half. At most six shared edges are charged to any such index. Their number $I$ thus has a uniformly bounded positive exponential moment.

**Estimate.** For the axial pair take the path average of
\[
        \rho^{-|\gamma|}\exp\left(i\sum_{e\in\gamma}\pm y_e\right)
\]
using orientation signs. This has conditional mean $U_{ij}$ given the angles. Its second moment is bounded by $\mathbb E_{\gamma,\gamma'}\rho^{-2I}$, by taking absolute values on shared edges and integrating all other noises. This tends uniformly to 1 as $\rho\uparrow1$ by the exponential moment. Projection of the estimate onto the closed unit disk does not increase the squared error. A possible last odd step uses $e^{\pm i y_e}$ with mean-square error $2(1-\rho)$. Concatenating up to $d$ shortest axial displacements and multiplying these disk estimates gives the claim, by telescoping and the triangle inequality in $L^2$. No independence is needed between these pieces.

**One realization for all moments.** Given $y$, the posterior law $\nu_y$ of the angles has density proportional to
\[
                   \prod_{ij}Q(\theta_i-\theta_j-y_{ij}).
\]
Take two independent draws $\theta,\phi$ from this law. By optimality of the conditional mean, for each pair the expectation over $y$ and both draws of $|U_{ij}(\theta)-U_{ij}(\phi)|^2$ is at most $2\epsilon$.
Average this bound over all ordered pairs, choose $y,\phi$ attaining the average bound or better, then subtract $\phi_i$ from each angle and $\phi_i-\phi_j$ from each observed value. This gives a deterministic edge labeling $y'$ with
\[
     \mathbb E_{\nu_{y'}}(1-|m|^2)\le\epsilon,\qquad
                    m=V^{-1}\sum_i e^{i\theta_i}.                     \tag{2}
\]
This posterior is rotation invariant. Its $\Re m$ moments through any fixed degree $a$ differ from the corresponding moments of $\cos t$ for a uniform angle $t$ by at most $a\epsilon$, since $1-r^k\le k(1-r^2)$ on $[0,1]$ for $k\ge1$.

## 3. A bounded spin system with the required correlations

Every site carries one leg for each of its $2d$ incident edges. Use an odd leg dimension $q=2s+1$, basis indexed by $-s\le n\le s$, and charge $J|n\rangle=n|n\rangle$. With $v(t)_n=e^{int}$ and $\eta=1/q$, let
\[
   K(t)=\eta I+v(t)v(t)^*,\qquad
   G^2=\int K(t)^{\otimes2d}\frac{dt}{2\pi},\qquad G>0.
\]
The invertible $G$ commutes with the site charge $J_i$ (sum of all its leg charges), by translation of $t$. For oriented edge $ij$ use the vector
\[
    |\Phi_{y}\rangle_{ij}=\sum_{n=-s}^s e^{iny_{ij}}|n\rangle|-n\rangle .
\]
Use the normalized state $\Psi$ proportional to $(\bigotimes_i G)\bigotimes_{ij}|\Phi_y\rangle_{ij}$.

The edge contraction in the squared norm is
\[
 \langle\Phi_y|K(t_i)\otimes K(t_j)|\Phi_y\rangle
       =q(1+\eta)^2 Q(t_i-t_j-y_{ij}),\qquad
 Q(t)=\frac{|\sum_{n=-s}^s e^{int}|^2+q(2\eta+\eta^2)}{q(1+\eta)^2}.
\]
Its normalized first Fourier coefficient $\rho=(q-1)/(q(1+\eta)^2)$ tends to 1. Thus for any desired fixed accuracy we can fix $q$ and then take the labels from (2). Define the on-site observable
\[
        X=G^{-1}\left(\int \cos t\, K(t)^{\otimes2d}
                                   \frac{dt}{2\pi}\right)G^{-1}.
\]
It satisfies $-I\le X\le I$ by the integral, and rotation by $e^{i\pi J_i}$ negates it. For distinct sites, joint moments of the $X_i$ with one factor per site equal precisely the moments of the corresponding $\cos\theta_i$ under $\nu_{y'}$ (use $y=y'$ in the state). For $M=V^{-1}\sum X_i$ it follows that
\[
  \left|\langle\Psi,M^k\Psi\rangle-\int\cos^k t\,\frac{dt}{2\pi}\right|
                  \le k\epsilon+k(k-1)/V .                            \tag{3}
\]
Indeed the fraction of tuples with a repeated site is at most $\binom{k}{2}/V$, and all summands are contractions.

Let $J_{ie}$ denote the site $i$ leg charge for edge $e=ij$. With $G_i$ acting within site $i$, put
\[
 A_e=G_i G_j (J_{ie}+J_{je}) G_j^{-1}G_i^{-1},\quad
 B_e=A_e,\quad P_e=\operatorname{supp}(A_e^*A_e).
\]
Every $P_e$ is a nonzero orthogonal projection. We have $A_e=A_eP_e$, $A_e\Psi=P_e\Psi=0$, and
\[
      A=\sum_e A_e=\sum_i G_i J_i G_i^{-1}=\sum_i J_i .
\]
All these operators are independent of $y$. Moreover, all $A_e$ commute with each other, since the same global similarity by $\bigotimes_i G_i$ applies to all the leg sums. Thus they commute with $H$ and $Z$ as well. In particular the common kernel of the $P_e$ is translation invariant and is contained in the zero-charge sector.

## 4. Selecting the tower

For an integer $b\ge1$ put $p(x)=((1+x)/2)^b$. Under a uniform angle,
\[
  \frac{\int \cos t\,p(\cos t)^2\,dt}{\int p(\cos t)^2\,dt}
       =\frac{2b}{2b+1}
\]
by the half-angle formula and the even cosine integral recurrence. Fix $b$ so this exceeds $1-\delta/4$. It follows from (3), first fixing $\epsilon$ small enough and $q$ accordingly, that for some $c>0$ independent of large $L$,
\[
     \langle\Psi,p(M)(M-1+\delta/2)p(M)\Psi\rangle\ge c.
\]
The operator in this inequality commutes with translations. Project $\Psi$ onto translation characters and take a normalized nonzero component $\Psi_0$ satisfying the same inequality, by averaging with weights the squared component norms. It still belongs to the common kernel. Since $M\le1$, we have $\|p(M)\Psi_0\|\ge\sqrt c$. Thus
\[
  \Omega=p(M)\Psi_0/\|p(M)\Psi_0\|,\qquad
  \langle\Omega,X_i\Omega\rangle=\langle\Omega,M\Omega\rangle
      \ge 1-\delta/2
\]
for every site. Only two sites enter any commutator $[P_e,M]$, giving norm at most $4/V$. Telescoping the $b$ factors gives $\|P_e\Omega\|\le 2b/(V\sqrt c)$.

The common translation character can be taken trivial at the cost of one extra flag qubit per site on which all terms act trivially. Tensor $\Omega$ with a normalized one-excitation flag state of the opposite momentum, which exists because the one-excitation subspace carries the regular representation. Keep the name $\Omega$ for the resulting invariant vector.

Finally add one independent qubit per site with $Z=2\sum_i |1\rangle_i\langle1|$ on these qubits and put $H=Z+A$. Let $W|n\rangle$ be the normalized uniform Dicke state with $n$ excited qubits tensored with $\Omega$. The sum of the single-qubit raising operators generates these states. Equation (1) follows immediately. At $\pi$ the Heisenberg evolution of each $X_i$ is exactly $-X_i$, proving the assertion.

The matrices $A_e$ can be taken real. Their one-sided nature matters. If each $A_e$ were required to be Hermitian or the adjoint actions were uniformly small, the local commutator estimate with a fixed support would already give convergence for every fixed time in every dimension. In this example the physical Hamiltonian is on site. It is its particular local decomposition with small right actions that challenges such an inference.
