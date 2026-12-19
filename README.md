# Approximate quantum many-body scars and sharp revival bounds

[Manuscript](PC3779.pdf) · [Original problem PC-3779](https://openrsi.foundation/openrsi-physics/#commons/p/PC-003779) · [Previous contribution #2522](https://github.com/OpenRSI-Foundation/physics-commons/issues/2522) · [Review #2535](https://github.com/OpenRSI-Foundation/physics-commons/issues/2535)

## Scope of the result

This work treats arbitrary tower isometries on finite bounded-degree lattices with bounded site dimension, interaction range and strength. It uses the one-sided products of the question. Each projector is an orthogonal projection. Distinct projections need not be mutually orthogonal. The total Hamiltonian and reference are Hermitian. Individual products may be non-Hermitian. A reference operator class can be prescribed in advance or selected as part of the test. The sharp time envelopes are worst cases over admissible systems, stated up to constants independent of volume, time and the error scales.

**Inverse problem.** One- and two-patch transition reductions of the tower suffice. A small semidefinite test on each patch can certify that some locations admit no small projector. A joint operator-norm program selects a reference and the remaining patch matrices. A two-row construction per output coordinate gives the required local products within volume-independent factors for coefficient strength, individual leakage and weighted incident costs simultaneously. A convex-body formulation retains sharp finite budgets. A kernel test separates exact rigidity at fixed volume from a bound uniform in volume.

**Local versus global return.** For every bounded-degree graph, arbitrary leakage profile, pairwise spatial correlation caps and any chosen reference revival, the worst local-observable error and global fidelity loss have matching upper and lower orders. With exact reference action these orders are $\min(1,t a_o)$ and $\min(1,t^2 a_{\rm all}^2)$, respectively. Two finite semidefinite programs give the scales. The lower examples satisfy even the normalized correlation constraints on all ideal superpositions. A separate cap on the full tower residual simply truncates both scales. Part III §7 proves the statement with imperfect reference action.

**Dimension and system size.** On a chain with common leakage bound $\varepsilon$ the volume-uniform marked-site scale is of order $\varepsilon^{1/3}$ without a correlation restriction and $\sqrt{\varepsilon}$ with zero off-diagonal defect correlations. On a square lattice it is of order $1/\sqrt{\log(2/\varepsilon)}$ in both cases. Part III §6 gives finite-size laws under every monotone spatial envelope. In three or more dimensions a translation-invariant example with leakage $O(1/N)$ can fail nearly maximally at every site and on every superposition at the first revival, with bounded local dimension fixed before increasing the volume. The latter construction allows correlations and its total tower residual stays of order one.

## Reading guide

* [Part I](PROOF.md) gives the inverse criteria, quantitative conversion and commutator estimate using right leakage alone.
* [Part II](SHARP.md) proves the graph capacity formula and its matching flow construction without extra covariance data.
* [Part III](CORRELATIONS.md) gives the correlation-dependent minimax theorems, general size laws, the joint residual cap and a finite orbit test for a specified superposition.
* [Part IV](THRESHOLD.md) gives the translation-invariant obstruction using a finite angular inference argument. The lower examples in Parts II and III only need a single marked site.

The PDF includes a three-site example before Part I. The equation numbers in the four source documents are local to those documents.

## Relation to prior work

[Omiya](https://arxiv.org/abs/2601.11806) proves a structural result for exact ferromagnetic scars and asks about the approximate case. [Mao, Sun and You](https://arxiv.org/abs/2602.21962) study thermalization of perturbed towers. [Titov's proof](https://github.com/DTitovAI/physics-commons-research/blob/d18774e8e5b97712428374a658d85816f25f5491/pc-3779-local-towers/proof.md) gives stability and sparse-level tests on the symmetric subspace and certain deformations, an obstruction to residual-only inference, and a general fidelity bound. The present work keeps the obstruction explicit. It uses the actual transition data of an arbitrary tower, solves for the reference when its class is specified, and gives matching worst-case return bounds under arbitrary pairwise correlation ceilings. The elementary global upper bound alone is prior work.

## Finite checks

The arguments in the manuscript are analytic. The scripts test algebra, normalization, small graphs and the explicit construction. None is a proof by extrapolation. The recorded environment used Python 3.12.13, NumPy 2.5.5, SciPy 1.18.1, CVXPY 1.9.4 and Clarabel 0.11.1. The first two scripts require NumPy only. Run in this directory with assertions enabled.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B verify.py
python3 -B sharp_check.py
python3 -B covariance_check.py
~~~

* [verify.py](verify.py) checks 288 local row conversions, 96 weighted commutator and covariance identities, and 48 flag-ring examples. [Output](verify.log)
* [sharp_check.py](sharp_check.py) tests 810 graph primal-dual and revival examples, including 346 nonconstant minimizers and 4,170 local flag decompositions. [Output](sharp_check.log)
* [covariance_check.py](covariance_check.py) compares direct and flow semidefinite programs on 28 cases, including disconnected graphs and an indefinite cap array. It constructs an eight-record sign state by integrating the angular sectors exactly up to floating-point roundoff, checks zero correlations, individual leakage and the marked-spin return, and tests five time regimes for fidelity. It then tests 12 localized programs with all sign constraints and 180 signed sums. [Output](covariance_check.log)

The direct program uses the support-function dual of Part III (5). For a fixed $f$ and positive radii, the multiplier matrix $Y$ has $Y\succeq0$ and $2Y_{0i}=f_i$. Minimize $Y_{00}+\sum_{ij} e_i e_j c_{ij}|Y_{ij}|$ over these matrices with the sum over site indices. The trace inequality gives an upper bound and semidefinite duality gives equality. Strict dual feasibility follows by enlarging the diagonal. Zero radii can be removed. The largest primal and dual numerical difference in the recorded examples was below $9\times10^{-9}$. Solver tolerances and last digits may differ across platforms.

## Interpretation

The inverse criterion needs local transition data and a choice of what counts as a spectrum generator. It does not infer projector geometry from a single small global residual. The statements allow sums of a bounded number of terms per patch, with separate exact tests for stricter multiplicity. Requiring every product to be Hermitian would change the class and can strengthen local return. The sharp examples are constructed systems and can depend on the chosen time. No claim is made that every fixed tower with those bounds realizes the worst loss.

