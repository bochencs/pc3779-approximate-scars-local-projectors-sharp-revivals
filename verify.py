"""Deterministic regression checks. Not a floating-point proof."""
from itertools import product
import numpy as np


rng = np.random.default_rng(2654179)


def random(shape):
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def op(mat):
    return np.linalg.norm(mat, 2)


def decomposition(m, d, k, rare, spread):
    V = random((m, k, d))
    V[0] *= rare
    V = np.linalg.qr(V.reshape(m*k, d))[0]

    if rare == 0:
        V[:k] = 0

    def leakage(w):
        return op(np.einsum("i,ijk->jk", w.conj(), V.reshape(m, k, d)))

    u_top = np.eye(m, dtype=complex)[0]
    # Here sigma is a pure state providing an upper bound on tau.
    eps = leakage(u_top)
    A = random((m, m)) * np.geomspace(1, spread, m)
    if rare == 0:
        A[:, 1:] = 0
    b = op(np.kron(A, np.eye(k)) @ V)
    J = max(op(A), (b/eps if eps > 0 else 0.))
    total = np.zeros_like(A)
    costs = norms = 0.
    for i, row in enumerate(A):
        w = row.conj()
        a = np.linalg.norm(w)
        l = leakage(w)
        if not a:
            continue
        if l == 0:
            parts = [w]
        else:
            t = max(a, l/eps)
            u = w / a if l/a < eps else u_top
            if np.vdot(u, w).real < 0:
                u = -u
            parts = [w+t*u, -t*u]
        for z in parts:
            B = np.outer(np.eye(m)[i], z.conj())
            P = np.outer(z, z.conj()) / np.vdot(z, z)
            assert op(P@P-P) < 1.e-13
            leak = op(np.kron(P, np.eye(k)) @ V)
            assert leak <= (1+np.sqrt(m))*eps + 1.e-12
            norms += op(B)
            costs += op(B)*leak
            total += B@P
    assert op(total-A) <= 1.e-12*J
    assert costs <= m*(1+2*np.sqrt(m))*b + 1.e-12*J
    assert norms <= 3*m*J + 1.e-12


def site(mat, i, n):
    return np.kron(np.kron(np.eye(2**i), mat), np.eye(2**(n-i-1)))


def commutator(n, example):
    eps = 0.0037
    b = 0.9
    matrix = np.array([[0., 1.], [0., 0.]])
    proj = np.diag([0., 1.])
    X = site(np.array([[0., 1.], [1., 0.]]), 0, n)
    if example:
        xi = np.array([1.])
        for _ in range(n):
            xi = np.kron(xi, np.array([np.sqrt(1-eps**2), eps]))
        shift = [site(matrix, i, n) for i in range(n)]
        field = [b*site(proj, i, n) for i in range(n)]
    else:
        xi = random((2**n,))
        xi /= np.linalg.norm(xi)
        shift = [site(random((2, 2)), i, n) for i in range(n)]
        raw = [site(random((2, 2)), i, n) for i in range(n)]
        field = [z + z.conj().T for z in raw]
    A = [field[i]+shift[i]-shift[(i+1) % n] for i in range(n)]
    H = sum(A)
    assert op(H-H.conj().T) < 1.e-12
    def expct(z):
        return np.vdot(xi, z@xi)

    def pair(z, w):
        return expct(z@w-w@z)

    f = rng.normal(size=n)
    f[0] = f[-1] = 1
    cent = np.stack([z@xi-expct(z)*xi for z in A], axis=-1)
    gam = cent.conj().T@cent
    C = np.array([[pair(z, w.conj().T) for w in A] for z in A])
    comm = np.array([[pair(z, w) for w in A] for z in A])
    grad = f[:, None]-f
    diff = f[:, None]**2-f**2
    assert abs(f@C@f - (diff*comm.real-grad**2*C.real).sum()/2) < 1.e-10

    x = np.linalg.norm(cent@f)
    assert abs(x*x-f@gam@f) < 1.e-10
    Af = sum(z*a for z, a in zip(A, f))
    y = np.linalg.norm(Af.conj().T@xi-expct(Af).conj()*xi)
    assert abs(y*y-x*x-f@C@f) < 1.e-10
    assert abs(pair(H, X)) <= x+y+1.e-10
    mask = np.array([[(i-j) % n in (0, 1, n-1) for j in range(n)] for i in range(n)])
    norm = np.array([op(z) for z in A])
    cost = np.array([np.linalg.norm(z@xi) for z in A])
    E = np.sum(mask*grad**2*np.outer(norm, norm))
    R = np.sum(mask*np.abs(diff)*np.outer(norm, cost))
    assert y*y <= x*x+E+R+1.e-10
    if example:
        t = 2*np.pi
        assert np.linalg.norm(A[0].conj().T@xi) > 1.4
        psi = np.exp(-1j*t*np.diag(H))*xi
        F = abs(np.vdot(xi, psi))**2
        assert abs(F - (1-4*eps**2*(1-eps**2)*np.sin(b*t/2)**2)**n) < 1.e-12
        assert abs(np.vdot(psi, X@psi)-expct(X) -
                   2*eps*np.sqrt(1-eps**2)*(np.cos(b*t)-1)) < 1.e-12


count = 0
for args in product((2, 3, 5, 8), (1, 2, 4), (4, 6), (0., .002, .2, 1.), (1., .02, 1.e-6)):
    decomposition(*args)
    count += 1
print("decompositions", count, "PASS")
for j in range(96):
    commutator(4+j % 3, j % 2 == 0)
print("commutator, two-gradient and covariance checks", 96, "PASS")
print("one-sided ring flag examples", 48, "PASS")

