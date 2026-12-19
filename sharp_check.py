"""Finite regression for SHARP. Only NumPy is needed."""
from itertools import product
import numpy as np


def certify(D, o, e):
    n = len(e)
    root = np.eye(n)[o]
    lap = D.T @ D
    g = D @ np.linalg.pinv(lap) @ (e.sum()*root - e)
    if np.linalg.norm(g) <= 1 + 1.e-10:
        return np.ones(n), g, e.copy()
    for flags in product([0, 1], repeat=n):
        if not flags[o] or all(flags):
            continue
        ids = np.flatnonzero(flags)
        inv = np.zeros((n, n))
        inv[np.ix_(ids, ids)] = np.linalg.inv(lap[np.ix_(ids, ids)])
        F = inv[:, o]/inv[o, o]
        w = inv @ e
        G = w[o]*F - w
        q = np.linalg.norm(D @ G)**2
        if q >= 1 - 1.e-14:
            continue
        scale = np.linalg.norm(D @ F) / np.sqrt(1-q)
        f = F+scale*G
        g = D @ f/scale
        s = -(D.T @ g)
        s[ids] = e[ids]
        if min(f) < -1.e-10 or max(abs(s)-e) > 1.e-10:
            continue
        return f, g, s
    raise ArithmeticError("no primal-dual certificate")


def tensor(ops):
    ans = np.ones((1, 1)) if ops[0].ndim == 2 else np.ones(1)
    for op in ops:
        ans = np.kron(ans, op)
    return ans


def check(D, o, e, t):
    n = len(e)
    f, g, s = certify(D, o, e)
    cost = np.linalg.norm(D @ f) + e @ abs(f)
    assert abs(f[o]-1.) < 1.e-9
    assert np.linalg.norm(g) < 1.+1.e-9 and max(abs(s)-e) < 1.e-9
    assert np.linalg.norm(D.T @ g+s-cost*np.eye(n)[o]) < 1.e-8


    beta = 0.25/max(1., t*cost)
    lam = beta*cost
    flow = beta*g
    eye = np.eye(2)
    Z = np.diag([1., -1.])
    for i in range(n):
        ids = np.flatnonzero(D[:, i])
        C = lam*(i == o)*tensor([Z]+[eye]*len(ids))
        for j, z in enumerate(ids):
            ops = [eye]*(len(ids)+1)
            ops[1+j] = np.array([[0., 1.], [flow[z]**2, 0.]])
            C -= D[z, i]*tensor(ops)
        dim = len(C)
        I = np.eye(dim)
        proj = []
        coefs = []
        for sig in [-1., 1.]:
            row = np.hstack([C, sig*I])
            P = row.T @ np.linalg.solve(I+C @ C.T, row)
            B = np.vstack([row/2, 0*row])
            assert np.linalg.norm(P @ P-P) < 1.e-10
            assert np.linalg.norm(P.T-P) < 1.e-10
            proj.append(P)
            coefs.append(B)
        proj.append(np.kron(np.diag([0., 1.]), I))
        coefs.append(np.kron(np.diag([0., 1.]), C))
        assert sum(np.linalg.norm(A, 2) for A in coefs) <= 1+2*np.linalg.norm(C, 2)+1.e-9
        assert np.linalg.norm(sum(B @ P for B, P in zip(coefs, proj))-np.kron(eye, C)) < 1.e-9
        spins = []
        for sig, branch in zip([1., -1.], eye):
            w = tensor([branch] + [np.array([1., sig*flow[z]]) for z in ids])
            w /= np.linalg.norm(w)
            assert np.linalg.norm(C @ w-beta*sig*s[i]*w) < 1.e-9
            spins.append(np.kron(eye[0], w))
        for P in proj:
            assert np.linalg.norm(P @ np.stack(spins, axis=1), 2) <= e[i]+1.e-9


    states = [tensor([np.array([1., sign*x])/np.sqrt(1.+x*x) for x in flow]) for sign in [1., -1.]]
    assert states[0] @ states[1] >= 7/8 - 1.e-10
    tagged = np.stack(states)*np.exp(1j*np.array([[-1.], [1.]])*lam*t)/np.sqrt(2)
    change = abs(2*(tagged[0].conj() @ tagged[1]).imag)
    assert change+1.e-9 >= min(1., cost*t)/4
    return cost, bool(np.linalg.norm(D @ f)>1.e-7)


rng = np.random.default_rng(3779)
count = active = marked = 0
for n in range(2, 8):
    chain = [(i, i+1) for i in range(n-1)]
    for arcs in (chain, chain+([(n-1, 0)] if n>2 else []), chain+[(i, i+2) for i in range(0, n-2, 2)]):
        D = np.array([np.eye(n)[i]-np.eye(n)[j] for i, j in arcs])
        for o in range(n):
            for e in (np.zeros(n), np.ones(n), 0.0625*np.ones(n), rng.random(n), rng.random(n)*(rng.random(n)>0.5)):
                for t in [np.pi, 19*np.pi]:
                    kappa, varying = check(D, o, e, t)
                    count += 1
                    marked += n
                    active += int(varying)
print("primal-dual and revival checks", count, "PASS")
print("nonconstant minimizers", active)
print("local flag decompositions", marked, "PASS")

